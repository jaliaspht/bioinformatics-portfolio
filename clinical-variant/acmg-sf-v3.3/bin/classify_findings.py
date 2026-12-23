#!/usr/bin/env python3
"""Turn one sample's annotated SF-region VCF into ACMG SF v3.3 findings.

Two levels:
  variant level  is this allele eligible? (ClinVar P/LP, >= min stars, P/LP for the
                 SF disease specifically, right mechanism, gene-specific variant rules)
  gene level     does the sample meet the gene's reporting rule? (one allele for AD,
                 two for AR, sex-aware rules for X-linked genes, HFE C282Y/C282Y only)

Quality metrics (DP, GQ, allele balance, FILTER) are reported as flags and never
change a call. On a single sample there is no good way to set those thresholds
blind, and silently dropping a real finding is worse than showing a flagged one.

Outputs:
  <prefix>.variants.tsv   every variant with any P/LP evidence, plus novel LoF
  <prefix>.genes.tsv      one row per gene with something to say
  <prefix>.summary.json   everything the report needs
"""
import argparse
import csv
import json
import re
import sys
from collections import defaultdict

import pysam

LOF = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant",
       "start_lost", "transcript_ablation"}
# TTNtv as used for DCM: nonsense, frameshift, canonical splice
TRUNCATING = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant"}
# SF disease in these genes is gain-of-function, so a LoF allele does not fit
# the mechanism (APOB/PCSK9 LoF lowers LDL; RET LoF causes Hirschsprung, etc.)
GOF_GENES = {"RYR1", "CACNA1S", "APOB", "PCSK9", "RET"}
HFE_C282Y = ("chr6", 26092913, "G", "A")
# GRCh38 pseudoautosomal regions
PAR = [("chrX", 10001, 2781479), ("chrX", 155701383, 156030895)]
CHIP_GENES = {"TP53"}


def load_tsv(path, key=None):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {r[key]: r for r in rows} if key else rows


def load_verdicts(path):
    out = defaultdict(list)
    for r in load_tsv(path):
        out[(r["chrom"], int(r["pos"]), r["ref"], r["alt"])].append(r)
    return out


def load_overrides(path):
    if not path:
        return {}
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            action = r["action"].strip().upper()
            if action not in {"KEEP", "EXCLUDE"}:
                sys.exit(f"override action must be KEEP or EXCLUDE, got {action!r}")
            if not r.get("reason", "").strip():
                sys.exit(f"override for {r['variation_id']} has no reason; every override needs one")
            out[r["variation_id"].strip()] = (action, r["reason"].strip())
    return out


def csq_parser(vcf):
    desc = vcf.header.info["CSQ"].description
    fields = desc.split("Format: ")[1].strip().strip('"').split("|")
    return lambda s: dict(zip(fields, s.split("|")))


def pick_csq(entries, gene):
    mine = [e for e in entries if e.get("SYMBOL") == gene and e.get("Feature_type") == "Transcript"]
    for test in (lambda e: "MANE_Select" in e.get("MANE", "") or e.get("MANE_SELECT"),
                 lambda e: e.get("CANONICAL") == "YES",
                 lambda e: True):
        hits = [e for e in mine if test(e)]
        if hits:
            return hits[0]
    return None


def in_par(chrom, pos):
    return any(chrom == c and s <= pos <= e for c, s, e in PAR)


def gnomad_lookup(vcfs, chrom, pos, ref, alt):
    """Return the most cautious numbers across exomes and genomes."""
    best = {"gnomad_af": None, "gnomad_faf95_max": None, "gnomad_af_eas": None,
            "gnomad_af_sas": None, "gnomad_nhomalt": None, "gnomad_found": "no"}
    for name, vf in vcfs.items():
        if vf is None or chrom not in vf.header.contigs:
            continue
        for rec in vf.fetch(chrom, pos - 1, pos):
            if rec.pos != pos or rec.ref != ref or alt not in (rec.alts or ()):
                continue
            i = rec.alts.index(alt)
            best["gnomad_found"] = "yes"
            for key, field in (("gnomad_af", "AF"), ("gnomad_faf95_max", "fafmax_faf95_max"),
                               ("gnomad_af_eas", "AF_eas"), ("gnomad_af_sas", "AF_sas"),
                               ("gnomad_nhomalt", "nhomalt")):
                val = rec.info.get(field)
                if isinstance(val, tuple):
                    val = val[i]
                if isinstance(val, float):
                    val = float(f"{val:.4g}")
                if val is not None and (best[key] is None or val > best[key]):
                    best[key] = val
    return best


def homopolymer_len(fasta, chrom, pos, ref, alt):
    """Longest single-base run touching an indel, from the reference."""
    if len(ref) == len(alt) or fasta is None:
        return 0
    start = max(0, pos - 1)
    window = fasta.fetch(chrom, start, start + 30).upper()
    if not window:
        return 0
    base = window[1] if len(window) > 1 else window[0]
    run = 0
    for b in window[1:]:
        if b != base:
            break
        run += 1
    return run


def genotype(rec, sample, sex):
    """Return (alt_count, zygosity, phased, phase_set, haplotype_index, notes)."""
    s = rec.samples[sample]
    gt = s.get("GT") or ()
    notes = []
    called = [a for a in gt if a is not None]
    alt_count = sum(1 for a in called if a and a > 0)
    if alt_count == 0:
        return 0, None, False, None, None, notes
    if len(called) < len(gt):
        notes.append("one allele not called")
    phased = bool(s.phased) and len(gt) == 2
    ps = s.get("PS") if "PS" in s else None
    hap = None
    if phased:
        hap = 0 if (gt[0] or 0) > 0 else 1

    nonpar_x = rec.chrom == "chrX" and not in_par(rec.chrom, rec.pos)
    if rec.chrom == "chrY" or (nonpar_x and sex == "XY"):
        if len(called) == 2 and alt_count == 1:
            notes.append("heterozygous call on a haploid chromosome; check for mosaicism or artifact")
        return max(1, alt_count), "hemizygous", phased, ps, hap, notes
    if nonpar_x and sex not in ("XX", "XY"):
        notes.append("sex unknown; X-linked zygosity cannot be interpreted")
    if len(called) == 1 and len(gt) == 1:
        # haploid call on an autosome or on X in a female sample: suspicious
        notes.append("haploid genotype where two copies were expected")
        return 1, "hemizygous", False, None, None, notes
    if alt_count >= 2:
        return 2, "homozygous", phased, ps, None, notes
    return 1, "heterozygous", phased, ps, hap, notes


def qc_flags(rec, sample, zygosity, gene, args, hp_len, csq):
    s = rec.samples[sample]
    flags = []
    filt = list(rec.filter.keys())
    if filt and filt != ["PASS"]:
        flags.append("FILTER=" + ",".join(filt))
    dp = s.get("DP") if "DP" in s else None
    gq = s.get("GQ") if "GQ" in s else None
    ad = s.get("AD") if "AD" in s else None
    if dp is not None and dp < args.min_dp:
        flags.append(f"low depth (DP={dp})")
    if gq is not None and gq < args.min_gq:
        flags.append(f"low genotype quality (GQ={gq})")
    ab = None
    if ad and len(ad) >= 2 and None not in ad[:2] and sum(ad[:2]) > 0:
        ab = ad[1] / sum(ad[:2])
        if zygosity == "heterozygous" and not (args.min_ab <= ab <= 1 - args.min_ab):
            flags.append(f"allele balance {ab:.2f}")
            if gene in CHIP_GENES and ab < 0.35:
                flags.append("low allele fraction in a CHIP gene; could be clonal haematopoiesis")
        if zygosity in ("homozygous", "hemizygous") and ab < 0.85:
            flags.append(f"allele balance {ab:.2f} for a {zygosity} call")
    if hp_len >= 6:
        flags.append(f"indel in a {hp_len} bp homopolymer")
    if gene == "PMS2" and csq and csq.get("EXON"):
        m = re.match(r"(\d+)/", csq["EXON"])
        if m and int(m.group(1)) >= 11:
            flags.append("PMS2 exons 11-15 share sequence with PMS2CL; needs a gene-specific assay")
    return flags, dp, gq, ab


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--sample", required=True, help="sample name to report under")
    ap.add_argument("--vcf-sample", help="column name in the VCF, if different")
    ap.add_argument("--sex", required=True, choices=["XX", "XY", "unknown"])
    ap.add_argument("--verdict", required=True)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--mane", required=True, help="gene -> MANE Select ENST/NM table")
    ap.add_argument("--fasta")
    ap.add_argument("--gnomad-exomes")
    ap.add_argument("--gnomad-genomes")
    ap.add_argument("--overrides")
    ap.add_argument("--min-stars", type=int, default=1)
    ap.add_argument("--min-dp", type=int, default=10)
    ap.add_argument("--min-gq", type=int, default=20)
    ap.add_argument("--min-ab", type=float, default=0.25)
    ap.add_argument("--max-faf-dominant", type=float, default=0.0001,
                    help="flag P/LP alleles in AD genes more common than this (FAF95 max)")
    ap.add_argument("--max-faf-novel-lof", type=float, default=0.0001)
    ap.add_argument("--meta", help="JSON with run metadata to carry into the summary")
    ap.add_argument("--prefix", required=True)
    args = ap.parse_args()

    genes = load_tsv(args.genes, key="gene")
    mane = load_tsv(args.mane, key="gene")
    verdicts = load_verdicts(args.verdict)
    overrides = load_overrides(args.overrides)
    gvcfs = {k: (pysam.VariantFile(p) if p else None)
             for k, p in (("exomes", args.gnomad_exomes), ("genomes", args.gnomad_genomes))}
    fasta = pysam.FastaFile(args.fasta) if args.fasta else None

    vcf = pysam.VariantFile(args.vcf)
    sample = args.vcf_sample or args.sample
    if sample not in vcf.header.samples:
        sys.exit(f"sample {sample!r} not in VCF (has: {', '.join(vcf.header.samples)})")
    parse = csq_parser(vcf)

    rows = []
    n_records = n_alt = 0
    for rec in vcf:
        n_records += 1
        alt = rec.alts[0] if rec.alts else None
        if alt is None or alt == "*":
            continue
        alt_count, zyg, phased, ps, hap, gt_notes = genotype(rec, sample, args.sex)
        if alt_count == 0:
            continue
        n_alt += 1
        key = (rec.chrom, rec.pos, rec.ref, alt)
        cv_rows = verdicts.get(key, [])
        csqs = [parse(c) for c in rec.info.get("CSQ", ())]
        csq_genes = {c.get("SYMBOL") for c in csqs} & set(genes)

        targets = [(r["gene"], r) for r in cv_rows]
        if not targets:
            # not in ClinVar with any P/LP evidence: only keep rare LoF as a review item
            for g in csq_genes:
                targets.append((g, None))

        for gene, cv in targets:
            csq = pick_csq(csqs, gene)
            consequence = (csq or {}).get("Consequence", "")
            terms = set(consequence.split("&"))
            is_lof = bool(terms & LOF)
            if cv is None and not is_lof:
                continue
            gn = gnomad_lookup(gvcfs, *key)
            hp = homopolymer_len(fasta, *key)
            flags, dp, gq, ab = qc_flags(rec, sample, zyg, gene, args, hp, csq)
            rule = genes[gene]["report_rule"]
            row = {
                "sample": args.sample, "gene": gene, "chrom": rec.chrom, "pos": rec.pos,
                "ref": rec.ref, "alt": alt, "genotype": ("|" if phased else "/").join("." if a is None else str(a)
                                                                           for a in rec.samples[sample].get("GT", ())),
                "zygosity": zyg, "phased": "yes" if phased else "no",
                "phase_set": "" if ps is None else ps, "haplotype": "" if hap is None else hap,
                "transcript": "", "hgvsc": "", "hgvsp": "", "consequence": consequence,
                "exon": (csq or {}).get("EXON", ""),
                "variation_id": cv["variation_id"] if cv else "",
                "clnsig": cv["clnsig"] if cv else "", "stars": int(cv["stars"]) if cv else "",
                "condition_verdict": cv["verdict"] if cv else "",
                "sf_conditions": cv["sf_conditions"] if cv else "",
                "other_plp_conditions": cv["other_plp_conditions"] if cv else "",
                "n_plp_sf_submissions": cv["n_plp_sf"] if cv else "",
                "low_penetrance": cv["low_penetrance"] if cv else "",
                "dp": "" if dp is None else dp, "gq": "" if gq is None else gq,
                "allele_balance": "" if ab is None else round(ab, 3),
                **{k: ("" if v is None else v) for k, v in gn.items()},
                "rule": rule, "status": "", "reason": "",
                "flags": "; ".join(gt_notes + flags),
            }
            if csq:
                enst = csq.get("Feature", "")
                nm = mane.get(gene, {}).get("refseq_nm", "")
                row["transcript"] = f"{nm} ({enst})" if nm and enst in mane[gene]["mane_select_enst"] else enst
                # MANE pairs are sequence-identical, so the c./p. coordinates carry over
                hgvsc = csq.get("HGVSc", "")
                row["hgvsc"] = hgvsc.split(":", 1)[1] if ":" in hgvsc else hgvsc
                hgvsp = csq.get("HGVSp", "")
                row["hgvsp"] = (hgvsp.split(":", 1)[1] if ":" in hgvsp else hgvsp).replace("%3D", "=")

            row["status"], row["reason"] = variant_status(row, cv, is_lof, gn, overrides, args, rule, key)
            faf = gn["gnomad_faf95_max"]
            if (cv and faf is not None and genes[gene]["inheritance"] in ("AD", "SD")
                    and faf > args.max_faf_dominant):
                row["flags"] = "; ".join(filter(None, [row["flags"],
                    f"gnomAD FAF95 {faf:.2g} is high for a dominant disorder; check penetrance or artifact"]))
            rows.append(row)

    gene_rows = gene_calls(rows, genes, args.sex)
    write_outputs(args, rows, gene_rows, genes, n_records, n_alt)


def variant_status(row, cv, is_lof, gn, overrides, args, rule, key):
    gene = row["gene"]
    vid = row["variation_id"]
    if vid in overrides:
        action, reason = overrides[vid]
        if action == "EXCLUDE":
            return "EXCLUDED", f"manual override: {reason}"
        return "ELIGIBLE", f"manual override: {reason}"

    if cv is None:
        faf = gn["gnomad_faf95_max"]
        if gene in GOF_GENES:
            return "NOT_REPORTED", "novel LoF in a gene where disease is gain-of-function"
        if faf is not None and faf > args.max_faf_novel_lof:
            return "NOT_REPORTED", f"LoF not in ClinVar but common in gnomAD (FAF95 {faf:.2g})"
        return "REVIEW", "predicted LoF, not in ClinVar; needs classification before it can be reported"

    clnsig = cv["clnsig"].lower()
    plp = "pathogenic" in clnsig and "conflicting" not in clnsig
    stars = int(cv["stars"])
    verdict = cv["verdict"]

    if verdict.startswith("FAIL_other"):
        return "EXCLUDED", "P/LP only for a disease other than the ACMG SF condition"
    if verdict.startswith("FAIL_not_PLP"):
        return "EXCLUDED", "classified B/LB/VUS for the ACMG SF condition"
    if not plp and verdict == "PASS":
        return "REVIEW", ("ClinVar aggregate is conflicting, but every contributing submission for the "
                          "SF condition is P/LP; the conflict comes from other conditions")
    if not plp:
        return "EXCLUDED", f"ClinVar aggregate is {cv['clnsig']}"
    if stars < args.min_stars:
        return "EXCLUDED", f"{stars} star review status (minimum is {args.min_stars})"
    if verdict == "REVIEW_umbrella_generic":
        return "REVIEW", "P/LP only under a non-specific label (e.g. hereditary cancer, not provided)"
    if verdict == "REVIEW_conflict_SF":
        return "REVIEW", "conflicting classifications for the SF condition itself"
    if verdict != "PASS":
        return "REVIEW", f"condition check: {verdict}"
    if gene in GOF_GENES and is_lof:
        return "REVIEW", "LoF variant in a gene where the SF disease is gain-of-function"
    if rule == "ttn_truncating" and not (set(row["consequence"].split("&")) & TRUNCATING):
        return "NOT_REPORTED", "only truncating TTN variants are reportable"
    if rule == "hfe_c282y_hom" and key != HFE_C282Y:
        return "NOT_REPORTED", "for HFE only p.Cys282Tyr homozygotes are reportable"
    return "ELIGIBLE", "P/LP for the SF condition"


def gene_calls(rows, genes, sex):
    by_gene = defaultdict(list)
    for r in rows:
        by_gene[r["gene"]].append(r)
    out = []
    for gene, rs in by_gene.items():
        rule = genes[gene]["report_rule"]
        elig = [r for r in rs if r["status"] == "ELIGIBLE"]
        call, note = None, ""
        alleles = sum(2 if r["zygosity"] == "homozygous" else 1 for r in elig)

        if not elig:
            review = [r for r in rs if r["status"] == "REVIEW"]
            rule_out = [r for r in rs if r["status"] == "NOT_REPORTED"]
            if review:
                call, note = "REVIEW", "; ".join(sorted({r["reason"] for r in review}))
            elif rule_out:
                call, note = "NOT_REPORTED", "; ".join(sorted({r["reason"] for r in rule_out}))
            else:
                # only excluded variants (benign, conflicting, wrong disease): they stay
                # in the variant table but don't need a gene-level line
                continue
        elif rule in ("all_plp", "lmna_cardiac", "ttn_truncating"):
            call = "REPORTABLE"
        elif rule == "xl_all":
            call = "REPORTABLE"
        elif rule == "hfe_c282y_hom":
            if any(r["zygosity"] == "homozygous" for r in elig):
                call, note = "REPORTABLE", "C282Y homozygote; penetrance for iron overload is incomplete"
            else:
                call, note = "NOT_REPORTED", "C282Y heterozygote (carrier)"
        elif rule == "xl_no_single_het":
            if any(r["zygosity"] in ("hemizygous", "homozygous") for r in elig) or alleles >= 2:
                call = "REPORTABLE"
            elif sex == "unknown":
                call, note = "REVIEW", "single X-linked allele and sex unknown"
            else:
                call, note = "NOT_REPORTED", "single heterozygous allele; ACMG does not report these for ABCD1"
        elif rule == "biallelic":
            if alleles < 2:
                call, note = "CARRIER", "one P/LP allele in a recessive gene; carrier status is not an SF"
            else:
                call, note = biallelic_phase(elig)
        else:
            sys.exit(f"unknown report_rule {rule!r} for {gene}")

        if call == "REPORTABLE" and any(r["low_penetrance"] == "yes" for r in elig):
            note = "; ".join(filter(None, [note, "ClinVar notes low penetrance"]))
        out.append({"gene": gene, "call": call, "note": note, "rule": rule,
                    "n_eligible": len(elig), "alleles": alleles,
                    "variants": ", ".join(f"{r['hgvsc'] or r['chrom']+':'+str(r['pos'])}" for r in elig)})
    return out


def biallelic_phase(elig):
    homs = [r for r in elig if r["zygosity"] == "homozygous"]
    if homs:
        return "REPORTABLE", "homozygous"
    hets = [r for r in elig if r["zygosity"] == "heterozygous"]
    a, b = hets[0], hets[1]
    same_block = a["phased"] == b["phased"] == "yes" and a["phase_set"] == b["phase_set"]
    if same_block and a["haplotype"] != "" and b["haplotype"] != "":
        if a["haplotype"] == b["haplotype"]:
            return "NOT_REPORTED", "two alleles in cis (same haplotype); this is a carrier, not biallelic"
        return "REPORTABLE", "compound heterozygous, in trans by phasing"
    # ACMG: report two P/LP alleles in an AR gene even if phase is unknown
    return "REPORTABLE", "two heterozygous alleles, phase unknown (possible compound heterozygote)"


def write_outputs(args, rows, gene_rows, genes, n_records, n_alt):
    cols = list(rows[0].keys()) if rows else ["sample", "gene", "status"]
    order = {"ELIGIBLE": 0, "REVIEW": 1, "NOT_REPORTED": 2, "EXCLUDED": 3}
    rows.sort(key=lambda r: (order.get(r["status"], 9), r["gene"], r["pos"]))
    with open(f"{args.prefix}.variants.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    gorder = {"REPORTABLE": 0, "REVIEW": 1, "CARRIER": 2, "NOT_REPORTED": 3}
    gene_rows.sort(key=lambda r: (gorder.get(r["call"], 9), r["gene"]))
    with open(f"{args.prefix}.genes.tsv", "w") as fh:
        gcols = ["gene", "call", "note", "rule", "n_eligible", "alleles", "variants"]
        w = csv.DictWriter(fh, fieldnames=gcols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(gene_rows)

    meta = json.load(open(args.meta)) if args.meta else {}
    summary = {
        "sample": args.sample, "sex": args.sex, "meta": meta,
        "params": {k: getattr(args, k) for k in ("min_stars", "min_dp", "min_gq", "min_ab",
                                                  "max_faf_dominant", "max_faf_novel_lof")},
        "counts": {"records_in_sf_regions": n_records, "records_with_alt": n_alt,
                   "variants_considered": len(rows),
                   "reportable_genes": sum(g["call"] == "REPORTABLE" for g in gene_rows),
                   "review_genes": sum(g["call"] == "REVIEW" for g in gene_rows),
                   "carrier_genes": sum(g["call"] == "CARRIER" for g in gene_rows)},
        "genes": gene_rows,
        "variants": rows,
        "gene_table": list(genes.values()),
        "overrides_used": bool(args.overrides),
    }
    with open(f"{args.prefix}.summary.json", "w") as fh:
        json.dump(summary, fh, indent=1, default=str)
    print(json.dumps(summary["counts"]), file=sys.stderr)


if __name__ == "__main__":
    main()
