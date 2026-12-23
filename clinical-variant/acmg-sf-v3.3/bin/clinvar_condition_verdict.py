#!/usr/bin/env python3
"""Decide, per ClinVar variant and SF gene, whether the P/LP call is for the SF disease.

Why this exists: in the ClinVar VCF, CLNSIG is the aggregate call for the whole
variant (VCV) and CLNDN lists every condition anyone ever submitted. Nothing in
the VCF pairs a classification with a condition. A RYR1 variant that is
pathogenic for central core disease and uncertain for malignant hyperthermia
still shows CLNSIG=Pathogenic with "Malignant hyperthermia" in CLNDN. Pairing
those two fields overcounts secondary findings.

So this script goes to the submission level (SCV, submission_summary.txt.gz),
where each row is one lab's classification for the condition(s) it named, and
asks: is there a P/LP submission that names the ACMG SF disease for this gene?

Which submissions count:
  - only those ClinVar itself uses for the aggregate call
    (ContributesToAggregateClassification == yes). This drops flagged
    submissions and lower review tiers automatically;
  - if any expert panel or practice guideline submission exists, only those.

Verdicts:
  PASS                     P/LP for the SF disease, no B/VUS for the SF disease
  REVIEW_conflict_SF       P/LP and B/LB/VUS both submitted for the SF disease
  REVIEW_umbrella_generic  P/LP only under labels like "Hereditary cancer-predisposing
                           syndrome" or "not provided"
  FAIL_other_disease_only  P/LP only for a different disease (e.g. RYR1 myopathy)
  FAIL_not_PLP_for_SF      the SF disease was assessed and called B/LB/VUS
  NO_USABLE_SCV            no contributing submissions found for this variant
"""
import argparse
import csv
import gzip
import re
import sys
import unicodedata
from collections import Counter, defaultdict

import pysam

PLP = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic",
       "pathogenic, low penetrance", "likely pathogenic, low penetrance"}
VUS = {"uncertain significance", "vus-high", "vus-mid", "vus-low"}
BLB = {"benign", "likely benign", "benign/likely benign"}

EXPERT = {"reviewed by expert panel", "practice guideline"}
UNUSABLE = {"flagged submission", "no classification provided"}

# Labels that name no specific disease. Kept strict on purpose: a P/LP call
# under "Hereditary cancer-predisposing syndrome" is real evidence, but it does
# not say which syndrome, so it goes to review rather than straight to a report.
UMBRELLA = re.compile(
    r"hereditary cancer|cancer predisposition|cancer-predisposing|familial cancer$"
    r"|cardiovascular phenotype|^cardiomyopathy$|^primary familial cardiomyopathy$"
    r"|^familial cardiomyopathy$|^cardiac arrhythmia$|^arrhythmia$|sudden cardiac death"
    r"|^sudden unexplained death|^hereditary disease$|^hereditary cardiovascular")
GENERIC = re.compile(
    r"^not provided$|^not specified$|^see cases$|inborn genetic diseases|^na$|^-$"
    r"|-related (disorder|condition|disease)s?$|^[a-z0-9]+ related disorder$")

STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
}

SCV_RANK = {"SF": 0, "EXCLUDE": 1, "OTHER": 2, "UMBRELLA": 3, "GENERIC": 4}


def load_terms(path, genes):
    terms = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            inc = re.compile(row["include"], re.I)
            exc = re.compile(row["exclude"], re.I) if row["exclude"] else None
            terms[row["gene"]] = (inc, exc)
    missing = genes - set(terms)
    if missing:
        sys.exit(f"no condition terms for: {', '.join(sorted(missing))}")
    return terms


def condition_names(reported):
    """'C123:Name A;na:Name B' -> ['name a', 'name b']"""
    names = []
    for part in reported.split(";"):
        part = part.strip()
        if not part:
            continue
        name = part.split(":", 1)[1] if ":" in part else part
        # strip accents so "Muir-Torré" matches "muir-torre"
        name = unicodedata.normalize("NFKD", name).encode("ascii", "ignore").decode()
        names.append(name.strip().lower())
    return names


def classify_condition(name, gene, terms):
    inc, exc = terms[gene]
    # generic first, so "MEN1-related disorder" is not read as MEN1 syndrome
    if GENERIC.search(name):
        return "GENERIC"
    # then exclusions: "Marfan lipodystrophy syndrome" is not Marfan syndrome
    if exc and exc.search(name):
        return "EXCLUDE"
    if inc.search(name):
        return "SF"
    if UMBRELLA.search(name):
        return "UMBRELLA"
    return "OTHER"


def sig_class(sig):
    s = sig.strip().lower()
    if s in PLP:
        return "PLP"
    if s in VUS:
        return "VUS"
    if s in BLB:
        return "BLB"
    return "NA"


def vcv_stars(revstat):
    return STARS.get(revstat, 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--clinvar-vcf", required=True, help="ClinVar VCF already restricted to SF regions")
    ap.add_argument("--scv", required=True, help="submission_summary (full or pre-filtered), gzipped")
    ap.add_argument("--genes", required=True)
    ap.add_argument("--terms", required=True)
    ap.add_argument("--out-verdict", required=True)
    ap.add_argument("--out-evidence", required=True)
    ap.add_argument("--out-audit", required=True)
    args = ap.parse_args()

    with open(args.genes) as fh:
        genes = {r["gene"] for r in csv.DictReader(fh, delimiter="\t")}
    terms = load_terms(args.terms, genes)

    # 1. variants in SF genes, from the VCF
    variants = {}
    vcf = pysam.VariantFile(args.clinvar_vcf)
    for rec in vcf:
        info = rec.info
        geneinfo = info.get("GENEINFO")
        if not geneinfo:
            continue
        symbols = {g.split(":")[0] for g in geneinfo.split("|")}
        sf_hits = symbols & genes
        if not sf_hits:
            continue
        clnsig = "|".join(info.get("CLNSIG", ())) or "."
        revstat = ",".join(info.get("CLNREVSTAT", ())) or "."
        variants[rec.id] = {
            "chrom": rec.chrom, "pos": rec.pos, "ref": rec.ref, "alt": rec.alts[0] if rec.alts else ".",
            "genes": sorted(sf_hits), "clnsig": clnsig, "clnrevstat": revstat,
            "stars": vcv_stars(revstat),
        }
    print(f"{len(variants)} ClinVar variants in SF genes", file=sys.stderr)

    # 2. submissions for those variants
    scvs = defaultdict(list)
    opener = gzip.open if args.scv.endswith(".gz") else open
    with opener(args.scv, "rt") as fh:
        header = None
        for line in fh:
            if line.startswith("##"):
                continue
            # the file opens with "#VariationID: the identifier..." comment lines,
            # so the real header is the first tab-separated line with many fields
            if header is None and line.lstrip("#").startswith("VariationID") and line.count("\t") >= 10:
                header = line.lstrip("#").rstrip("\n").split("\t")
                continue
            if header is None or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] not in variants:
                continue
            row = dict(zip(header, f))
            scvs[f[0]].append(row)

    audit = Counter()
    with open(args.out_verdict, "w") as vout, open(args.out_evidence, "w") as eout:
        vcols = ["variation_id", "gene", "chrom", "pos", "ref", "alt", "clnsig", "clnrevstat", "stars",
                 "verdict", "basis", "n_plp_sf", "n_vus_sf", "n_blb_sf", "n_plp_other", "n_plp_umbrella",
                 "low_penetrance", "sf_conditions", "other_plp_conditions", "sf_submitters"]
        ecols = ["variation_id", "gene", "scv", "submitter", "review_status", "classification",
                 "sig_class", "scv_condition_class", "conditions", "contributes", "used"]
        vw = csv.writer(vout, delimiter="\t", lineterminator="\n")
        ew = csv.writer(eout, delimiter="\t", lineterminator="\n")
        vw.writerow(vcols)
        ew.writerow(ecols)

        for vid, v in variants.items():
            rows = scvs.get(vid, [])
            for gene in v["genes"]:
                usable = [r for r in rows
                          if r.get("ReviewStatus", "") not in UNUSABLE
                          and r.get("ContributesToAggregateClassification", "yes") == "yes"]
                basis = "contributing"
                expert = [r for r in usable if r.get("ReviewStatus") in EXPERT]
                if expert:
                    usable, basis = expert, "expert_panel"

                usable_ids = {id(r) for r in usable}
                tally = Counter()
                sf_conds, other_conds, sf_subs = set(), set(), set()
                low_pen = False
                any_plp = False
                for r in rows:
                    names = condition_names(r.get("ReportedPhenotypeInfo", ""))
                    classes = [classify_condition(n, gene, terms) for n in names] or ["GENERIC"]
                    scv_class = min(classes, key=SCV_RANK.get)
                    sc = sig_class(r.get("ClinicalSignificance", ""))
                    used = id(r) in usable_ids
                    ew.writerow([vid, gene, r.get("SCV"), r.get("Submitter"), r.get("ReviewStatus"),
                                 r.get("ClinicalSignificance"), sc, scv_class, "; ".join(names),
                                 r.get("ContributesToAggregateClassification", ""), "yes" if used else "no"])
                    if not used:
                        continue
                    if sc == "PLP":
                        any_plp = True
                        for n, c in zip(names, classes):
                            audit[(gene, c, n)] += 1
                    tally[(sc, scv_class)] += 1
                    if sc == "PLP" and scv_class == "SF":
                        sf_conds.update(n for n, c in zip(names, classes) if c == "SF")
                        sf_subs.add(r.get("Submitter", ""))
                        if "low penetrance" in r.get("ClinicalSignificance", "").lower():
                            low_pen = True
                    elif sc == "PLP":
                        other_conds.update(names)

                n_plp_sf = tally[("PLP", "SF")]
                n_vus_sf = tally[("VUS", "SF")]
                n_blb_sf = tally[("BLB", "SF")]
                n_plp_other = tally[("PLP", "EXCLUDE")] + tally[("PLP", "OTHER")]
                n_plp_umb = tally[("PLP", "UMBRELLA")] + tally[("PLP", "GENERIC")]

                # only keep rows where somebody called it P/LP somewhere
                vcv_plp = "athogenic" in v["clnsig"] and "onflicting" not in v["clnsig"]
                if not any_plp and not vcv_plp and "onflicting" not in v["clnsig"]:
                    continue

                if not usable:
                    verdict = "NO_USABLE_SCV"
                elif n_plp_sf and not (n_vus_sf or n_blb_sf):
                    verdict = "PASS"
                elif n_plp_sf:
                    verdict = "REVIEW_conflict_SF"
                elif n_plp_umb and not n_plp_other:
                    verdict = "REVIEW_umbrella_generic"
                elif n_plp_other:
                    verdict = "FAIL_other_disease_only"
                elif n_vus_sf or n_blb_sf:
                    verdict = "FAIL_not_PLP_for_SF"
                else:
                    verdict = "NO_PLP"

                vw.writerow([vid, gene, v["chrom"], v["pos"], v["ref"], v["alt"], v["clnsig"],
                             v["clnrevstat"], v["stars"], verdict, basis, n_plp_sf, n_vus_sf, n_blb_sf,
                             n_plp_other, n_plp_umb, "yes" if low_pen else "no",
                             "; ".join(sorted(sf_conds)), "; ".join(sorted(other_conds)),
                             "; ".join(sorted(sf_subs))])

    with open(args.out_audit, "w") as aout:
        aout.write("gene\tclass\tcondition\tn_plp_scv\n")
        for (gene, cls, name), n in sorted(audit.items(), key=lambda kv: (kv[0][0], kv[0][1], -kv[1])):
            aout.write(f"{gene}\t{cls}\t{name}\t{n}\n")


if __name__ == "__main__":
    main()
