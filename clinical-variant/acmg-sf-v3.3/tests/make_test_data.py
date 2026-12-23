#!/usr/bin/env python3
"""Build the two test samples from GIAB HG002 plus spiked-in ClinVar variants.

HG002 on its own has no reportable SF findings (as you'd hope for a healthy
volunteer), which makes for a dull test. So I add known ClinVar variants, each
picked to exercise one rule. Variants are looked up by VariationID in the
ClinVar VCF, so the coordinates always match the release in use.

  HG002_spiked  male (XY), real HG002 calls in the SF regions plus spikes
  SYNTH_XX      female (XX), spikes only, for the X-linked and recessive rules

These are test fixtures. The genotypes are made up; HG002 does not carry them.
"""
import argparse
import os

import pysam

# (variation_id, GT, extra FORMAT fields, what it tests)
HG002_SPIKES = [
    ("633101", "0|1", {"AD": (24, 6), "DP": 30, "GQ": 45}, "BRCA2 frameshift, AD gene -> reportable; low AB flag"),
    ("5294", "1|0", {}, "MUTYH, first allele"),
    ("5293", "0|1", {}, "MUTYH, second allele in trans -> biallelic, phased"),
    ("9", "1|1", {}, "HFE C282Y homozygote -> reportable"),
    ("47175", "0|1", {}, "TTN nonsense -> reportable"),
    ("132137", "1|0", {}, "TTN missense P/LP -> not reported (truncating only)"),
    ("195028", "1", {}, "GLA hemizygous in a male -> reportable"),
    ("431489", "0|1", {}, "APOB frameshift: LoF in a gain-of-function gene -> review"),
    ("1030857", "0|1", {}, "RYR1 P/LP for myopathy only -> excluded"),
    ("2491048", "1|0", {}, "LDLR P under a generic label only -> review"),
]
SYNTH_XX_SPIKES = [
    ("222141", "0/1", {}, "GLA heterozygous female -> reportable"),
    ("458635", "0/1", {}, "ABCD1 single het female -> not reported"),
    ("142604", "0/1", {}, "MUTYH, unphased het"),
    ("140877", "0/1", {}, "MUTYH, second unphased het -> reportable, phase unknown"),
    ("1902", "0/1", {}, "BTD single het -> carrier, not reported"),
    ("3702", "0/1", {}, "LDLR missense -> reportable (FH)"),
    ("488705", "0/1", {}, "LMNA P/LP for non-cardiac disease -> excluded"),
    ("12364", "0/1", {"AD": (52, 8), "DP": 60, "GQ": 60}, "TP53 at 13% VAF -> reportable with CHIP flag"),
]


def clinvar_index(path, wanted):
    out = {}
    for rec in pysam.VariantFile(path):
        if rec.id in wanted:
            out[rec.id] = (rec.chrom, rec.pos, rec.ref, rec.alts[0])
    missing = set(wanted) - set(out)
    if missing:
        raise SystemExit(f"VariationIDs not in ClinVar VCF: {', '.join(sorted(missing))}")
    return out


def make_header(template, sample):
    h = pysam.VariantHeader()
    for rec in template.header.records:
        if rec.type in ("CONTIG", "FILTER", "INFO", "FORMAT"):
            h.add_record(rec)
    for fid, num, typ, desc in (("DP", 1, "Integer", "Read depth"),
                                ("GQ", 1, "Integer", "Genotype quality")):
        if fid not in h.formats:
            h.formats.add(fid, num, typ, desc)
    h.add_meta("source", "acmg-sf-v3.3 test fixture: GIAB HG002 v5.0q + spiked ClinVar variants")
    h.add_sample(sample)
    return h


def parse_gt(gt):
    phased = "|" in gt
    alleles = tuple(None if a == "." else int(a) for a in gt.replace("|", "/").split("/"))
    return alleles, phased


def write_sample(out_path, header, base_records, spikes, coords):
    records = []
    for rec in base_records:
        records.append((rec.chrom, rec.pos, rec))
    for vid, gt, extra, _why in spikes:
        records.append((coords[vid][0], coords[vid][1], (vid, gt, extra)))
    order = {c: i for i, c in enumerate(header.contigs)}
    records.sort(key=lambda r: (order[r[0]], r[1]))

    sample = list(header.samples)[0]
    with pysam.VariantFile(out_path, "wz", header=header) as out:
        for chrom, pos, item in records:
            if isinstance(item, tuple):
                vid, gt, extra = item
                _, _, ref, alt = coords[vid]
                new = out.new_record(contig=chrom, start=pos - 1, alleles=(ref, alt), id=f"spike_{vid}",
                                     qual=30, filter="PASS")
            else:
                new = out.new_record(contig=chrom, start=pos - 1, alleles=item.alleles,
                                     qual=item.qual, filter=list(item.filter.keys()) or None)
                for k, v in item.info.items():
                    new.info[k] = v
                src = item.samples[0]
                gt = "|".join("." if a is None else str(a) for a in src["GT"]) if src.phased else \
                     "/".join("." if a is None else str(a) for a in src["GT"])
                extra = {"AD": src.get("AD")} if src.get("AD") else {}
            alleles, phased = parse_gt(gt)
            new.samples[sample]["GT"] = alleles
            new.samples[sample].phased = phased
            for k, v in extra.items():
                new.samples[sample][k] = v
            out.write(new)
    pysam.tabix_index(out_path, preset="vcf", force=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hg002", required=True, help="HG002 v5.0q VCF already cut to the SF regions")
    ap.add_argument("--clinvar", required=True, help="ClinVar VCF (chr-prefixed, normalized)")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    wanted = {s[0] for s in HG002_SPIKES + SYNTH_XX_SPIKES}
    coords = clinvar_index(args.clinvar, wanted)
    os.makedirs(args.outdir, exist_ok=True)

    hg = pysam.VariantFile(args.hg002)
    base = list(hg)
    spiked_pos = {coords[s[0]][:2] for s in HG002_SPIKES}
    clash = [r for r in base if (r.chrom, r.pos) in spiked_pos]
    if clash:
        raise SystemExit(f"spike position already has an HG002 call: {clash[0].chrom}:{clash[0].pos}")

    write_sample(os.path.join(args.outdir, "HG002_spiked.sf.vcf.gz"),
                 make_header(hg, "HG002_spiked"), base, HG002_SPIKES, coords)
    write_sample(os.path.join(args.outdir, "SYNTH_XX.sf.vcf.gz"),
                 make_header(hg, "SYNTH_XX"), [], SYNTH_XX_SPIKES, coords)

    with open(os.path.join(args.outdir, "spikes.tsv"), "w") as fh:
        fh.write("sample\tvariation_id\tchrom\tpos\tref\talt\tgenotype\tpurpose\n")
        for name, spikes in (("HG002_spiked", HG002_SPIKES), ("SYNTH_XX", SYNTH_XX_SPIKES)):
            for vid, gt, _extra, why in spikes:
                c = coords[vid]
                fh.write(f"{name}\t{vid}\t{c[0]}\t{c[1]}\t{c[2]}\t{c[3]}\t{gt}\t{why}\n")


if __name__ == "__main__":
    main()
