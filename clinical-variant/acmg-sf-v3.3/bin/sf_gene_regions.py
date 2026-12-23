#!/usr/bin/env python3
"""Pull the ACMG SF genes out of an Ensembl GTF.

Writes three things:
  - a padded BED of gene spans (used to subset every other input)
  - a GTF with only those genes, chr-prefixed, for VEP --gtf
  - a TSV of MANE Select transcripts per gene (for picking the reporting transcript)

Ensembl uses bare chromosome names ("13"); everything downstream uses "chr13",
because the GIAB truth sets and most clinical VCFs do.
"""
import argparse
import csv
import gzip
import re
import sys

ATTR_RE = re.compile(r'(\S+) "([^"]*)"')


def ucsc(chrom):
    return "chrM" if chrom == "MT" else f"chr{chrom}"


def attrs(field):
    out = {}
    for key, val in ATTR_RE.findall(field):
        # "tag" repeats in Ensembl GTFs, so keep every value
        if key == "tag":
            out.setdefault("tag", []).append(val)
        else:
            out[key] = val
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--genes", required=True, help="acmg_sf_v3.3.tsv")
    ap.add_argument("--padding", type=int, default=5000)
    ap.add_argument("--out-bed", required=True)
    ap.add_argument("--out-gtf", required=True)
    ap.add_argument("--out-mane", required=True)
    ap.add_argument("--mane-summary", help="NCBI MANE summary, to add the RefSeq NM_ for each ENST")
    args = ap.parse_args()

    with open(args.genes) as fh:
        wanted = {row["gene"] for row in csv.DictReader(fh, delimiter="\t")}

    spans = {}
    mane = {}
    kept = []
    # only standard chromosomes; SF genes have no alt-contig copies we care about
    standard = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}

    opener = gzip.open if args.gtf.endswith(".gz") else open
    with opener(args.gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] not in standard:
                continue
            a = attrs(f[8])
            name = a.get("gene_name")
            if name not in wanted:
                continue
            f[0] = ucsc(f[0])
            kept.append(f)
            start, end = int(f[3]), int(f[4])
            if f[2] == "gene":
                if name in spans:
                    sys.exit(f"{name} appears as more than one gene record; check the GTF")
                spans[name] = (f[0], start, end, f[6], a["gene_id"])
            if f[2] == "transcript" and "MANE_Select" in a.get("tag", []):
                mane[name] = (a["transcript_id"] + "." + a.get("transcript_version", ""),
                              f[0], start, end, f[6])

    missing = sorted(wanted - set(spans))
    if missing:
        sys.exit(f"genes not found in GTF: {', '.join(missing)}")
    no_mane = sorted(wanted - set(mane))
    if no_mane:
        print(f"warning: no MANE Select transcript for {', '.join(no_mane)}", file=sys.stderr)

    with open(args.out_bed, "w") as out:
        for name, (chrom, start, end, _strand, _gid) in sorted(
                spans.items(), key=lambda kv: (chrom_key(kv[1][0]), kv[1][1])):
            out.write(f"{chrom}\t{max(0, start - 1 - args.padding)}\t{end + args.padding}\t{name}\n")

    # VEP wants a coordinate-sorted GTF before bgzip/tabix
    kept.sort(key=lambda f: (chrom_key(f[0]), int(f[3]), int(f[4])))
    with open(args.out_gtf, "w") as out:
        for f in kept:
            out.write("\t".join(f) + "\n")

    # Ensembl GTFs don't carry the RefSeq ID; NCBI's MANE summary maps ENST <-> NM
    enst2nm = {}
    if args.mane_summary:
        with gzip.open(args.mane_summary, "rt") as fh:
            header = fh.readline().lstrip("#").rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(header, line.rstrip("\n").split("\t")))
                if r["MANE_status"] == "MANE Select":
                    enst2nm[r["Ensembl_nuc"]] = r["RefSeq_nuc"]

    with open(args.out_mane, "w") as out:
        out.write("gene\tgene_id\tmane_select_enst\trefseq_nm\tchrom\ttx_start\ttx_end\tstrand\n")
        for name in sorted(mane):
            enst, chrom, start, end, strand = mane[name]
            nm = enst2nm.get(enst, "")
            if args.mane_summary and not nm:
                print(f"warning: {enst} ({name}) not in MANE summary; versions may differ", file=sys.stderr)
            out.write(f"{name}\t{spans[name][4]}\t{enst}\t{nm}\t{chrom}\t{start}\t{end}\t{strand}\n")

    print(f"{len(spans)} genes, {len(mane)} MANE Select transcripts, {len(kept)} GTF records",
          file=sys.stderr)


def chrom_key(chrom):
    c = chrom.replace("chr", "")
    return (0, int(c)) if c.isdigit() else (1, {"X": 23, "Y": 24, "M": 25}.get(c, 99))


if __name__ == "__main__":
    main()
