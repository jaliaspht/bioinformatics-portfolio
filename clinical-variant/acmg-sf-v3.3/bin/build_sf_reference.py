#!/usr/bin/env python3
"""Build a GRCh38 FASTA that only carries real sequence inside the SF gene regions.

Everything outside the regions is N. Chromosome names and lengths match the full
reference, so coordinates stay genomic and any GRCh38 VCF lines up with it.
After bgzip the file is a few MB instead of 3 GB, which is what lets the whole
pipeline (bcftools norm + VEP in GTF mode) run on a laptop and in CI.

Only use this for variants inside the regions it was built from. The pipeline
restricts every input VCF to those regions before anything reads the FASTA.

The source can be a local FASTA or a URL with a .fai next to it; htslib fetches
just the byte ranges it needs.
"""
import argparse
import sys
from collections import defaultdict

import pysam

LINE = 60


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", required=True, help="GRCh38 FASTA path or URL (chr-prefixed names)")
    ap.add_argument("--bed", required=True)
    ap.add_argument("--out", required=True, help="uncompressed FASTA; bgzip it afterwards")
    args = ap.parse_args()

    regions = defaultdict(list)
    with open(args.bed) as fh:
        for line in fh:
            chrom, start, end = line.split("\t")[:3]
            regions[chrom].append((int(start), int(end)))

    src = pysam.FastaFile(args.source)
    lengths = dict(zip(src.references, src.lengths))

    n_line = b"N" * LINE + b"\n"
    with open(args.out, "wb") as out:
        for chrom in sorted(regions, key=chrom_key):
            if chrom not in lengths:
                sys.exit(f"{chrom} not in source FASTA")
            length = lengths[chrom]
            out.write(f">{chrom}\n".encode())
            # walk line by line only where there is real sequence; write the
            # all-N stretches in bulk (otherwise this is 50M Python iterations)
            line_no = 0
            n_lines = (length + LINE - 1) // LINE
            for start, end in merge(regions[chrom]):
                end = min(end, length)
                first, last = start // LINE, (end - 1) // LINE
                if first > line_no:
                    out.write(n_line * (first - line_no))
                block_start = max(first, line_no) * LINE
                block_end = min((last + 1) * LINE, length)
                block = bytearray(b"N" * (block_end - block_start))
                lo = max(start, block_start)
                block[lo - block_start:end - block_start] = src.fetch(chrom, lo, end).upper().encode()
                for i in range(0, len(block), LINE):
                    out.write(bytes(block[i:i + LINE]) + b"\n")
                line_no = last + 1
            tail = n_lines - line_no
            if tail > 1:
                out.write(n_line * (tail - 1))
            if tail >= 1:
                rem = length - (n_lines - 1) * LINE
                out.write(b"N" * rem + b"\n")
            print(f"{chrom}: {len(regions[chrom])} regions", file=sys.stderr)


def merge(intervals):
    # merge anything closer than two FASTA lines, so two regions never share a
    # line (the writer above assumes each line belongs to at most one region)
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1] + 2 * LINE:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def chrom_key(chrom):
    c = chrom.replace("chr", "")
    return (0, int(c)) if c.isdigit() else (1, {"X": 23, "Y": 24, "M": 25}.get(c, 99))


if __name__ == "__main__":
    main()
