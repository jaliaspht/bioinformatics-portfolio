#!/usr/bin/env python3
"""Assemble a GRCh38 skeleton: real bases only where the test reads sit.

Contig names and lengths come from the real reference's .fai, so anything aligned
against GRCh38 still matches. Everywhere outside the fetched windows is N, which
keeps the file small enough to build in CI and makes it obvious that no other locus
is being tested.

Only the contigs carrying a window are written, because samtools and bcftools work
from the region they are asked about, not from the whole file.
"""
import argparse
import re


def read_windows(path):
    """FASTA from `samtools faidx fasta chr:start-end` -> {contig: [(start, seq)]}."""
    windows = {}
    contig = start = None
    chunks = []

    def flush():
        if contig is not None:
            windows.setdefault(contig, []).append((start, ''.join(chunks)))

    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                flush()
                m = re.match(r'>(\S+):(\d+)-(\d+)', line)
                if not m:
                    raise SystemExit(f'not a region header: {line}')
                contig, start = m.group(1), int(m.group(2)) - 1  # to 0-based
                chunks = []
            elif line:
                chunks.append(line)
    flush()
    return windows


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--fai', required=True, help='.fai of the real reference')
    p.add_argument('--sequences', required=True, help='FASTA of the fetched windows')
    p.add_argument('--out', required=True)
    p.add_argument('--line-length', type=int, default=60)
    args = p.parse_args()

    lengths = {}
    with open(args.fai) as fh:
        for line in fh:
            name, length = line.split('\t')[:2]
            lengths[name] = int(length)

    windows = read_windows(args.sequences)
    written = 0
    with open(args.out, 'w') as out:
        for contig, pieces in windows.items():
            if contig not in lengths:
                raise SystemExit(f'{contig} is not in {args.fai}')
            seq = bytearray(b'N' * lengths[contig])
            for start, piece in pieces:
                seq[start:start + len(piece)] = piece.upper().encode()
                written += len(piece)
            out.write(f'>{contig}\n')
            for i in range(0, len(seq), args.line_length):
                out.write(seq[i:i + args.line_length].decode() + '\n')

    print(f'{args.out}: {len(windows)} contig(s), {written:,} real bases')


if __name__ == '__main__':
    main()
