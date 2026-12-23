#!/usr/bin/env python3
"""Decide what to do with allele-defining positions the sample's VCF never mentions.

PharmCAT reads an absent position as a no-call, which is the honest default: a VCF
that lists only variant sites cannot tell "this base is reference" apart from "this
base was never looked at". Its preprocessor leaves absent positions out of the file
and offers --absent-to-ref to add them all back as 0/0 in one go.

This script sits between the two. It walks PharmCAT's own positions file, so every
record it writes has the representation the allele definitions expect, and decides
each absent position separately:

  callable  a position inside the sample's callable regions becomes 0/0, because the
            sequencing did look there and found nothing; outside them it stays ./.
  none      nothing is filled
  all       everything is filled, which is what a naive pipeline does

Indels are tallied apart. Consecutive reference bases do not prove a small insertion
or deletion is absent, so a filled indel is a weaker claim than a filled SNV, and the
report says how many there were.

Writes the merged VCF and a per-position audit table.
"""
import argparse
import gzip
import sys


def open_text(path):
    opener = gzip.open if str(path).endswith(('.gz', '.bgz')) else open
    return opener(path, 'rt')


def load_bed(path):
    """chrom -> merged, sorted (start, end) spans, half-open."""
    by_chrom = {}
    with open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            f = line.split('\t')
            if len(f) < 3:
                sys.exit(f'{path}: not a BED line: {line.rstrip()}')
            by_chrom.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    for chrom, spans in by_chrom.items():
        spans.sort()
        merged = [list(spans[0])]
        for start, end in spans[1:]:
            if start <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([start, end])
        by_chrom[chrom] = [tuple(x) for x in merged]
    return by_chrom


def covers(spans, start, end):
    """Is [start, end) wholly inside one span? Binary search over merged spans."""
    lo, hi = 0, len(spans) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        s, e = spans[mid]
        if end <= s:
            hi = mid - 1
        elif start >= e:
            lo = mid + 1
        else:
            return start >= s and end <= e
    return False


def gene_of(info):
    for field in info.split(';'):
        if field.startswith('PX='):
            return field[3:].split(',')[0]
    return '.'


def is_indel(ref, alt):
    return len(ref) > 1 or any(len(a) != len(ref) for a in alt.split(',') if a not in ('.', '*'))


def read_sample(path):
    """header lines, sample name, and {(chrom, pos): [record lines]} from the sample VCF."""
    header, records, sample = [], {}, None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith('##'):
                header.append(line)
                continue
            if line.startswith('#CHROM'):
                columns = line.rstrip('\n').split('\t')
                if len(columns) != 10:
                    sys.exit(f'{path}: expected one sample column, found {len(columns) - 9}')
                sample = columns[9]
                header.append(line)
                continue
            f = line.rstrip('\n').split('\t')
            records.setdefault((f[0], int(f[1])), []).append(f)
    if sample is None:
        sys.exit(f'{path}: no #CHROM header line')
    return header, sample, records


def genotype_of(fields):
    keys = fields[8].split(':')
    if 'GT' not in keys:
        return './.'
    return fields[9].split(':')[keys.index('GT')]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--vcf', required=True, help='PharmCAT-preprocessed VCF, one sample')
    p.add_argument('--positions', required=True, help='pharmcat_positions.vcf.bgz')
    p.add_argument('--mode', required=True, choices=['callable', 'none', 'all'])
    p.add_argument('--callable-bed', help='regions the sample was actually called in')
    p.add_argument('--out-vcf', required=True)
    p.add_argument('--audit', required=True, help='per-position audit TSV')
    args = p.parse_args()

    if args.mode == 'callable' and not args.callable_bed:
        sys.exit('--mode callable needs --callable-bed')
    spans = load_bed(args.callable_bed) if args.callable_bed else {}

    header, sample, sample_records = read_sample(args.vcf)
    counts = {}
    seen = set()

    with open(args.out_vcf, 'w') as out, open(args.audit, 'w') as audit:
        for line in header:
            if line.startswith('#CHROM'):
                out.write('##FILTER=<ID=FilledRef,Description="genotype set to 0/0 by '
                          'fill_reference_calls.py because the position lies in the '
                          "sample's callable regions\">\n")
            out.write(line)
        audit.write('gene\tchrom\tpos\tref\tvariant_type\tstatus\tgenotype\n')

        with open_text(args.positions) as positions:
            for line in positions:
                if line.startswith('#'):
                    continue
                f = line.rstrip('\n').split('\t')
                chrom, pos, ref, alt, info = f[0], int(f[1]), f[3], f[4], f[7]
                gene = gene_of(info)
                vtype = 'indel' if is_indel(ref, alt) else 'snv'
                key = (chrom, pos)
                seen.add(key)

                called = [r for r in sample_records.get(key, [])
                          if genotype_of(r).replace('|', '/') not in ('./.', '.')]
                if called:
                    status, genotype = 'called', genotype_of(called[0])
                    for record in sample_records[key]:
                        out.write('\t'.join(record) + '\n')
                else:
                    if args.mode == 'none':
                        status = 'missing_not_filled'
                    elif args.mode == 'all':
                        status = 'filled_assumed'
                    elif covers(spans.get(chrom, []), pos - 1, pos - 1 + len(ref)):
                        status = 'filled_callable'
                    else:
                        status = ('missing_outside_callable' if spans.get(chrom)
                                  else 'missing_no_callable_bed')
                    genotype = '0/0' if status.startswith('filled') else './.'
                    # PharmCAT's own REF/ALT, so the representation always matches the
                    # allele definitions, indels included
                    out.write('\t'.join([
                        chrom, str(pos), f[2], ref, alt, '.',
                        'FilledRef' if status.startswith('filled') else '.',
                        info, 'GT', genotype,
                    ]) + '\n')

                counts[(gene, vtype, status)] = counts.get((gene, vtype, status), 0) + 1
                audit.write(f'{gene}\t{chrom}\t{pos}\t{ref}\t{vtype}\t{status}\t{genotype}\n')

        # anything the sample had that is not an allele-defining position: keep it, so
        # nothing is silently dropped, but it plays no part in the audit
        for key, records in sorted(sample_records.items()):
            if key not in seen:
                for record in records:
                    out.write('\t'.join(record) + '\n')

    total = sum(counts.values())
    filled = sum(n for (_, _, s), n in counts.items() if s.startswith('filled'))
    filled_indels = sum(n for (_, t, s), n in counts.items()
                        if t == 'indel' and s.startswith('filled'))
    missing = sum(n for (_, _, s), n in counts.items() if s.startswith('missing'))
    print(f'{sample}: {total} allele-defining positions, {total - filled - missing} genotyped, '
          f'{filled} filled as reference ({filled_indels} of them indels), '
          f'{missing} left as no-calls', file=sys.stderr)


if __name__ == '__main__':
    main()
