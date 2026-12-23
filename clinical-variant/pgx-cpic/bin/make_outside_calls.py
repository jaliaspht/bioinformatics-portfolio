#!/usr/bin/env python3
"""Turn CYP2D6 and HLA calls from other tools into a PharmCAT outside-call file.

PharmCAT will not call CYP2D6, HLA-A or HLA-B from a VCF: CYP2D6 phenotype turns on
copy number and hybrid genes that SNVs cannot show, and the HLA region is too
polymorphic for short reads on a linear reference. Both are supplied as "outside
calls", a TSV that PharmCAT trusts over anything it matched itself.

Inputs are PyPGx for CYP2D6 and T1K for HLA-A/HLA-B, both from a CRAM.

Because an outside call overrides the matcher, a shaky call is worse than none. The
HLA rules here are deliberately conservative:

  * both alleles called above the quality floor -> hand PharmCAT the diplotype, and
    let it work out every positive and negative the CPIC guidelines ask about
  * only one allele confident, and it is a CPIC risk allele -> report that allele as
    positive, which is true whatever the other allele turns out to be
  * only one allele confident and it is not a risk allele -> report nothing, because
    the risk allele could be hiding on the other chromosome
  * T1K returned a list of candidates that do not agree at two fields -> not a call

Everything declined is written to the notes file, and the report lists the drugs that
went unanswered rather than letting silence read as a negative result.
"""
import argparse
import csv
import re
import sys

# T1K names alleles like HLA-B*15:02:01; CPIC works at two fields
TWO_FIELD = re.compile(r'^(HLA-[AB])\*(\d+:\d+)')

# the alleles CPIC has guidelines for. A confident single allele is enough to call
# these positive: the second chromosome cannot make a present allele absent.
RISK_ALLELES = {
    'HLA-A': {'*31:01'},
    'HLA-B': {'*15:02', '*57:01', '*58:01'},
}


def pypgx_cyp2d6(path, notes):
    """Read PyPGx's results table (data.tsv out of its results archive)."""
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
    if not rows:
        notes.append('CYP2D6: PyPGx returned no row')
        return None
    genotype = (rows[0].get('Genotype') or '').strip()
    if not genotype or genotype in ('.', 'NA'):
        notes.append('CYP2D6: PyPGx could not call a diplotype')
        return None
    # PyPGx writes *36+*10; PharmCAT wants a space on either side of the plus
    genotype = re.sub(r'\s*\+\s*', ' + ', genotype)
    if 'xN' in genotype:
        notes.append(f'CYP2D6: copy number unknown in "{genotype}", which CPIC cannot score')
        return None
    if genotype.count('/') != 1:
        notes.append(f'CYP2D6: "{genotype}" is not a diplotype PharmCAT can read')
        return None
    return genotype


def t1k_allele(name, candidates, quality, floor):
    """A two-field allele name, or None when the candidates disagree or quality is low."""
    if name == '.' or quality < floor:
        return None
    groups = {m.group(2) for m in (TWO_FIELD.match(c) for c in candidates) if m}
    if len(groups) != 1:
        return None
    return '*' + groups.pop()


def t1k_hla(path, genes, floor, notes):
    """Read t1k_genotype.tsv into {gene: (diplotype, phenotype)} for the outside file."""
    calls = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) < 8 or f[0] not in genes:
                continue
            gene = f[0]
            alleles = []
            for name, _abundance, quality in (f[2:5], f[5:8]):
                try:
                    q = float(quality)
                except ValueError:
                    q = -1.0
                alleles.append(t1k_allele(name.split(',')[0], name.split(','), q, floor))

            confident = [a for a in alleles if a]
            if len(confident) == 2:
                calls[gene] = ('/'.join(confident), None)
            elif len(confident) == 1:
                allele = confident[0]
                if allele in RISK_ALLELES.get(gene, ()):
                    # true whatever sits on the other chromosome
                    calls[gene] = (None, f'{allele} positive')
                    notes.append(f'{gene}: only {allele} was called confidently, so it is '
                                 f'reported as positive and the second allele is left open')
                else:
                    notes.append(f'{gene}: only one allele ({allele}) passed quality {floor:g}; '
                                 f'a risk allele on the other chromosome cannot be ruled out')
            else:
                notes.append(f'{gene}: no allele passed quality {floor:g}')
    for gene in genes:
        if gene not in calls and not any(n.startswith(gene + ':') for n in notes):
            notes.append(f'{gene}: T1K reported nothing')
    return calls


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sample', required=True)
    p.add_argument('--cyp2d6', help='PyPGx results TSV')
    p.add_argument('--t1k', help='t1k_genotype.tsv')
    p.add_argument('--hla-genes', default='HLA-A,HLA-B')
    p.add_argument('--min-hla-quality', type=float, default=10.0,
                   help='T1K says to ignore quality <= 0; the default here is stricter '
                        'because a wrong outside call overrides the matcher')
    p.add_argument('--extra', help='an outside-call TSV from the samplesheet, merged in last')
    p.add_argument('--out', required=True)
    p.add_argument('--notes', required=True, help='TSV of genes left uncalled, and why')
    args = p.parse_args()

    genes = [g.strip() for g in args.hla_genes.split(',') if g.strip()]
    notes, lines, seen = [], [], set()

    if args.cyp2d6:
        call = pypgx_cyp2d6(args.cyp2d6, notes)
        if call:
            lines.append(f'CYP2D6\t{call}')
            seen.add('CYP2D6')

    if args.t1k:
        for gene, (diplotype, phenotype) in t1k_hla(args.t1k, genes, args.min_hla_quality, notes).items():
            # columns: gene, diplotype, phenotype, activity score
            lines.append(f'{gene}\t{diplotype or ""}\t{phenotype or ""}')
            seen.add(gene)

    # anything the samplesheet supplied wins: it came from whoever ran the pipeline
    if args.extra:
        with open(args.extra) as fh:
            for line in fh:
                if line.startswith('#') or not line.strip():
                    continue
                gene = line.split('\t')[0].strip()
                lines = [x for x in lines if not x.startswith(gene + '\t')]
                notes = [n for n in notes if not n.startswith(gene + ':')]
                lines.append(line.rstrip('\n'))
                seen.add(gene)

    with open(args.out, 'w') as out:
        out.write(f'# outside calls for {args.sample}\n')
        for line in lines:
            out.write(line + '\n')

    with open(args.notes, 'w') as out:
        out.write('gene\treason\n')
        for note in notes:
            gene, _, reason = note.partition(':')
            out.write(f'{gene.strip()}\t{reason.strip() or note}\n')

    print(f'{args.sample}: outside calls for {sorted(seen) or "nothing"}; '
          f'{len(notes)} note(s)', file=sys.stderr)


if __name__ == '__main__':
    main()
