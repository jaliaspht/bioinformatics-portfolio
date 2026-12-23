#!/usr/bin/env python3
"""Join PharmCAT's report JSON with our own call QC into one summary per sample.

PharmCAT answers "which diplotype best fits these genotypes". It will happily return
Reference/Reference for a gene whose defining positions were never in the VCF, with
a note buried in the messages. This script turns that into something a reader can act
on: every gene carries how many of its positions were actually called, and a gene
that is too thin is marked `partial` so the report can hold the recommendation back
instead of printing a confident phenotype built on absence of data.

Writes genes.tsv, drugs.tsv and a single JSON blob for the PDF renderer.
"""
import argparse
import csv
import json
import sys
from collections import defaultdict

CPIC_SOURCE = 'CPIC Guideline Annotation'

# genes PharmCAT never matches from a VCF; without an outside call they stay unanswered
OUTSIDE_ONLY = ('CYP2D6', 'HLA-A', 'HLA-B', 'MT-RNR1')


def flat(text):
    """One TSV cell. CPIC recommendation and implication text carries newlines."""
    return ' '.join((text or '').split())


def read_audit(path):
    per_gene = defaultdict(lambda: defaultdict(int))
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            gene = per_gene[row['gene']]
            gene[row['status']] += 1
            gene['total'] += 1
            if row['variant_type'] == 'indel' and row['status'].startswith('filled'):
                # not under a "filled" key: the tallies below sum by status prefix
                gene['indel_fills'] += 1
    return per_gene


def genes_in_lookup(lookup):
    """Which genes a recommendation was matched on.

    PharmCAT writes lookupKey as a gene->phenotype map on a diplotype, but as a list
    of those maps on an annotation, because one annotation can cover several genes
    (amitriptyline is matched on CYP2D6 and CYP2C19 together).
    """
    if isinstance(lookup, dict):
        return set(lookup)
    if isinstance(lookup, list):
        return {gene for item in lookup if isinstance(item, dict) for gene in item}
    return set()


def diplotype_labels(gene_block, key):
    out = []
    for dip in gene_block.get(key) or []:
        label = dip.get('label')
        if label and label not in out:
            out.append(label)
    return out


def phenotype_of(gene_block):
    phenos, scores = [], []
    for dip in gene_block.get('recommendationDiplotypes') or []:
        for p in dip.get('phenotypes') or []:
            if p not in phenos:
                phenos.append(p)
        score = dip.get('activityScore')
        # compare as text: the JSON gives 2.0 while the list already holds "2.0"
        if score is not None and str(score) not in scores:
            scores.append(str(score))
    return phenos, scores


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sample', required=True)
    p.add_argument('--sex', default='unknown')
    p.add_argument('--report-json', required=True, help='PharmCAT *.report.json')
    p.add_argument('--audit', required=True, help='audit TSV from fill_reference_calls.py')
    p.add_argument('--outside-notes', help='TSV of genes left uncalled by the outside callers')
    p.add_argument('--frequencies', help='phenotype frequency JSON from the reference bundle')
    p.add_argument('--frequency-groups', default='')
    p.add_argument('--max-missing-frac', type=float, default=0.2)
    p.add_argument('--missing-calls-mode', default='callable')
    p.add_argument('--out-prefix', required=True)
    args = p.parse_args()

    report = json.load(open(args.report_json))
    audit = read_audit(args.audit)
    freqs = json.load(open(args.frequencies)) if args.frequencies else {}
    groups = [g.strip() for g in args.frequency_groups.split(',') if g.strip()]

    outside_notes = {}
    if args.outside_notes:
        with open(args.outside_notes) as fh:
            for row in csv.DictReader(fh, delimiter='\t'):
                outside_notes[row['gene']] = row['reason']

    genes_out, actionable = [], set()
    for symbol, block in sorted(report.get('genes', {}).items()):
        counts = audit.get(symbol, {})
        total = counts.get('total', 0)
        missing = sum(n for status, n in counts.items() if status.startswith('missing'))
        filled = sum(n for status, n in counts.items() if status.startswith('filled'))
        called = counts.get('called', 0)
        if called + filled + missing != total:
            sys.exit(f'{symbol}: audit does not add up ({called} + {filled} + {missing} != {total})')
        missing_frac = (missing / total) if total else 0.0

        source = block.get('callSource') or 'NONE'
        labels = diplotype_labels(block, 'sourceDiplotypes')
        phenos, scores = phenotype_of(block)
        ambiguous = len(labels) > 1

        if symbol in OUTSIDE_ONLY and source != 'OUTSIDE':
            # PharmCAT will happily return Reference/Reference here off the back of a
            # few SNVs, which for CYP2D6 or HLA means nothing
            quality = 'not_called'
            reason = outside_notes.get(symbol, 'needs an outside call; not callable from a VCF')
        elif source == 'OUTSIDE':
            # the position tallies describe the VCF, which is not where this came from
            quality = 'called'
            reason = 'supplied as an outside call, not matched from the VCF'
        elif not labels:
            quality = 'not_called'
            reason = 'no diplotype matched'
        elif total and missing_frac > args.max_missing_frac:
            quality = 'partial'
            reason = (f'{missing} of {total} allele-defining positions were never called '
                      f'({missing_frac:.0%})')
        elif ambiguous:
            quality = 'ambiguous'
            reason = f'{len(labels)} diplotypes fit these genotypes equally well'
        else:
            quality = 'called'
            reason = ''
            if filled:
                reason = f'{filled} position(s) taken as reference from the callable regions'

        # X-linked: a heterozygous female cannot be given a G6PD phenotype with confidence
        if symbol == 'G6PD' and args.sex == 'XX' and labels and '/' in labels[0]:
            a, b = labels[0].split('/', 1)
            if a != b and quality == 'called':
                quality = 'ambiguous'
                reason = 'heterozygous female; X-inactivation makes the phenotype unpredictable'

        freq = {}
        if phenos and symbol in freqs:
            for group in groups:
                value = freqs[symbol].get(phenos[0], {}).get(group)
                if value is not None:
                    freq[group] = value

        entry = {
            'gene': symbol,
            'diplotypes': labels,
            'phenotypes': phenos,
            'activity_scores': scores,
            'call_source': source,
            'phased': bool(block.get('phased')),
            'effectively_phased': bool(block.get('effectivelyPhased')),
            'positions_total': total,
            'positions_called': called,
            'positions_filled': filled,
            'positions_filled_indels': counts.get('indel_fills', 0),
            'positions_missing': missing,
            'missing_fraction': round(missing_frac, 4),
            'call_quality': quality,
            'quality_note': reason,
            'frequencies': freq,
            'related_drugs': [d['name'] for d in block.get('relatedDrugs') or []],
        }
        genes_out.append(entry)
        # "No Result" is what PharmCAT returns for a heterozygous female at G6PD:
        # a phenotype string, but not one anybody can prescribe against
        uninformative = ('normal', 'uncertain', 'indeterminate', 'no result', 'unknown')
        if quality == 'called' and phenos and not any(
                p.lower().startswith(uninformative) for p in phenos):
            actionable.add(symbol)

    gene_index = {g['gene']: g for g in genes_out}

    drugs_out = []
    for name, drug in sorted((report.get('drugs') or {}).get(CPIC_SOURCE, {}).items()):
        for guideline in drug.get('guidelines') or []:
            for annotation in guideline.get('annotations') or []:
                involved = sorted(genes_in_lookup(annotation.get('lookupKey')))
                qualities = [gene_index.get(g, {}).get('call_quality', 'not_called') for g in involved]
                drugs_out.append({
                    'drug': name,
                    'genes': involved,
                    'implications': annotation.get('implications') or [],
                    'recommendation': annotation.get('drugRecommendation') or '',
                    'classification': annotation.get('classification') or '',
                    'population': annotation.get('population') or 'general',
                    'alternate_drug': bool(annotation.get('alternateDrugAvailable')),
                    'dosing_change': bool(annotation.get('dosingInformation')),
                    'url': guideline.get('url') or '',
                    # a recommendation is only as good as the weakest call behind it
                    'evidence': ('held_back' if any(q in ('partial', 'not_called') for q in qualities)
                                 else 'ambiguous' if 'ambiguous' in qualities else 'ok'),
                    'actionable': bool(set(involved) & actionable),
                })

    # Two annotations can carry the same text for one drug (CPIC splits some by
    # population); the report only needs the distinct ones.
    seen_rows, deduped = set(), []
    for d in drugs_out:
        key = (d['drug'], tuple(d['genes']), flat(d['recommendation']))
        if key in seen_rows:
            continue
        seen_rows.add(key)
        deduped.append(d)
    drugs_out = deduped

    # A drug whose only gene went uncalled gets no annotation from PharmCAT at all,
    # so it would drop out of the report entirely: abacavir disappears with HLA-B.
    # Those are exactly the pairs a reader must not take for a negative result.
    listed = {d['drug'] for d in drugs_out}
    for gene in genes_out:
        if gene['call_quality'] == 'called':
            continue
        for drug_name in gene['related_drugs']:
            if drug_name in listed:
                continue
            listed.add(drug_name)
            drugs_out.append({
                'drug': drug_name,
                'genes': [gene['gene']],
                'implications': [],
                'recommendation': '',
                'classification': '',
                'population': 'general',
                'alternate_drug': False,
                'dosing_change': False,
                'url': '',
                'evidence': 'held_back',
                'actionable': False,
            })
    drugs_out.sort(key=lambda d: (d['drug'], d['genes']))

    summary = {
        'sample': args.sample,
        'sex': args.sex,
        'pharmcat_version': report.get('pharmcatVersion'),
        'cpic_data_version': report.get('dataVersion'),
        'generated': report.get('timestamp'),
        'missing_calls_mode': args.missing_calls_mode,
        'max_missing_frac': args.max_missing_frac,
        'frequency_groups': groups,
        'genes': genes_out,
        'drugs': drugs_out,
        'actionable_genes': sorted(actionable),
    }

    with open(f'{args.out_prefix}.summary.json', 'w') as fh:
        json.dump(summary, fh, indent=2)

    with open(f'{args.out_prefix}.genes.tsv', 'w') as fh:
        cols = ['gene', 'diplotype', 'phenotype', 'activity_score', 'call_source', 'call_quality',
                'positions_called', 'positions_filled', 'positions_missing', 'positions_total', 'note']
        fh.write('\t'.join(cols) + '\n')
        for g in genes_out:
            fh.write('\t'.join([
                g['gene'], ' OR '.join(g['diplotypes']) or '.', ' OR '.join(g['phenotypes']) or '.',
                ' OR '.join(g['activity_scores']) or '.', g['call_source'], g['call_quality'],
                str(g['positions_called']), str(g['positions_filled']), str(g['positions_missing']),
                str(g['positions_total']), flat(g['quality_note']) or '.',
            ]) + '\n')

    with open(f'{args.out_prefix}.drugs.tsv', 'w') as fh:
        fh.write('drug\tgenes\tphenotype_implication\tclassification\tevidence\trecommendation\n')
        for d in drugs_out:
            fh.write('\t'.join([
                d['drug'], ','.join(d['genes']),
                flat('; '.join(d['implications'])) or '.',
                flat(d['classification']) or '.', d['evidence'],
                flat(d['recommendation']),
            ]) + '\n')

    held = sum(1 for d in drugs_out if d['evidence'] == 'held_back')
    print(f'{args.sample}: {len(genes_out)} genes, {len(actionable)} actionable, '
          f'{len(drugs_out)} drug recommendations ({held} held back)', file=sys.stderr)


if __name__ == '__main__':
    main()
