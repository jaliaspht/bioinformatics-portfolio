#!/usr/bin/env python3
"""Render the per-sample PGx PDF from <sample>.summary.json.

Jinja2 for the HTML, WeasyPrint for the PDF. The HTML is kept as well, because
layout is easier to check in a browser than in a PDF viewer.
"""
import argparse
import json

import jinja2
from weasyprint import HTML

QUALITY_LABEL = {
    'called': 'called',
    'partial': 'partly tested',
    'ambiguous': 'ambiguous',
    'not_called': 'not called',
}

EVIDENCE_LABEL = {
    'ok': '',
    'ambiguous': 'the diplotype behind this is ambiguous',
    'held_back': 'held back: the gene was not called well enough to act on',
}


def pct(x):
    if x in (None, ''):
        return 'n/a'
    x = float(x)
    if x == 0:
        return '0%'
    if x < 0.001:
        return '<0.1%'
    return f'{x * 100:.1f}%'


def coverage_line(gene):
    if gene['call_source'] == 'OUTSIDE':
        # the position tallies describe the VCF, and this call did not come from there
        return 'called from reads by a separate caller, not from the VCF positions'
    total = gene['positions_total']
    if not total:
        return 'no allele-defining positions in the input'
    parts = [f"{gene['positions_called']} of {total} positions genotyped"]
    if gene['positions_filled']:
        filled = f"{gene['positions_filled']} taken as reference"
        if gene['positions_filled_indels']:
            filled += f" ({gene['positions_filled_indels']} of them indels)"
        parts.append(filled)
    if gene['positions_missing']:
        parts.append(f"{gene['positions_missing']} never called")
    return ', '.join(parts)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--summary', required=True)
    ap.add_argument('--template-dir', required=True)
    ap.add_argument('--out-pdf', required=True)
    ap.add_argument('--out-html')
    ap.add_argument('--pipeline-version', default='')
    args = ap.parse_args()

    s = json.load(open(args.summary))

    for gene in s['genes']:
        gene['quality_label'] = QUALITY_LABEL.get(gene['call_quality'], gene['call_quality'])
        gene['coverage'] = coverage_line(gene)
        gene['diplotype_str'] = ' OR '.join(gene['diplotypes']) or '—'
        gene['phenotype_str'] = ' OR '.join(gene['phenotypes']) or '—'
        gene['score_str'] = ' OR '.join(gene['activity_scores'])
        gene['freq_str'] = ', '.join(f'{g} {pct(v)}' for g, v in gene['frequencies'].items())
        gene['phasing'] = ('phased' if gene['phased'] else
                           'unphased, but homozygous or single-het so the strands follow'
                           if gene['effectively_phased'] else 'unphased')

    for drug in s['drugs']:
        drug['evidence_label'] = EVIDENCE_LABEL.get(drug['evidence'], '')
        drug['implication_str'] = '; '.join(drug['implications'])

    actionable = [g for g in s['genes'] if g['gene'] in s['actionable_genes']]
    reportable = [g for g in s['genes'] if g['call_quality'] in ('called', 'ambiguous')]
    unanswered = [g for g in s['genes'] if g['call_quality'] in ('partial', 'not_called')]
    drugs_to_act = [d for d in s['drugs'] if d['actionable'] and d['evidence'] != 'held_back']
    drugs_held = [d for d in s['drugs'] if d['evidence'] == 'held_back']

    env = jinja2.Environment(
        loader=jinja2.FileSystemLoader(args.template_dir),
        autoescape=jinja2.select_autoescape(['html']),
        trim_blocks=True,
        lstrip_blocks=True,
    )
    html = env.get_template('report.html.j2').render(
        s=s,
        css=open(f'{args.template_dir}/report.css').read(),
        actionable=actionable,
        reportable=reportable,
        unanswered=unanswered,
        drugs_to_act=drugs_to_act,
        drugs_held=drugs_held,
        pipeline_version=args.pipeline_version,
    )

    if args.out_html:
        with open(args.out_html, 'w') as fh:
            fh.write(html)
    HTML(string=html, base_url=args.template_dir).write_pdf(args.out_pdf)


if __name__ == '__main__':
    main()
