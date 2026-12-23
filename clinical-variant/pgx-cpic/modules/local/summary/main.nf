// One row per sample, so a run over a cohort can be read without opening the PDFs.
process COHORT_SUMMARY {
    label 'tools'
    publishDir path: { params.outdir }, mode: 'copy'

    input:
    path summaries

    output:
    path 'pgx_summary.tsv', emit: tsv

    script:
    """
    #!/usr/bin/env python3
    import glob, json

    rows = []
    for path in sorted(glob.glob('*.summary.json')):
        s = json.load(open(path))
        genes = {g['gene']: g for g in s['genes']}
        def quality(name):
            return genes.get(name, {}).get('call_quality', 'absent')
        rows.append([
            s['sample'], s['sex'],
            ','.join(s['actionable_genes']) or '.',
            str(sum(1 for d in s['drugs'] if d['actionable'] and d['evidence'] != 'held_back')),
            str(sum(1 for d in s['drugs'] if d['evidence'] == 'held_back')),
            ','.join(g for g, v in sorted(genes.items()) if v['call_quality'] == 'partial') or '.',
            ','.join(g for g, v in sorted(genes.items()) if v['call_quality'] == 'ambiguous') or '.',
            ','.join(g for g, v in sorted(genes.items()) if v['call_quality'] == 'not_called') or '.',
            quality('CYP2D6'), quality('HLA-B'),
        ])

    header = ['sample', 'sex', 'actionable_genes', 'drugs_to_act_on', 'drugs_held_back',
              'partly_tested', 'ambiguous', 'not_called', 'cyp2d6', 'hla_b']
    with open('pgx_summary.tsv', 'w') as fh:
        fh.write('\\t'.join(header) + '\\n')
        for row in rows:
            fh.write('\\t'.join(row) + '\\n')
    """
}
