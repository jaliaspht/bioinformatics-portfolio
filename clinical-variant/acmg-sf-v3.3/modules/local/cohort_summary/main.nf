// One line per sample, so a batch can be scanned without opening every PDF.
process COHORT_SUMMARY {
    label 'tools'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path summaries

    output:
    path 'sf_summary.tsv', emit: tsv

    script:
    """
    #!/usr/bin/env python3
    import json, glob
    rows = []
    for f in sorted(glob.glob('*.summary.json')):
        s = json.load(open(f))
        by = lambda c: ','.join(g['gene'] for g in s['genes'] if g['call'] == c)
        rows.append([s['sample'], s['sex'], str(s['counts']['reportable_genes']), by('REPORTABLE') or '-',
                     by('REVIEW') or '-', by('CARRIER') or '-', str(s['counts']['variants_considered'])])
    with open('sf_summary.tsv', 'w') as out:
        out.write('sample\\tsex\\tn_reportable\\treportable_genes\\treview_genes\\tcarrier_genes\\tvariants_considered\\n')
        for r in rows:
            out.write('\\t'.join(r) + '\\n')
    """
}
