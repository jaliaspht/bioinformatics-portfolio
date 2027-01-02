// Fold the CYP2D6 and HLA calls into the TSV PharmCAT reads as "outside calls".
// A call PharmCAT cannot score, or one T1K flagged as low quality, is dropped here
// rather than passed on: an outside call overrides the matcher, so a wrong one is
// worse than none. What was dropped, and why, goes into the report.
process OUTSIDE_CALLS {
    tag "${meta.id}"
    label 'tools'
    publishDir path: { "${params.outdir}/samples/${meta.id}" }, mode: 'copy', pattern: '*.outside*'

    input:
    // staged in a subfolder: inputs are symlinks, so an output with the same name would overwrite the user's file
    tuple val(meta), path(cyp2d6), path(hla), path(extra, stageAs: 'input/*')

    output:
    tuple val(meta), path("${meta.id}.outside_calls.tsv"), emit: calls
    tuple val(meta), path("${meta.id}.outside_notes.tsv"), emit: notes
    path 'versions.yml',                                   emit: versions

    script:
    def cyp_arg   = cyp2d6.name != 'NO_CYP2D6' ? "--cyp2d6 ${cyp2d6}" : ''
    def hla_arg   = hla.name    != 'NO_HLA'    ? "--t1k ${hla}"       : ''
    def extra_arg = !extra.name.endsWith('NO_EXTRA') ? "--extra ${extra}"   : ''
    """
    make_outside_calls.py \\
        --sample ${meta.id} \\
        ${cyp_arg} ${hla_arg} ${extra_arg} \\
        --hla-genes '${params.hla_genes}' \\
        --min-hla-quality ${params.min_hla_quality} \\
        --out ${meta.id}.outside_calls.tsv \\
        --notes ${meta.id}.outside_notes.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | cut -d' ' -f2)
    END_VERSIONS
    """
}
