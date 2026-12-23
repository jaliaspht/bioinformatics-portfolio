// Join PharmCAT's JSON with our call audit, then render the PDF.
process REPORT {
    tag "${meta.id}"
    label 'tools'
    publishDir path: { "${params.outdir}/samples/${meta.id}" }, mode: 'copy',
               pattern: '*.{pdf,html,tsv,json}'

    input:
    tuple val(meta), path(report_json), path(audit), path(outside_notes)
    path frequencies
    path template_dir

    output:
    tuple val(meta), path("${meta.id}.report.pdf"),   emit: pdf
    tuple val(meta), path("${meta.id}.genes.tsv"),    emit: genes
    tuple val(meta), path("${meta.id}.drugs.tsv"),    emit: drugs
    tuple val(meta), path("${meta.id}.summary.json"), emit: summary
    path "${meta.id}.report.html",                    emit: html
    path 'versions.yml',                              emit: versions

    script:
    def notes_arg = outside_notes.name != 'NO_OUTSIDE_NOTES' ? "--outside-notes ${outside_notes}" : ''
    def freq_arg  = frequencies.name   != 'NO_FREQUENCIES'   ? "--frequencies ${frequencies}" : ''
    """
    summarize_calls.py \\
        --sample ${meta.id} \\
        --sex ${meta.sex} \\
        --report-json ${report_json} \\
        --audit ${audit} \\
        ${notes_arg} ${freq_arg} \\
        --frequency-groups '${params.frequency_groups}' \\
        --max-missing-frac ${params.max_missing_frac} \\
        --missing-calls-mode ${params.missing_calls} \\
        --out-prefix ${meta.id}

    render_report.py \\
        --summary ${meta.id}.summary.json \\
        --template-dir ${template_dir} \\
        --out-pdf ${meta.id}.report.pdf \\
        --out-html ${meta.id}.report.html \\
        --pipeline-version '${workflow.manifest.version}'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | cut -d' ' -f2)
        weasyprint: \$(python3 -c 'import weasyprint; print(weasyprint.__version__)')
    END_VERSIONS
    """
}
