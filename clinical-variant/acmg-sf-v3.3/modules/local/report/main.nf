process REPORT {
    tag "${meta.id}"
    label 'tools'
    publishDir path: { "${params.outdir}/samples/${meta.id}" }, mode: 'copy', saveAs: { it == 'versions.yml' ? null : it }

    input:
    tuple val(meta), path(summary)
    path template_dir

    output:
    tuple val(meta), path("${meta.id}.report.pdf"),  emit: pdf
    tuple val(meta), path("${meta.id}.report.html"), emit: html
    path 'versions.yml',                             emit: versions

    script:
    """
    # fontconfig wants a writable cache dir; containers often run without a HOME
    export XDG_CACHE_HOME=\$PWD/.cache
    render_report.py \\
        --summary ${summary} \\
        --template-dir ${template_dir} \\
        --out-pdf ${meta.id}.report.pdf \\
        --out-html ${meta.id}.report.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        weasyprint: \$(python -c 'import weasyprint; print(weasyprint.__version__)')
    END_VERSIONS
    """
}
