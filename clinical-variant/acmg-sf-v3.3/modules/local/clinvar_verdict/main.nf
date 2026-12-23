// Condition-level check of every ClinVar P/LP variant in the SF genes.
// Runs once per ClinVar release, not per sample.
process CLINVAR_VERDICT {
    label 'tools'
    publishDir "${params.outdir}/clinvar", mode: 'copy', saveAs: { it == 'versions.yml' ? null : it }

    input:
    tuple path(clinvar_vcf), path(clinvar_tbi)
    path scv
    path genes
    path terms

    output:
    path 'clinvar_sf_verdict.tsv',            emit: verdict
    path 'clinvar_sf_scv_evidence.tsv.gz',    emit: evidence
    path 'condition_term_audit.tsv',          emit: audit
    path 'versions.yml',                      emit: versions

    script:
    """
    clinvar_condition_verdict.py \\
        --clinvar-vcf ${clinvar_vcf} \\
        --scv ${scv} \\
        --genes ${genes} \\
        --terms ${terms} \\
        --out-verdict clinvar_sf_verdict.tsv \\
        --out-evidence clinvar_sf_scv_evidence.tsv \\
        --out-audit condition_term_audit.tsv
    gzip clinvar_sf_scv_evidence.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | cut -d' ' -f2)
        pysam: \$(python -c 'import pysam; print(pysam.__version__)')
    END_VERSIONS
    """
}
