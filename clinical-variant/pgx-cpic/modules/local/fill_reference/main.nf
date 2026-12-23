// Decide, position by position, whether an absent genotype becomes a reference call.
// See bin/fill_reference_calls.py for the reasoning; the audit table it writes is
// what the report uses to say how much of each gene was really tested.
process FILL_REFERENCE {
    tag "${meta.id}"
    label 'tools'
    publishDir path: { "${params.outdir}/samples/${meta.id}" }, mode: 'copy', pattern: '*.audit.tsv'

    input:
    tuple val(meta), path(vcf), path(callable_bed)
    tuple path(positions), path(positions_index)

    output:
    tuple val(meta), path("${meta.id}.filled.vcf"),   emit: vcf
    tuple val(meta), path("${meta.id}.audit.tsv"),    emit: audit
    path 'versions.yml',                              emit: versions

    script:
    def has_bed = callable_bed.name != 'NO_CALLABLE_BED'
    def mode = params.missing_calls == 'callable' && !has_bed ? 'none' : params.missing_calls
    def bed_arg = mode == 'callable' ? "--callable-bed ${callable_bed}" : ''
    def warn = params.missing_calls == 'callable' && !has_bed
        ? "echo 'no callable BED for ${meta.id}; every absent position stays a no-call' >&2" : 'true'
    """
    ${warn}
    fill_reference_calls.py \\
        --vcf ${vcf} \\
        --positions ${positions} \\
        --mode ${mode} \\
        ${bed_arg} \\
        --out-vcf ${meta.id}.filled.vcf \\
        --audit ${meta.id}.audit.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | cut -d' ' -f2)
    END_VERSIONS
    """
}
