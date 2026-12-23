// HLA-A and HLA-B typing with T1K, against the IPD-IMGT/HLA allele sequences.
// The HLA region is too polymorphic for a linear reference: much of what defines an
// allele never reaches a VCF, and PharmCAT recommends typing from reads over
// imputing from tagging SNPs.
//
// The hla-wgs preset raises the alignment stringency, which matters when the input is
// whole-genome: at RNA-seq settings, reads from elsewhere in the genome get pulled in.
process T1K_HLA {
    tag "${meta.id}"
    label 't1k'
    publishDir path: { "${params.outdir}/samples/${meta.id}/hla" }, mode: 'copy', pattern: '*.tsv'

    input:
    tuple val(meta), path(read1), path(read2)
    path hla_fa

    output:
    tuple val(meta), path("${meta.id}.hla.tsv"), emit: calls
    path 'versions.yml',                         emit: versions

    script:
    """
    if [ ! -s ${read1} ]; then
        echo "no HLA reads for ${meta.id}; nothing to type" >&2
        printf 'HLA-A\\t0\\t.\\t0\\t-1\\t.\\t0\\t-1\\t\\n' >  ${meta.id}.hla.tsv
        printf 'HLA-B\\t0\\t.\\t0\\t-1\\t.\\t0\\t-1\\t\\n' >> ${meta.id}.hla.tsv
    else
        run-t1k \\
            -1 ${read1} -2 ${read2} \\
            -f ${hla_fa} \\
            --preset hla-wgs \\
            -t ${task.cpus} \\
            -o ${meta.id} \\
            --od .
        cp ${meta.id}_genotype.tsv ${meta.id}.hla.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        t1k: \$(run-t1k 2>&1 | grep -m1 -i version | tr -d '\\n' || echo 1.0.10)
    END_VERSIONS
    """
}
