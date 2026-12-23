process FETCH_GNOMAD {
    tag "${dataset}"
    label 'download'
    publishDir "${params.outdir}/refs", mode: 'copy'
    time '6h'

    input:
    path bed
    each dataset

    output:
    tuple val(dataset), path("gnomad_${dataset}_sf.vcf.gz"), path("gnomad_${dataset}_sf.vcf.gz.tbi"), emit: vcf

    script:
    """
    fetch_gnomad_regions.sh ${bed} ${dataset} gnomad_${dataset}_sf.vcf.gz ${task.cpus}
    """
}
