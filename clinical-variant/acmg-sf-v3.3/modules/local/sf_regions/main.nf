process SF_REGIONS {
    label 'tools'
    publishDir "${params.outdir}/refs", mode: 'copy'

    input:
    path gtf
    path mane_summary
    path genes

    output:
    path 'sf_genes.bed',                                   emit: bed
    tuple path('sf_genes.gtf.gz'), path('sf_genes.gtf.gz.tbi'), emit: gtf
    path 'sf_mane.tsv',                                    emit: mane

    script:
    """
    sf_gene_regions.py \\
        --gtf ${gtf} \\
        --genes ${genes} \\
        --padding ${params.padding} \\
        --mane-summary ${mane_summary} \\
        --out-bed sf_genes.bed \\
        --out-gtf sf_genes.gtf \\
        --out-mane sf_mane.tsv
    bgzip sf_genes.gtf
    tabix -p gff sf_genes.gtf.gz
    """
}
