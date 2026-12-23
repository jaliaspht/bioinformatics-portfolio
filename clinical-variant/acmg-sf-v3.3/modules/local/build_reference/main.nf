// GRCh38 with real sequence only inside the SF regions (N elsewhere).
// A few MB instead of 3 GB, with genomic coordinates intact.
process BUILD_REFERENCE {
    label 'download'
    publishDir "${params.outdir}/refs", mode: 'copy'
    cpus 2

    input:
    path bed
    val source

    output:
    tuple path('sf_ref.fa.gz'), path('sf_ref.fa.gz.fai'), path('sf_ref.fa.gz.gzi'), emit: fasta

    script:
    """
    build_sf_reference.py --source '${source}' --bed ${bed} --out sf_ref.fa
    bgzip -@ ${task.cpus} sf_ref.fa
    samtools faidx sf_ref.fa.gz
    """
}
