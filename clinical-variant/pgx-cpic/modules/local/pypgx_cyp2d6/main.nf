// CYP2D6 from reads, not from the VCF. PharmCAT does not call it from a VCF because
// the phenotype turns on whole-gene deletions, duplications and CYP2D7 hybrids that
// SNVs cannot show: a *5 deletion next to a variant allele reads as homozygous.
// PyPGx calls the structural variants from read depth (its CNV classifier) and the
// SNVs from the reads, then names the diplotype.
//
// Depth is normalised against a control gene. VDR is PyPGx's own recommendation:
// single copy, no known structural variation, similar GC content. --cyp2d6_control
// also takes a region, which is what the test profile uses so its CRAM slices do not
// have to carry chr12 as well.
process PYPGX_CYP2D6 {
    tag "${meta.id}"
    label 'pypgx'
    publishDir path: { "${params.outdir}/samples/${meta.id}/cyp2d6" }, mode: 'copy',
               pattern: '*.{tsv,png}'

    input:
    tuple val(meta), path(cram), path(crai)
    tuple path(fasta), path(fai), path(gzi)
    path bundle

    output:
    tuple val(meta), path("${meta.id}.cyp2d6.tsv"), emit: calls
    path "${meta.id}.cyp2d6_copy_number.png",       emit: plot, optional: true
    path 'versions.yml',                            emit: versions

    script:
    """
    export PYPGX_BUNDLE=\$(readlink -f ${bundle})

    # read depth over CYP2D6/CYP2D7 for the copy number call, and over VDR to normalise it
    pypgx prepare-depth-of-coverage depth.zip ${cram} --assembly GRCh38 --genes CYP2D6
    pypgx compute-control-statistics ${params.cyp2d6_control} control.zip ${cram} --assembly GRCh38

    # SNVs and indels from the reads themselves, so a hemizygous call is not read as homozygous
    pypgx create-input-vcf variants.vcf.gz ${fasta} ${cram} --assembly GRCh38 --genes CYP2D6

    pypgx run-ngs-pipeline CYP2D6 pipeline \\
        --assembly GRCh38 \\
        --variants variants.vcf.gz \\
        --depth-of-coverage depth.zip \\
        --control-statistics control.zip \\
        --do-not-plot-allele-fraction \\
        --force

    unzip -o -j pipeline/results.zip -d results
    cp results/data.tsv ${meta.id}.cyp2d6.tsv
    cp pipeline/copy-number-profile/*.png ${meta.id}.cyp2d6_copy_number.png 2>/dev/null || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pypgx: \$(pypgx --version 2>&1 | tr -d '\\n')
    END_VERSIONS
    """
}
