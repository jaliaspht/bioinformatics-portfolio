process CLASSIFY {
    tag "${meta.id}"
    label 'tools'
    publishDir path: { "${params.outdir}/samples/${meta.id}" }, mode: 'copy', saveAs: { it == 'versions.yml' ? null : it }

    input:
    tuple val(meta), path(vcf), path(tbi), val(run_meta)
    path verdict
    path genes
    path mane
    tuple path(fasta), path(fai), path(gzi)
    tuple path(gnomad_exomes), path(gnomad_exomes_tbi)
    tuple path(gnomad_genomes), path(gnomad_genomes_tbi)
    path overrides

    output:
    tuple val(meta), path("${meta.id}.summary.json"), emit: summary
    tuple val(meta), path("${meta.id}.variants.tsv"), emit: variants
    tuple val(meta), path("${meta.id}.genes.tsv"),    emit: genes
    path 'versions.yml',                              emit: versions

    script:
    def ov = overrides.name != 'NO_OVERRIDES' ? "--overrides ${overrides}" : ''
    def json = groovy.json.JsonOutput.toJson(run_meta)
    """
    cat > run_meta.json <<'END_META'
    ${json}
    END_META

    classify_findings.py \\
        --vcf ${vcf} \\
        --sample ${meta.id} \\
        --sex ${meta.sex} \\
        --verdict ${verdict} \\
        --genes ${genes} \\
        --mane ${mane} \\
        --fasta ${fasta} \\
        --gnomad-exomes ${gnomad_exomes} \\
        --gnomad-genomes ${gnomad_genomes} \\
        --min-stars ${params.min_stars} \\
        --min-dp ${params.min_dp} \\
        --min-gq ${params.min_gq} \\
        --min-ab ${params.min_ab} \\
        --max-faf-dominant ${params.max_faf_dominant} \\
        --max-faf-novel-lof ${params.max_faf_novel_lof} \\
        --meta run_meta.json \\
        ${ov} \\
        --prefix ${meta.id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | cut -d' ' -f2)
    END_VERSIONS
    """
}
