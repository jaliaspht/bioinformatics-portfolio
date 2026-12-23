// VEP in GTF mode: Ensembl transcripts for the SF genes plus the SF-region FASTA.
// Same consequences and HGVS as the full cache for these transcripts, without
// the 26 GB download. Population frequencies are joined later from gnomAD.
process VEP {
    tag "${meta.id}"
    label 'vep'

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple path(gtf), path(gtf_tbi)
    tuple path(fasta), path(fai), path(gzi)

    output:
    tuple val(meta), path("${meta.id}.vep.vcf.gz"), path("${meta.id}.vep.vcf.gz.tbi"), emit: vcf
    path 'versions.yml',                                                              emit: versions

    script:
    """
    n=\$(zcat ${vcf} | grep -vc '^#' || true)
    if [ "\$n" -eq 0 ]; then
        # VEP refuses an empty input; pass the header through with a CSQ definition
        zcat ${vcf} | sed '/^#CHROM/i ##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp|MANE|CANONICAL">' \\
            | bgzip -c > ${meta.id}.vep.vcf.gz
    else
        vep \\
            --input_file ${vcf} \\
            --output_file ${meta.id}.vep.vcf.gz \\
            --vcf --compress_output bgzip --force_overwrite --no_stats \\
            --gtf ${gtf} --fasta ${fasta} --assembly GRCh38 \\
            --mane_select --canonical --hgvs --shift_hgvs 1 --symbol --numbers --variant_class \\
            --fork ${task.cpus}
    fi
    tabix -p vcf ${meta.id}.vep.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ensembl-vep: \$(vep --help 2>&1 | grep -m1 'ensembl-vep' | awk '{print \$3}')
    END_VERSIONS
    """
}
