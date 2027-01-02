// Cut the sample out of its VCF, restrict to the PharmCAT positions, make the contig
// names chr-style and blank out genotypes that fail the depth/quality thresholds.
// Masking happens here, before PharmCAT, because PharmCAT ignores QUAL and FILTER by
// design and takes every genotype it is given at face value.
process PREP_VCF {
    tag "${meta.id}"
    label 'bcftools'

    input:
    // staged in a subfolder: inputs are symlinks, so an output with the same name would overwrite the user's file
    tuple val(meta), path(vcf, stageAs: 'input/*'), path(index, stageAs: 'input/*')
    path regions
    tuple path(fasta), path(fai), path(gzi)

    output:
    tuple val(meta), path("${meta.id}.pgx.vcf.gz"), path("${meta.id}.pgx.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.id}.prep_stats.tsv"),                                emit: stats
    path 'versions.yml',                                                               emit: versions

    script:
    def vcf_sample  = meta.vcf_sample ?: meta.id
    def region_flag = !index.name.endsWith('NO_INDEX') ? '-R' : '-T'
    def mask = "FMT/DP < ${params.min_dp} | FMT/GQ < ${params.min_gq}"
    """
    # the regions BED is chr-style; if this VCF uses bare contig names, match it
    if bcftools view -h ${vcf} | grep -q '^##contig=<ID=chr'; then
        cp ${regions} regions.use.bed
        printf '' > rename.txt
    else
        sed 's/^chr//' ${regions} > regions.use.bed
        for c in \$(cut -f1 ${regions} | sort -u); do
            printf '%s\\t%s\\n' "\${c#chr}" "\$c" >> rename.txt
        done
    fi

    if ! bcftools query -l ${vcf} | grep -qx '${vcf_sample}'; then
        echo "sample '${vcf_sample}' is not in ${vcf}; it holds: \$(bcftools query -l ${vcf} | tr '\\n' ' ')" >&2
        exit 1
    fi

    bcftools view ${region_flag} regions.use.bed -s '${vcf_sample}' ${vcf} -Ou \\
        | bcftools annotate --rename-chrs rename.txt -Ou \\
        | bcftools +setGT -Ou -- -t q -n . -i '${mask}' \\
        | bcftools norm -m -any -f ${fasta} -c w -Oz -o ${meta.id}.pgx.vcf.gz 2> norm.log
    bcftools index -t ${meta.id}.pgx.vcf.gz

    sites=\$(bcftools view -H ${meta.id}.pgx.vcf.gz | wc -l)
    masked=\$(bcftools view -H ${meta.id}.pgx.vcf.gz | grep -c '\\s\\./\\.' || true)
    mismatch=\$(grep -c 'REF_MISMATCH\\|Reference allele mismatch' norm.log || true)
    printf 'sites\\t%s\\nmasked_genotypes\\t%s\\nref_mismatches\\t%s\\n' "\$sites" "\$masked" "\$mismatch" \\
        > ${meta.id}.prep_stats.tsv

    # a VCF on the wrong build shows up as REF disagreeing with GRCh38 across the board
    if [ "\$sites" -gt 50 ] && [ \$((mismatch * 10)) -gt "\$sites" ]; then
        echo "\$mismatch of \$sites sites disagree with the GRCh38 reference. Is this VCF on GRCh37?" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | cut -d' ' -f2)
    END_VERSIONS
    """
}
