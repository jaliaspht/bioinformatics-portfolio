// Cut the sample's VCF down to the SF regions, rename contigs to chr-style,
// split multi-allelics, left-align indels and keep only sites where the
// sample actually carries an ALT allele.
process PREP_SAMPLE_VCF {
    tag "${meta.id}"
    label 'bcftools'

    input:
    // staged in a subfolder: inputs are symlinks, so an output with the same name would overwrite the user's file
    tuple val(meta), path(vcf, stageAs: 'input/*'), path(index, stageAs: 'input/*')
    path regions
    tuple path(fasta), path(fai), path(gzi)
    path chr_map

    output:
    tuple val(meta), path("${meta.id}.sf.norm.vcf.gz"), path("${meta.id}.sf.norm.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.id}.prep_stats.txt"),                                       emit: stats
    path 'versions.yml',                                                                      emit: versions

    script:
    def vcf_sample = meta.vcf_sample ?: meta.id
    // with an index we can jump straight to the regions; without one, stream the file
    def region_flag = !index.name.endsWith('NO_INDEX') ? '-R' : '-T'
    """
    # regions BED is chr-style; if the VCF uses bare names, make an un-prefixed copy
    if bcftools view -h ${vcf} | grep -q '^##contig=<ID=chr'; then
        cp ${regions} regions.use.bed
    else
        sed 's/^chr//' ${regions} > regions.use.bed
    fi

    if ! bcftools query -l ${vcf} | grep -qx '${vcf_sample}'; then
        echo "sample '${vcf_sample}' not found in ${vcf}; samples are: \$(bcftools query -l ${vcf} | tr '\\n' ' ')" >&2
        exit 1
    fi

    bcftools view ${region_flag} regions.use.bed -s '${vcf_sample}' --trim-alt-alleles ${vcf} -Ou \\
        | bcftools annotate --rename-chrs ${chr_map} -Ou \\
        | bcftools norm -m -any -f ${fasta} -c w -Ou 2> norm.log \\
        | bcftools view -i 'GT="alt"' -Oz -o ${meta.id}.sf.norm.vcf.gz
    bcftools index -t ${meta.id}.sf.norm.vcf.gz

    # a wrong genome build shows up as REF mismatches against GRCh38; stop early
    total=\$(bcftools view -H ${meta.id}.sf.norm.vcf.gz | wc -l)
    mismatch=\$(grep -c 'REF_MISMATCH\\|Reference allele mismatch' norm.log || true)
    echo -e "records_with_alt\\t\$total\\nref_mismatches\\t\$mismatch" > ${meta.id}.prep_stats.txt
    if [ "\$total" -gt 50 ] && [ \$((mismatch * 10)) -gt "\$total" ]; then
        echo "More than 10% of sites disagree with the GRCh38 reference (\$mismatch of \$total). Is this VCF on GRCh37?" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | cut -d' ' -f2)
    END_VERSIONS
    """
}
