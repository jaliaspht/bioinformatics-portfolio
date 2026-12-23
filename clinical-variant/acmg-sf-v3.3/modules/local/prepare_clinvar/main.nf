// Download one ClinVar release (VCF + submission_summary), check the md5,
// cut it to the SF regions, switch to chr-style names and normalise against
// the same reference the samples use, so the allele keys match exactly.
process PREPARE_CLINVAR {
    label 'download'
    publishDir "${params.outdir}/refs", mode: 'copy', saveAs: { it == 'clinvar_release.txt' ? null : it }

    input:
    val release
    path bed
    tuple path(fasta), path(fai), path(gzi)
    path chr_map

    output:
    tuple path('clinvar_sf.vcf.gz'), path('clinvar_sf.vcf.gz.tbi'), emit: vcf
    path 'clinvar_sf_scv.tsv.gz',                                 emit: scv
    path 'clinvar_release.txt',                                   emit: release

    script:
    """
    base=https://ftp.ncbi.nlm.nih.gov/pub/clinvar
    if [ '${release}' = 'latest' ]; then
        # resolve "latest" to the dated file so the release is on record
        rel=\$(curl -fsSL \$base/vcf_GRCh38/ | grep -oE 'clinvar_[0-9]{8}\\.vcf\\.gz' | sort -u | tail -1 | grep -oE '[0-9]{8}')
    else
        rel='${release}'
    fi
    echo "\$rel" > clinvar_release.txt

    curl -fsSL -O \$base/vcf_GRCh38/clinvar_\${rel}.vcf.gz
    curl -fsSL -O \$base/vcf_GRCh38/clinvar_\${rel}.vcf.gz.tbi
    curl -fsSL -O \$base/vcf_GRCh38/clinvar_\${rel}.vcf.gz.md5
    [ "\$(md5sum clinvar_\${rel}.vcf.gz | cut -d' ' -f1)" = "\$(cut -d' ' -f1 clinvar_\${rel}.vcf.gz.md5)" ] \\
        || { echo "md5 mismatch for clinvar_\${rel}.vcf.gz" >&2; exit 1; }

    # submission_summary is only published as "current", so a dated VCF and the
    # summary can drift apart; the archive keeps monthly copies for older releases
    if [ '${release}' = 'latest' ]; then
        curl -fsSL -o submission_summary.txt.gz \$base/tab_delimited/submission_summary.txt.gz
    else
        ym=\$(echo \$rel | sed -E 's/^([0-9]{4})([0-9]{2}).*/\\1-\\2/')
        curl -fsSL -o submission_summary.txt.gz \$base/tab_delimited/archive/submission_summary_\${ym}.txt.gz \\
            || curl -fsSL -o submission_summary.txt.gz \$base/tab_delimited/submission_summary.txt.gz
    fi

    sed 's/^chr//' ${bed} > regions.nochr.bed
    bcftools view -R regions.nochr.bed clinvar_\${rel}.vcf.gz -Ou \\
        | bcftools annotate --rename-chrs ${chr_map} -Ou \\
        | bcftools sort -Ou \\
        | bcftools norm -m -any -f ${fasta} -c w -Oz -o clinvar_sf.vcf.gz
    bcftools index -t clinvar_sf.vcf.gz

    # keep only submissions for variants in the SF regions (~1 GB -> tens of MB)
    bcftools query -f '%ID\\n' clinvar_sf.vcf.gz | sort -u > ids.txt
    zcat submission_summary.txt.gz \\
        | awk -F'\\t' 'NR==FNR {keep[\$1]=1; next}
                       /^#VariationID\\t/ {sub(/^#/, ""); print; next}
                       /^#/ {next}
                       (\$1 in keep)' ids.txt - \\
        | gzip > clinvar_sf_scv.tsv.gz
    rm clinvar_\${rel}.vcf.gz submission_summary.txt.gz
    """
}
