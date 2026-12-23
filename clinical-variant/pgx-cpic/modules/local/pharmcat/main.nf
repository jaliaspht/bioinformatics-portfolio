// PharmCAT's own preprocessor: normalise, join multi-allelics the way the allele
// definitions expect, and write out every allele-defining position, including the
// ones the input never mentioned (as ./.). What to do with those is our decision,
// taken in FILL_REFERENCE, so --absent-to-ref is deliberately not used here.
process PHARMCAT_PREPROCESS {
    tag "${meta.id}"
    label 'pharmcat'

    input:
    tuple val(meta), path(vcf), path(index)
    tuple path(positions), path(positions_index)
    tuple path(fasta), path(fai), path(gzi)
    path preprocessor

    output:
    tuple val(meta), path("${meta.id}.preprocessed.vcf"), emit: vcf
    path 'versions.yml',                                  emit: versions

    script:
    def ref_arg = fasta.name != 'NO_FASTA' ? "-refFna ${fasta}" : ''
    """
    ${preprocessor}/pharmcat_vcf_preprocessor \\
        -vcf ${vcf} \\
        -refVcf ${positions} \\
        ${ref_arg} \\
        -bf ${meta.id} \\
        -o . \\
        --no-gvcf-check

    # one sample in, one file out, whatever suffix the version in use picked
    found=\$(ls ${meta.id}*preprocessed*.vcf* 2>/dev/null | head -1)
    if [ -z "\$found" ]; then
        echo "the preprocessor wrote no VCF for ${meta.id}" >&2
        ls -la >&2
        exit 1
    fi
    case "\$found" in
        *.gz|*.bgz) gunzip -c "\$found" > ${meta.id}.preprocessed.vcf ;;
        *) [ "\$found" = "${meta.id}.preprocessed.vcf" ] || mv "\$found" ${meta.id}.preprocessed.vcf ;;
    esac

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pharmcat_preprocessor: \$(${preprocessor}/pharmcat_vcf_preprocessor --version 2>&1 | tr -d '\\n')
        bcftools: \$(bcftools --version | head -1 | cut -d' ' -f2)
    END_VERSIONS
    """
}

// Named Allele Matcher -> Phenotyper -> Reporter, CPIC only.
// The JSON is what we build our own report from; the HTML is kept as a side output
// so a reader can compare ours against PharmCAT's.
process PHARMCAT_RUN {
    tag "${meta.id}"
    label 'pharmcat'
    publishDir path: { "${params.outdir}/samples/${meta.id}/pharmcat" }, mode: 'copy',
               pattern: '*.{html,json}'

    input:
    tuple val(meta), path(vcf), path(outside_calls)
    path jar

    output:
    tuple val(meta), path("${meta.id}.report.json"), emit: report
    tuple val(meta), path("${meta.id}.report.html"), emit: html
    tuple val(meta), path("${meta.id}.match.json"),  emit: match
    path 'versions.yml',                             emit: versions

    script:
    def outside = outside_calls.name != 'NO_OUTSIDE_CALLS' && outside_calls.size() > 0
        ? "-po ${outside_calls}" : ''
    """
    java -Xmx${task.memory.toGiga()}g -jar ${jar} \\
        -vcf ${vcf} \\
        ${outside} \\
        -rs CPIC \\
        -reporterJson -reporterHtml \\
        -bf ${meta.id} \\
        -o .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pharmcat: \$(java -jar ${jar} --version 2>&1 | tail -1 | tr -d '\\n')
    END_VERSIONS
    """
}
