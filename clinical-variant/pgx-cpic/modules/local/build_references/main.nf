// Everything the pipeline needs that is version-pinned and downloadable.
// Nothing here is kept in git: the bundle is rebuilt from these sources.
process FETCH_PHARMCAT_POSITIONS {
    label 'download'
    publishDir path: { "${params.outdir}/refs" }, mode: 'copy'

    output:
    tuple path('pharmcat_positions.vcf.bgz'), path('pharmcat_positions.vcf.bgz.csi'), emit: positions
    path 'pgx_positions.bed',                                                         emit: bed
    path 'pharmcat.jar',                                                              emit: jar
    path 'preprocessor',                                                              emit: preprocessor
    path 'versions.yml',                                                              emit: versions

    script:
    def base = "https://github.com/PharmGKB/PharmCAT/releases/download/v${params.pharmcat_version}"
    """
    curl -fsSL --retry 5 -o pharmcat_positions.vcf.bgz \\
        ${base}/pharmcat_positions_${params.pharmcat_version}.vcf.bgz
    curl -fsSL --retry 5 -o pharmcat_positions.vcf.bgz.csi \\
        ${base}/pharmcat_positions_${params.pharmcat_version}.vcf.bgz.csi

    # the jar and the preprocessor travel with the bundle so the docker and conda
    # profiles run the same PharmCAT release
    curl -fsSL --retry 5 -o pharmcat.jar ${base}/pharmcat-${params.pharmcat_version}-all.jar
    curl -fsSL --retry 5 -o preprocessor.tar.gz \\
        ${base}/pharmcat-preprocessor-${params.pharmcat_version}.tar.gz
    tar xzf preprocessor.tar.gz
    chmod +x preprocessor/pharmcat_vcf_preprocessor preprocessor/pharmcat_pipeline

    # the regions we pull out of a sample's VCF: every allele-defining position with a
    # little padding, so bcftools norm has the flanking bases it needs for indels
    bcftools query -f '%CHROM\\t%POS0\\t%END\\n' pharmcat_positions.vcf.bgz \\
        | awk -v pad=${params.padding} 'BEGIN{OFS="\\t"}{s=\$2-pad; if(s<0)s=0; print \$1,s,\$3+pad}' \\
        | sort -k1,1 -k2,2n \\
        | bedtools merge -i - 2>/dev/null > pgx_positions.bed \\
        || awk 'BEGIN{OFS="\\t"} {if (c==\$1 && \$2<=e) {if(\$3>e) e=\$3} else {if(c) print c,s,e; c=\$1; s=\$2; e=\$3}} END{if(c) print c,s,e}' \\
             <(bcftools query -f '%CHROM\\t%POS0\\t%END\\n' pharmcat_positions.vcf.bgz \\
               | awk -v pad=${params.padding} 'BEGIN{OFS="\\t"}{s=\$2-pad; if(s<0)s=0; print \$1,s,\$3+pad}' \\
               | sort -k1,1 -k2,2n) > pgx_positions.bed

    test -s pgx_positions.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pharmcat_positions: ${params.pharmcat_version}
        bcftools: \$(bcftools --version | head -1 | cut -d' ' -f2)
    END_VERSIONS
    """
}

// The GRCh38 the pipeline normalises against. Real sequence only at the PharmCAT
// positions, N everywhere else, so coordinates stay genomic and the file is a few MB.
// The CRAM path needs real sequence over whole genes and asks for it separately.
process FETCH_REFERENCE_SLICE {
    label 'download'
    cpus 2
    publishDir path: { "${params.outdir}/refs" }, mode: 'copy'

    input:
    path bed

    output:
    tuple path('pgx_ref.fa.gz'), path('pgx_ref.fa.gz.fai'), path('pgx_ref.fa.gz.gzi'), emit: fasta
    path 'versions.yml',                                                               emit: versions

    script:
    """
    # htslib reads the .fai over https and fetches only the byte ranges it needs
    build_pgx_reference.py --source '${params.fasta_source}' --bed ${bed} --out pgx_ref.fa
    bgzip -@ ${task.cpus} pgx_ref.fa
    samtools faidx pgx_ref.fa.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | cut -d' ' -f2)
    END_VERSIONS
    """
}

process FETCH_CPIC_FREQUENCIES {
    label 'download'
    publishDir path: { "${params.outdir}/refs" }, mode: 'copy'

    output:
    path 'phenotype_frequencies.json', emit: frequencies
    path 'versions.yml',               emit: versions

    script:
    """
    fetch_cpic_frequencies.py --api ${params.cpic_api} --out phenotype_frequencies.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cpic_api: ${params.cpic_api}
    END_VERSIONS
    """
}

// PyPGx keeps its CNV classifiers and haplotype panels in a separate repository,
// one branch per release, because they outgrew the PyPI size limit.
process FETCH_PYPGX_BUNDLE {
    label 'download'
    publishDir path: { "${params.outdir}/refs" }, mode: 'copy'

    output:
    path 'pypgx-bundle', emit: bundle
    path 'versions.yml', emit: versions

    script:
    def base = "https://github.com/sbslee/pypgx-bundle/raw/${params.pypgx_version}"
    """
    mkdir -p pypgx-bundle/cnv/GRCh38 pypgx-bundle/1kgp/GRCh38
    curl -fsSL --retry 5 -o pypgx-bundle/cnv/GRCh38/CYP2D6.zip        ${base}/cnv/GRCh38/CYP2D6.zip
    curl -fsSL --retry 5 -o pypgx-bundle/1kgp/GRCh38/CYP2D6.vcf.gz    ${base}/1kgp/GRCh38/CYP2D6.vcf.gz
    curl -fsSL --retry 5 -o pypgx-bundle/1kgp/GRCh38/CYP2D6.vcf.gz.tbi ${base}/1kgp/GRCh38/CYP2D6.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pypgx_bundle: ${params.pypgx_version}
    END_VERSIONS
    """
}

// T1K genotypes against the IPD-IMGT/HLA allele sequences, so the database release is
// pinned: a later release renames alleles and the calls would quietly change.
process BUILD_HLA_INDEX {
    label 't1k'
    publishDir path: { "${params.outdir}/refs" }, mode: 'copy'

    output:
    path 'hla_dna_seq.fa', emit: index
    path 'hla_regions.bed', emit: regions
    path 'versions.yml',   emit: versions

    script:
    """
    curl -fsSL --retry 5 -o hla.dat.zip \\
        https://raw.githubusercontent.com/ANHIG/IMGTHLA/${params.imgt_release}/hla.dat.zip
    unzip -q -o hla.dat.zip

    t1k-build.pl -o hlaidx -d hla.dat

    # keep only the loci the pipeline reports on: the full database is 82 MB of
    # allele sequences and the extra loci only slow the read extraction down
    # t1k-build.pl names its output after the directory it was given, so find it
    built=\$(ls hlaidx/*_dna_seq.fa | head -1)
    awk -v want='${params.hla_genes}' '
        BEGIN { n = split(want, g, ","); for (i = 1; i <= n; i++) keep[g[i]] = 1 }
        /^>/ { split(substr(\$1, 2), p, "*"); use = (p[1] in keep) }
        use' "\$built" > hla_dna_seq.fa
    grep -c '^>' hla_dna_seq.fa

    # the chr6 windows to pull reads from, alongside the HLA contigs and the
    # unmapped reads; GRCh38 coordinates for HLA-A and HLA-B with 10 kb of flank
    cat <<-'END_REGIONS' | tr ' ' '\\t' > hla_regions.bed
	chr6 29932000 29956000
	chr6 31343000 31368000
	END_REGIONS

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        imgt_hla: ${params.imgt_release}
        t1k: \$(run-t1k 2>&1 | grep -m1 -i version | tr -d '\\n' || echo 1.0.10)
    END_VERSIONS
    """
}

// The whole GRCh38 analysis set, for the CRAM path only. A padded reference will not
// do here: CRAM stores differences against the reference and checks an MD5 per slice,
// so every base a read touches has to be the real one. Streamed through bgzip so the
// 3.2 GB plain copy never lands on disk.
process FETCH_GENOME {
    label 'download'
    cpus 4
    time 8.h
    publishDir path: { "${params.outdir}/refs" }, mode: 'copy'

    output:
    tuple path('genome.fa.gz'), path('genome.fa.gz.fai'), path('genome.fa.gz.gzi'), emit: fasta
    path 'versions.yml',                                                            emit: versions

    script:
    """
    curl -fsSL --retry 5 '${params.fasta_source}' | bgzip -@ ${task.cpus} > genome.fa.gz
    samtools faidx genome.fa.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        source: ${params.fasta_source}
        samtools: \$(samtools --version | head -1 | cut -d' ' -f2)
    END_VERSIONS
    """
}
