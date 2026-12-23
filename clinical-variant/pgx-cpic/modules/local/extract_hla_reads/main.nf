// Collect the reads HLA typing needs, which is more than the chr6 windows.
//
// GRCh38 analysis sets carry HLA decoy contigs, and a read from a divergent allele
// lands on one of those rather than on chr6. For HG00463 every read supporting
// HLA-B*15:02 sat on the HLA-B*15:02:01 contig: typing from the chr6 window alone
// called *15:01 and missed the carbamazepine risk allele. Reads that match no
// contig well enough end up unmapped, so those come too.
//
// This runs apart from T1K because the T1K package ships a samtools from 2013 that
// cannot read CRAM.
process EXTRACT_HLA_READS {
    tag "${meta.id}"
    label 'tools'
    publishDir path: { "${params.outdir}/samples/${meta.id}/hla" }, mode: 'copy', pattern: '*.tsv'

    input:
    tuple val(meta), path(cram), path(crai)
    tuple path(fasta), path(fai), path(gzi)
    path regions

    output:
    tuple val(meta), path('reads_1.fq.gz'), path('reads_2.fq.gz'), emit: reads
    tuple val(meta), path("${meta.id}.hla_reads.tsv"),              emit: counts
    path 'versions.yml',                                           emit: versions

    script:
    """
    samtools view -H -T ${fasta} ${cram} \\
        | awk -F'\\t' '/^@SQ/ {for (i = 2; i <= NF; i++) if (\$i ~ /^SN:HLA-/) {sub(/^SN:/, "", \$i); print \$i}}' \\
        > hla_contigs.txt

    samtools view -b -T ${fasta} -o mapped.bam ${cram} \\
        \$(awk '{printf "%s:%s-%s ", \$1, \$2 + 1, \$3}' ${regions}) \\
        \$(tr '\\n' ' ' < hla_contigs.txt)

    # '*' is the unmapped block; a file without one is fine, hence the fallback
    samtools view -b -T ${fasta} -o unmapped.bam ${cram} '*' 2>/dev/null \\
        || samtools view -H -b -T ${fasta} -o unmapped.bam ${cram}

    samtools cat -o all.bam mapped.bam unmapped.bam
    samtools collate -u -O all.bam \\
        | samtools fastq -1 reads_1.fq.gz -2 reads_2.fq.gz -0 /dev/null -s /dev/null -n -

    {
        printf 'source\\treads\\n'
        printf 'hla_contigs_declared\\t%s\\n' "\$(wc -l < hla_contigs.txt)"
        printf 'mapped\\t%s\\n' "\$(samtools view -c mapped.bam)"
        printf 'unmapped\\t%s\\n' "\$(samtools view -c unmapped.bam)"
    } > ${meta.id}.hla_reads.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | cut -d' ' -f2)
    END_VERSIONS
    """
}
