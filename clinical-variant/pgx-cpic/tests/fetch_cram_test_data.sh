#!/usr/bin/env bash
# Test data for the CRAM path: CYP2D6 with PyPGx and HLA with T1K.
#
# Nothing here is kept in git. Everything comes from the public 1000 Genomes 30x
# release on the AWS mirror, sliced down to the regions the two callers read.
#
#   tests/fetch_cram_test_data.sh
#   nf-test test tests/cram.nf.test --profile +docker
#
# HG00463 (CHS) carries HLA-B*15:02 and CYP2D6 *36+*10/*36+*10 by GeT-RM consensus,
# which makes it the one sample worth testing: a false negative on *15:02 is the
# error that matters most in this pipeline.
#
# The reads are written as BAM rather than CRAM on purpose. CRAM stores differences
# against the reference and checks an MD5 per slice, so decoding a slice needs the
# exact bases of its whole span -- for the HLA slice that is 1.4 Mb of chr6. BAM
# carries its own sequence and needs no reference at all.
set -euo pipefail

sample="${SAMPLE:-HG00463}"
run="${RUN:-ERR3240191}"
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/data/cram"
refs="$here/data/refs"
mkdir -p "$out" "$refs"

mirror=https://1000genomes.s3.amazonaws.com
cram="$mirror/1000G_2504_high_coverage/data/$run/$sample.final.cram"
fasta="$mirror/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"

# CYP2D6 with its CYP2D7 neighbour, the VDR control gene, and the two HLA windows
regions=(
    chr22:42100000-42180000
    chr12:47830000-47915000
    chr6:29932000-29956000
    chr6:31343000-31368000
)

if [ ! -s "$out/$sample.pgx.bam" ]; then
    echo "slicing reads from $sample"
    samtools view -b -T "$fasta" -o "$out/regions.bam" "$cram" "${regions[@]}"

    # Reads from a divergent HLA allele align to the HLA decoy contigs, not to chr6,
    # so they have to be collected separately. In batches: asking for all 312 at
    # once makes the connection give up partway through.
    samtools view -H -T "$fasta" "$out/regions.bam" \
        | awk -F'\t' '/^@SQ/ {for (i = 2; i <= NF; i++) if ($i ~ /^SN:HLA-[AB]\*/) {sub(/^SN:/, "", $i); print $i}}' \
        > "$out/hla_contigs.txt"

    split -l 50 "$out/hla_contigs.txt" "$out/batch."
    for batch in "$out"/batch.*; do
        echo "  HLA contigs: $(basename "$batch")"
        samtools view -b -T "$fasta" -o "$batch.bam" "$cram" $(tr '\n' ' ' < "$batch")
    done

    samtools cat -o "$out/all.bam" "$out/regions.bam" "$out"/batch.*.bam
    samtools sort -o "$out/$sample.pgx.bam" "$out/all.bam"
    samtools index "$out/$sample.pgx.bam"
    rm -f "$out"/batch.* "$out/all.bam" "$out/regions.bam" "$out/hla_contigs.txt"
fi

# A genome holding real bases only where those reads sit, N everywhere else. PyPGx
# calls variants over CYP2D6 and needs the sequence; nothing else does.
if [ ! -s "$refs/genome.fa.gz" ]; then
    echo "building the padded test genome"
    curl -fsSL -o "$out/full.fa.fai" "$fasta.fai"
    for region in "${regions[@]}"; do
        samtools faidx "$fasta" "$region"
    done > "$out/regions.fa"

    python3 "$here/build_test_genome.py" \
        --fai "$out/full.fa.fai" \
        --sequences "$out/regions.fa" \
        --out "$refs/genome.fa"
    bgzip -f "$refs/genome.fa"
    samtools faidx "$refs/genome.fa.gz"
    rm -f "$out/full.fa.fai" "$out/regions.fa"
fi

# T1K types against IPD-IMGT/HLA allele sequences, not against the genome
if [ ! -s "$refs/hla_dna_seq.fa" ]; then
    echo "building the HLA allele index (IPD-IMGT/HLA ${IMGT_RELEASE:-3660})"
    mkdir -p "$out/imgt"
    curl -fsSL --retry 5 -o "$out/imgt/hla.dat.zip" \
        "https://raw.githubusercontent.com/ANHIG/IMGTHLA/${IMGT_RELEASE:-3660}/hla.dat.zip"
    unzip -q -o "$out/imgt/hla.dat.zip" -d "$out/imgt"
    t1k-build.pl -o "$out/imgt/idx" -d "$out/imgt/hla.dat"
    # t1k-build.pl names its output after the directory, so find it rather than guess
    built=$(ls "$out"/imgt/idx/*_dna_seq.fa | head -1)
    awk '/^>/ {use = ($0 ~ /^>HLA-A\*/ || $0 ~ /^>HLA-B\*/)} use' "$built" > "$refs/hla_dna_seq.fa"
    printf 'chr6\t29932000\t29956000\nchr6\t31343000\t31368000\n' > "$refs/hla_regions.bed"
    rm -rf "$out/imgt"
fi

# PyPGx keeps its copy number models in a separate repository, one branch per release
if [ ! -d "$refs/pypgx-bundle" ]; then
    echo "cloning the PyPGx resource bundle"
    git clone -b "${PYPGX_VERSION:-0.28.0}" --depth 1 \
        https://github.com/sbslee/pypgx-bundle "$refs/pypgx-bundle"
fi

echo "CRAM test data ready:"
ls -la "$out/$sample.pgx.bam" "$refs/genome.fa.gz" "$refs/hla_dna_seq.fa"
