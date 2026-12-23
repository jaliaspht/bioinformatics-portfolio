#!/usr/bin/env bash
# Pull gnomAD v4.1 sites for the SF gene regions only, straight from the public
# bucket via tabix range requests. The full exome+genome VCFs are ~1 TB; the SF
# slice is a few hundred MB, so there is no reason to download the rest.
#
# usage: fetch_gnomad_regions.sh <regions.bed> <exomes|genomes> <out.vcf.gz> [threads]
set -euo pipefail

bed=$1
dataset=$2
out=$3
threads=${4:-2}
base=${GNOMAD_BASE:-https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf}

# fields worth carrying: overall AF/AC/AN/hom count, the max filtering AF
# (Whiffin et al. 2017), and the East/South Asian AFs that matter most for
# the populations I work with
keep='INFO/AC,INFO/AN,INFO/AF,INFO/nhomalt,INFO/grpmax,INFO/fafmax_faf95_max,INFO/AF_eas,INFO/AF_sas,INFO/AF_XY,INFO/nhomalt_XY'

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

i=0
for chrom in $(cut -f1 "$bed" | uniq); do
    url="$base/$dataset/gnomad.$dataset.v4.1.sites.$chrom.vcf.bgz"
    awk -v c="$chrom" '$1==c' "$bed" > "$tmp/$chrom.bed"
    i=$((i+1))
    # htslib retries flaky range requests poorly, so retry the whole chromosome
    for attempt in 1 2 3; do
        if bcftools view -f PASS -R "$tmp/$chrom.bed" "$url" -Ou 2>"$tmp/$chrom.err" \
            | bcftools annotate -x "^$keep" -Ob -o "$tmp/$(printf %03d $i).$chrom.bcf"; then
            break
        fi
        echo "retry $attempt for $chrom" >&2
        sleep $((attempt * 10))
        [ "$attempt" = 3 ] && { cat "$tmp/$chrom.err" >&2; exit 1; }
    done
    echo "$dataset $chrom done" >&2
done

# per-chromosome pieces are already in order; padded gene regions can overlap,
# so drop the exact duplicates that -R produces there
bcftools concat --threads "$threads" "$tmp"/*.bcf -Ou \
    | bcftools sort -Ou \
    | bcftools norm -d exact -Oz -o "$out"
bcftools index -t "$out"
