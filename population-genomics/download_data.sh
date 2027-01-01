#!/usr/bin/env bash
# Fetch the 1000 Genomes 30x phased chr20 VCF and sample metadata (about 660 MB).
# Usage: ./download_data.sh [data_dir]     default: ~/popgen_data
set -euo pipefail

DATA=${1:-$HOME/popgen_data}
PARTS=${PARTS:-6}   # EBI limits speed per connection, so split the file into ranges
BASE=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
PANEL=$BASE/working/20220422_3202_phased_SNV_INDEL_SV
VCF=1kGP_high_coverage_Illumina.chr20.filtered.SNV_INDEL_SV_phased_panel.vcf.gz

mkdir -p "$DATA/1kg" "$DATA/wbbc"
cd "$DATA/1kg"

fetch() { curl -fsS --retry 5 --retry-delay 3 "$@"; }

fetch -o samples_3202.txt "$BASE/20130606_g1k_3202_samples_ped_population.txt"
fetch -o panel_2504.txt "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
fetch -o "$VCF.tbi" "$PANEL/$VCF.tbi"

want=$(fetch "$PANEL/20220804_manifest.txt" | awk -v f="$VCF" '$1==f{print $2}')
md5_ok() { [[ -f $1 && $(md5sum < "$1" | cut -d' ' -f1) == "$want" ]]; }
size=$(curl -fsSI "$PANEL/$VCF" | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}')
if md5_ok "$VCF"; then
    echo "$VCF already complete"
else
    chunk=$(( size / PARTS + 1 ))
    pids=()
    for ((i = 0; i < PARTS; i++)); do
        from=$(( i * chunk )); to=$(( from + chunk - 1 ))
        (( to >= size )) && to=$(( size - 1 ))
        fetch -r "$from-$to" -o "$VCF.part$i" "$PANEL/$VCF" &
        pids+=($!)
    done
    # wait on each pid so that one failed range stops the script
    for p in "${pids[@]}"; do wait "$p"; done
    for ((i = 0; i < PARTS; i++)); do cat "$VCF.part$i"; done > "$VCF.tmp"
    # a transfer can come back with the right size and damaged bytes, so trust only the md5
    md5_ok "$VCF.tmp" || { echo "md5 mismatch on $VCF, rerun (PARTS=1 if it happens again)" >&2; exit 1; }
    mv "$VCF.tmp" "$VCF"
    for ((i = 0; i < PARTS; i++)); do rm -f "$VCF.part$i"; done
fi

if [[ ! -s $DATA/wbbc/WBBC.chr20.GRCh38.vcf.gz ]]; then
    cat <<MSG

The WBBC server rejects command-line downloads. Open these in a browser and save both
files to $DATA/wbbc/ :
  https://wbbc.westlake.edu.cn/data/WBBC.chr20.GRCh38.vcf.gz
  https://wbbc.westlake.edu.cn/data/WBBC.chr20.GRCh38.vcf.gz.tbi
MSG
fi
