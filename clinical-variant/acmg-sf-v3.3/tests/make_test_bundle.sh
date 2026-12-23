#!/usr/bin/env bash
# Cut a full reference bundle down to a few genes, for the test profile and CI.
#
# The full bundle is ~150 MB, which is too much to keep in git. The genes below
# are the ones the spiked test samples touch, so the test still exercises every
# reporting rule.
#
# Pass the test VCFs as extra arguments to keep ClinVar and gnomAD records only
# at the positions those samples carry. That takes the bundle from ~30 MB to a
# few MB, at the cost of the ClinVar verdict table covering only those sites.
# Gene models and the FASTA are kept whole, because VEP needs full transcripts.
#
# usage: tests/make_test_bundle.sh <full_bundle/refs> <out_dir> [test.vcf.gz ...]
set -euo pipefail

src=$1
out=$2
shift 2
vcfs=("$@")
genes="ABCD1 APOB BRCA2 BTD GLA HFE LDLR LMNA MUTYH RYR1 TP53 TTN"
mkdir -p "$out"

pattern=$(echo $genes | tr ' ' '|')
awk -v p="^($pattern)\$" '$4 ~ p' "$src/sf_genes.bed" > "$out/sf_genes.bed"
n=$(wc -l < "$out/sf_genes.bed")
[ "$n" -eq "$(echo $genes | wc -w)" ] || { echo "expected $(echo $genes | wc -w) genes, got $n" >&2; exit 1; }

# MANE table and GTF: keep only the test genes
awk -v p="^($pattern)\$" 'NR==1 || $1 ~ p' "$src/sf_mane.tsv" > "$out/sf_mane.tsv"
zcat "$src/sf_genes.gtf.gz" \
    | awk -v p="gene_name \"($pattern)\";" '$0 ~ p' \
    | bgzip > "$out/sf_genes.gtf.gz"
tabix -f -p gff "$out/sf_genes.gtf.gz"

# FASTA: same masked layout, but only the test regions carry sequence
build_sf_reference.py --source "$src/sf_ref.fa.gz" --bed "$out/sf_genes.bed" --out "$out/sf_ref.fa"
bgzip -f -@ 2 "$out/sf_ref.fa"
samtools faidx "$out/sf_ref.fa.gz"

targets="$out/sf_genes.bed"
if [ ${#vcfs[@]} -gt 0 ]; then
    # the sample VCFs are not normalised yet, so allow a little slack around each site
    for v in "${vcfs[@]}"; do
        bcftools query -f '%CHROM\t%POS\n' "$v"
    done | awk -v OFS='\t' '{s=$2-20; if (s<0) s=0; print $1, s, $2+20}' | sort -k1,1 -k2,2n > "$out/targets.bed"
    targets="$out/targets.bed"
fi

for f in clinvar_sf gnomad_exomes_sf gnomad_genomes_sf; do
    bcftools view -R "$out/sf_genes.bed" "$src/$f.vcf.gz" -Ou \
        | bcftools view -T "$targets" -Ou \
        | bcftools norm -d exact -Oz -o "$out/$f.vcf.gz"
    bcftools index -f -t "$out/$f.vcf.gz"
done
rm -f "$out/targets.bed"

# submissions only for variants that are left, and only those that matter:
# any variant someone called P/LP, or that is conflicting
bcftools query -i 'CLNSIG~"athogenic" || CLNSIG~"onflicting"' -f '%ID\n' "$out/clinvar_sf.vcf.gz" | sort -u > "$out/ids.txt"
zcat "$src/clinvar_sf_scv.tsv.gz" \
    | awk -F'\t' 'NR==FNR {keep[$1]=1; next} FNR==1 || ($1 in keep)' "$out/ids.txt" - \
    | gzip -9 > "$out/clinvar_sf_scv.tsv.gz"
rm "$out/ids.txt"

python3 - "$src/bundle.json" "$out/bundle.json" "$genes" <<'EOF'
import json, sys
info = json.load(open(sys.argv[1]))
info["genes_subset"] = ",".join(sys.argv[3].split())
info["note"] = "test bundle cut from a full bundle with tests/make_test_bundle.sh"
json.dump(info, open(sys.argv[2], "w"), indent=2)
EOF

du -sh "$out"
