# ACMG SF v3.3 secondary findings screen

A Nextflow pipeline that takes a germline VCF and checks the 84 genes on the ACMG secondary findings list (v3.3, Lee et al. 2025). For each sample it writes a PDF report saying which genes have a reportable finding, which need a human to look, and why everything else was left out.

I built it to answer a question that simple "ClinVar P/LP in an SF gene" filters get wrong: is the variant pathogenic *for the condition ACMG actually asks you to report*? A RYR1 variant that is pathogenic for central core myopathy isn't a malignant hyperthermia finding. A TTN missense isn't reportable at all. The pipeline checks this at the level of individual ClinVar submissions, not the aggregate label.

## Quick start

You need Java 17+, Nextflow 24.10 or newer, and either Docker or conda.

The pipeline lives in a subfolder of my portfolio repo, so `nextflow run jaliaspht/bioinformatics-portfolio` won't find it. Clone the repo and run from this folder:

```bash
git clone https://github.com/jaliaspht/bioinformatics-portfolio.git
cd bioinformatics-portfolio/clinical-variant/acmg-sf-v3.3
```

Then try the test profile. It needs no downloads beyond the container images:

```bash
# two test samples against a 12-gene reference bundle kept in the repo (~2 min)
nextflow run main.nf -profile test,docker
```

Results land in `results_test/`. Open `results_test/samples/HG002_spiked/HG002_spiked.report.pdf`.

For real samples, build the full reference bundle once per ClinVar release. It downloads ClinVar (the submission file alone is about 400 MB) and the Ensembl GTF, and queries gnomAD remotely for the SF regions; the finished bundle is about 150 MB. Then point `--refs` at it:

```bash
nextflow run main.nf --build_references --outdir bundle -profile docker
nextflow run main.nf --input samplesheet.csv --refs bundle/refs --outdir results -profile docker
```

The samplesheet has three required columns and one optional:

```csv
sample,vcf,sex,vcf_sample
NA12878,/data/NA12878.vcf.gz,XX,
P001,/data/batch1.joint.vcf.gz,XY,P001_S12
```

`sex` is `XX`, `XY` or `unknown`. It decides how chrX genotypes are read (GLA, OTC, ABCD1). `vcf_sample` is the column name inside the VCF, if it differs from `sample`. A multi-sample VCF is fine; each row picks one sample out of it.

## How it works

![Pipeline flow: reference bundle built once, then each sample goes through bcftools, VEP, classification and the PDF report](docs/pipeline_flow.png)

The same steps as text (the diagram is drawn by `docs/make_flow_diagram.py`):

```
reference bundle (once per ClinVar release)
  Ensembl 116 GTF + MANE v1.5 ─► SF gene regions (84 genes, ±5 kb)
                              ─► GRCh38 FASTA, N outside those regions
  gnomAD v4.1 exomes/genomes  ─► remote tabix queries, SF regions only
  ClinVar VCF + submission_summary ─► cut to SF regions, normalised

per run
  CLINVAR_VERDICT   one verdict per ClinVar variant from its individual submissions

per sample
  PREP_SAMPLE_VCF   bcftools: pick sample, SF regions, chr names, split + left-align, ALT present only
  VEP               VEP 116.3, GTF mode, MANE Select / HGVS
  CLASSIFY          join ClinVar verdict + gnomAD, apply per-gene rules, QC flags
  REPORT            Jinja2 + WeasyPrint → HTML and PDF
```

1. **Condition check (`bin/clinvar_condition_verdict.py`).** ClinVar's VCF gives one significance and a list of conditions, but doesn't say which submitter called it pathogenic for which disease. The `submission_summary` file does. For every P/LP variant in the SF genes I read each submission (SCV), drop flagged ones and ones that don't count toward the aggregate, and sort the condition name into one of five groups using per-gene patterns in `assets/sf_condition_terms.tsv`: the SF condition, a named different disease, an umbrella term ("hereditary cancer-predisposing syndrome"), a generic label ("not provided", "MEN1-related disorder"), or something else. Expert panel and practice guideline submissions win outright.
2. **Region cut and normalisation.** Everything is restricted to the SF regions early, so a whole-genome VCF goes through in a minute or two. Sample and ClinVar alleles are normalised against the same FASTA, so they match on `chrom:pos:ref:alt` and not on rsID.
3. **Annotation.** VEP gives consequence, HGVS and the MANE Select transcript. The RefSeq accession (NM_) comes from the NCBI MANE summary file.
4. **Per-gene rules (`bin/classify_findings.py`).** These follow Table 1 of the v3.3 paper:
   - 70 genes report any P/LP variant.
   - 8 recessive genes (MUTYH, BTD, GAA, ATP7B, CASQ2, TRDN, RPE65, CYP27A1) need two alleles. When the VCF is phased I check cis/trans; when it isn't, I report with a "phase unknown" note.
   - GLA and OTC: hemizygous males and heterozygous females are both reported. ABCD1: single heterozygous females are not.
   - HFE: only p.Cys282Tyr homozygotes.
   - TTN: only truncating variants.
   - A loss-of-function variant in a gain-of-function gene (RYR1, CACNA1S, APOB, PCSK9, RET) goes to review rather than straight to the report.
5. **QC flags** are attached but don't hide anything on their own: failing FILTER, DP < 10, GQ < 20, allele balance < 0.25, TP53 allele balance under 0.35 (possible clonal haematopoiesis), indels in homopolymers, PMS2 exons 11–15 (PMS2CL pseudogene), and a gnomAD FAF95 too high for a dominant disorder.

## Output

```
results/
  sf_summary.tsv                    one line per sample: reportable / review / carrier genes
  samples/<id>/<id>.report.pdf      the report
  samples/<id>/<id>.variants.tsv    every SF variant considered, with status and reason
  samples/<id>/<id>.genes.tsv       one call per gene that had any candidate
  samples/<id>/<id>.summary.json    what the report is rendered from
  clinvar/clinvar_sf_verdict.tsv    the condition verdict for every ClinVar variant in the SF genes
  clinvar/condition_term_audit.tsv  how each condition name was classified, with counts
  pipeline_info/                    software versions, trace, timeline
```

A gene call is one of:

| call | meaning |
|---|---|
| REPORTABLE | meets the ACMG rule for that gene |
| REVIEW | probably relevant, but a person should decide (umbrella-only evidence, conflicting submissions, LoF in a GoF gene, unclassified LoF) |
| CARRIER | one P/LP allele in a recessive gene. Not a secondary finding, listed separately |
| NOT_REPORTED | a P/LP variant is there, but the gene's rule excludes it (TTN missense, HFE not C282Y/C282Y, single ABCD1 het) |

Each variant row in `variants.tsv` carries a `reason` column, so you can see why a variant was left out without reading code.

You can override a ClinVar call after review with `--overrides overrides.csv` (`variation_id,action,reason`, where action is `KEEP` or `EXCLUDE`). The reason is required and is printed in the report.

## Design decisions

**Submission-level matching instead of CLNSIG + CLNDN.** I first tried filtering on the VCF fields and it doesn't hold up. CLNDN lists every condition anyone submitted, and CLNSIG is the aggregate, so you can't tell whether the pathogenic call was for the SF disease. On the December 2026 ClinVar release, 1,382 variants that are P/LP with at least one star in an SF gene are pathogenic *only* for a non-SF disease. A VCF-only filter would report all of them.

**Writing the condition patterns took the most time, and they are deliberately strict.** I checked them against the audit table. A few mistakes were worth catching. "Myopathy" matched inside "cardiomyopathy" and moved 5,000+ TTN dilated cardiomyopathy submissions into the wrong group. "Fredrickson type IIa" is how 3,000+ LDLR submissions name familial hypercholesterolemia. Some labels are left as "other disease" on purpose: COL3A1 with thoracic aortic aneurysm, TP53 with "familial cancer of breast". A miss there goes to review, not to the report, and I'd rather it went that way.

**VEP in GTF mode, not the cache.** The VEP 116 cache is 26 GB. The pipeline only ever looks at 84 genes, so I give VEP the Ensembl 116 GTF for those genes and a GRCh38 FASTA that is N everywhere else (same coordinates, about 12 MB compressed). Consequences and HGVS for these transcripts come out the same. The cost is that VEP's own frequency fields are empty, so gnomAD is joined separately.

**gnomAD by remote query.** `bcftools view -R` against the public gnomAD v4.1 bucket fetches only the SF regions, about 60 MB instead of several TB. It runs once, when the bundle is built.

**Transcript naming.** Reports use the MANE Select transcript, which isn't always the one in the ACMG table. HFE is NM_000410.4 in MANE and NM_000410.3 in the paper; C282Y is at the same genomic position either way (chr6:26092913 G>A). For MUTYH the familiar names G396D and Y179C come from an older transcript. On MANE they are c.1103G>A and c.452A>G, and the report gives the HGVS.

**Two test samples instead of one.** HG002 from GIAB has no SF findings (I checked), which is a useful negative control but tests nothing. I added known ClinVar variants to it and built a second, synthetic XX sample so every rule is hit at least once: hemizygous and heterozygous GLA, ABCD1 single het, MUTYH in trans and unphased, HFE homozygous, TTN truncating vs missense, RYR1 for the wrong disease, a TP53 low allele fraction. The spikes are listed in `tests/data/spikes.tsv`.

## Limitations

- Small variants only. No CNVs or structural variants, so whole-exon deletions in BRCA1, MSH2, PMS2 and others are missed. That is a real gap for secondary findings.
- Novel variants are not classified. A rare LoF that isn't in ClinVar goes to REVIEW; there is no ACMG/AMP scoring of new variants.
- TTN: ACMG restricts reporting to truncating variants in exons constitutively expressed in the cardiac isoform (high PSI). I report any truncating TTN variant and leave the exon check to the reviewer.
- PMS2 calls in exons 11–15 can't be trusted from short reads because of PMS2CL. They are flagged, not resolved.
- Phase comes only from the VCF. Read-backed phasing would settle more MUTYH-style cases.
- GRCh38 only. A GRCh37 VCF is stopped early, when more than 10% of sites disagree with the reference.
- This is a portfolio project, not a validated clinical test. Every finding in the report still needs review by a qualified person.

## References

- Lee K, et al. ACMG SF v3.3 list for reporting of secondary findings in clinical exome and genome sequencing. *Genet Med*. 2025;27(8):101454. doi:10.1016/j.gim.2025.101454
- Landrum MJ, et al. ClinVar: improvements to accessing data. *Nucleic Acids Res*. 2020;48(D1):D835–D844. doi:10.1093/nar/gkz972
- McLaren W, et al. The Ensembl Variant Effect Predictor. *Genome Biol*. 2016;17:122. doi:10.1186/s13059-016-0974-4
- Morales J, et al. A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. *Nature*. 2022;604:310–315. doi:10.1038/s41586-022-04558-8
- Chen S, et al. A genomic mutational constraint map using variation in 76,156 human genomes. *Nature*. 2024;625:92–100. doi:10.1038/s41586-023-06045-0
- Zook JM, et al. An open resource for accurately benchmarking small variant and reference calls. *Nat Biotechnol*. 2019;37:561–566. doi:10.1038/s41587-019-0074-6
