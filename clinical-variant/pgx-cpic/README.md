# pgx-cpic

Takes a germline VCF (and a CRAM, if you have one), calls pharmacogene star alleles, and
writes a per-sample CPIC prescribing report that says plainly which drug recommendations
the data actually supports and which it does not.

GRCh38 only. Nextflow DSL2, `docker` and `conda` profiles, a `test` profile that runs on
three 1000 Genomes samples bundled in the repo.

## Why the honesty part matters

PharmCAT reads allele-defining positions out of a VCF. If a position is absent, it is a
no-call, and a gene with no-calls can still come back looking confident.

I checked this before designing anything. I took the full positions VCF, cut it down to
one position per gene, and ran PharmCAT on both. DPYD, RYR1, G6PD and CACNA1S still
returned `Reference/Reference` and `Normal Metabolizer` on the sparse file. The match
score was 2 out of a possible 2. The only hint was a `Missing positions: yes` line in the
HTML report.

So a pipeline that pipes a VCF into PharmCAT and renders whatever comes out will tell a
clinician that a patient is a normal DPYD metaboliser on the strength of one position out
of 83. Capecitabine at full dose is the consequence. That is the problem this pipeline is
built around: every call carries where it came from, and recommendations resting on
unexamined positions are held back rather than printed.

## Quick start

```bash
git clone https://github.com/jaliaspht/bioinformatics-portfolio.git
cd bioinformatics-portfolio/clinical-variant/pgx-cpic

# the PharmCAT jar is 32 MB, so it is fetched rather than kept in git
tests/fetch_test_bundle.sh

nextflow run main.nf -profile test,docker
```

Three samples, about four minutes on a laptop. Reports land in `results_test/samples/`.

That covers the VCF path. The CRAM path has its own test, because CYP2D6 and HLA need
real reads:

```bash
tests/fetch_cram_test_data.sh          # slices from the public 1000 Genomes 30x release
nextflow run main.nf -profile test_cram,docker
```

For real data, build the reference bundle once (PharmCAT positions and jar, a reference
slice, CPIC phenotype frequencies, and the PyPGx and HLA resources if you want the CRAM
path):

```bash
nextflow run main.nf --build_references --outdir refs -profile docker
```

Then:

```bash
nextflow run main.nf \
    --input samplesheet.csv \
    --refs refs/refs \
    --outdir results \
    -profile docker
```

The bundle downloads about 4 GB, most of it the GRCh38 analysis set. Allow an hour on a
home connection.

### Samplesheet

```csv
sample,vcf,sex,callable_bed,cram,outside_calls
HG00463,/data/HG00463.vcf.gz,XY,/data/HG00463.callable.bed,/data/HG00463.cram,
```

`sample`, `vcf` and `sex` are required; `sex` is `XX` or `XY` and decides the G6PD and
MT-RNR1 rules. `callable_bed` is where the filling decision gets made (below). `cram`
turns on CYP2D6 and HLA typing — a BAM works too. `outside_calls` lets you hand in star
alleles from somewhere else, and those win over anything the pipeline called itself.
`vcf_sample` renames a sample inside a multi-sample VCF.

## How it works

1. **PREP_VCF** (`bcftools 1.25`) pulls the one sample out, restricts to the 1236
   allele-defining positions, blanks genotypes under `--min_dp 10` / `--min_gq 20`, and
   left-normalises against the reference. It fails loudly if more than 10% of REF alleles
   disagree with GRCh38, which is what a GRCh37 VCF looks like.
2. **PHARMCAT_PREPROCESS** (PharmCAT 3.5.1) rewrites the VCF into the representation the
   allele definitions expect. I run it without `--absent-to-ref`; its own help calls that
   flag "DANGEROUS!" and it is right.
3. **FILL_REFERENCE** (`bin/fill_reference_calls.py`) walks PharmCAT's positions file and
   decides, position by position, whether an absent one can be called reference. Inside
   the sample's callable BED it becomes `0/0` with `FILTER=FilledRef`; outside it, it
   stays missing. Every decision goes into a per-position audit TSV.
4. **PYPGX_CYP2D6** and **EXTRACT_HLA_READS → T1K_HLA**, when a CRAM is supplied, call
   the two genes a VCF cannot answer.
5. **OUTSIDE_CALLS** (`bin/make_outside_calls.py`) turns those into PharmCAT's outside-call
   format, and writes a notes file for every gene it refused to call.
6. **PHARMCAT_RUN** matches diplotypes, assigns phenotypes, and looks up CPIC
   recommendations (`-rs CPIC`).
7. **SUMMARIZE / REPORT** (`bin/summarize_calls.py`, `bin/render_report.py`) joins the
   PharmCAT report with the audit, tags each gene `called` / `partial` / `ambiguous` /
   `not_called`, marks each recommendation `ok` / `ambiguous` / `held_back`, and renders a
   PDF with WeasyPrint.

23 genes, 1236 positions, 203 drugs — whatever PharmCAT 3.5.1 ships, plus CYP2D6, HLA-A
and HLA-B from reads.

## Output

```
results/
├── pgx_summary.tsv                     one row per sample
└── samples/HG00463/
    ├── HG00463.report.pdf              the clinical-style report
    ├── HG00463.report.html             same thing, for the browser
    ├── HG00463.genes.tsv               diplotype, phenotype, call quality, position counts
    ├── HG00463.drugs.tsv               drug, genes, recommendation, evidence tag
    ├── HG00463.audit.tsv               every allele-defining position and what happened to it
    ├── HG00463.summary.json            all of the above, for downstream code
    ├── HG00463.outside_calls.tsv       what was handed to PharmCAT from outside
    ├── HG00463.outside_notes.tsv       genes deliberately left uncalled, and why
    ├── cyp2d6/, hla/                   the raw PyPGx and T1K output
    └── pharmcat/                       PharmCAT's own HTML and JSON
```

A row in `genes.tsv` reads: `CYP2C19 | *2/*3 | Poor Metabolizer | called | 4 called, 39
filled, 0 missing of 43 | 39 position(s) taken as reference from the callable regions`.
You can see exactly how much of that call is observation and how much is inference.

In `drugs.tsv`, `evidence` is the column to read first. `held_back` means CPIC has a
recommendation but the gene behind it was not tested well enough to use it.

## Design decisions

**Absent is not reference.** `--missing_calls` has three settings. `callable` (default)
fills `0/0` only inside the sample's callable BED. `none` fills nothing, which is correct
and nearly useless: on a variant-only VCF with no BED, one of my test samples came out
with 1 actionable drug and 71 held back. `all` does what naive pipelines do, and the
report says so in as many words. A gene over `--max_missing_frac 0.2` missing is `partial`
and its drugs are held back regardless.

**The callable BED is the sample's, not the pipeline's.** Whether a position is reference
or unexamined is a property of that sequencing run, so it has to come in with the sample.
Deriving it inside the pipeline would mean guessing at depth thresholds I cannot see.

**CYP2D6 comes from reads, with PyPGx.** The gene's phenotype turns on copy number,
deletions and CYP2D6/CYP2D7 hybrids, none of which a SNV-level VCF can show. I looked at
Cyrius and Aldy first: Cyrius is PolyForm Strict (non-commercial only) and Aldy's licence
is research-only, so neither belongs in a portfolio pipeline someone might reuse. PyPGx
0.28.0 is MIT. On the two GeT-RM samples I tested it reproduced the consensus exactly
(`*2/*36+*10` and `*36+*10/*36+*10`).

**HLA typing needs more than the chr6 window.** This one cost me an afternoon and is the
most interesting thing I learned. GRCh38 analysis sets carry HLA decoy contigs, and reads
from a divergent allele align there instead of chr6. Typing HG00463 from the chr6 window
alone gave HLA-B\*15:01 and missed \*15:02 — the carbamazepine risk allele the sample
actually carries, with 59 reads sitting on the `HLA-B*15:02:01` contig. Once the decoy
contigs and the unmapped reads go in, T1K calls HLA-A \*11:01/\*02:07 and HLA-B \*15:02,
matching the 1000 Genomes HLA panel, and PharmCAT returns "do not use carbamazepine".

**A shaky outside call is worse than none.** An outside call overrides PharmCAT's matcher,
so `make_outside_calls.py` only passes on a diplotype when both alleles clear the quality
floor. When just one does and it is a CPIC risk allele, it reports that allele as
positive, which stays true whatever sits on the other chromosome. When the confident
allele is not a risk allele, it reports nothing at all, because a risk allele could be
hiding opposite it. Those refusals go in the notes file and the report lists the drugs
they left unanswered, so silence never reads as a negative result.

**CPIC only.** PharmCAT also carries DPWG and FDA annotations. Mixing guideline sources in
one report means two bodies disagreeing in adjacent rows with no way to tell which one you
are reading, so this runs `-rs CPIC` and says so on the front page.

**Population frequencies on the report.** Each phenotype shows how common it is in East
Asian, Central/South Asian and European groups, pulled from the CPIC API at bundle-build
time (`--frequency_groups` changes the panel). A CYP2C19 poor metaboliser is 13.0% of East
Asians and 2.4% of Europeans; that context belongs next to the call. The API returns 403
without a `User-Agent`, which took longer to work out than I would like to admit.

## Validation

Calls were checked against the GeT-RM consensus genotypes and the 1000 Genomes HLA panel
on the three bundled samples. CYP2C19 `*2/*3` → Poor Metabolizer, NUDT15 `*1/*3`, TPMT
`*1/*1` and `*1/*16`, CYP2C9 `*1/*2`, SLCO1B1 `*1/*15`, CYP3A5 `*3/*3`, UGT1A1 `*1/*80+*28`
(GeT-RM writes it `*60/*28`), CYP2D6 `*2/*36+*10` and `*36+*10/*36+*10`, HLA-B `*15:02`.
Genes whose callable BED excludes them come back `partial`, which is the point.

This is three samples, not a validation study. A proper concordance run across the 208
GeT-RM samples with public 30x CRAMs is the obvious next step and is not done yet.

## Limitations

- Research use only. No clinical validation, no accredited lab, no reportable range.
- Built for 30x WGS. Exome and panel data will have large unexamined stretches; the
  callable BED will tell you so, but the answer may be "mostly held back".
- No CYP2D6 or HLA without reads. From a VCF alone both come back `not_called` by design,
  rather than wrongly reference.
- T1K gives one reliable HLA allele per locus more often than two. The second allele is
  frequently below the quality floor, and the pipeline would rather say nothing.
- No phasing. Diplotypes come from unphased genotypes, so some ambiguity is unresolvable
  and is reported as `ambiguous`.
- Structural variation outside CYP2D6 (such as whole-gene deletions elsewhere) is invisible.
- The `test` profile covers the VCF path only. CRAM decoding needs full-length contigs, so
  the CRAM path has its own test with read slices rather than tiny synthetic data.
- Pinned to PharmCAT 3.5.1, IPD-IMGT/HLA 3660 and PyPGx 0.28.0. CPIC guidelines move;
  rebuild the bundle rather than trusting an old one.

## References

- Sangkuhl K, Whirl-Carrillo M, Whaley RM, et al. Pharmacogenomics Clinical Annotation
  Tool (PharmCAT). *Clin Pharmacol Ther* 2020. [doi:10.1002/cpt.1568](https://doi.org/10.1002/cpt.1568)
- Klein TE, Ritchie MD, et al. PharmCAT: a how-to guide. *Clin Pharmacol Ther* 2023.
  [doi:10.1002/cpt.2790](https://doi.org/10.1002/cpt.2790)
- Huddart R, Fohner AE, Whirl-Carrillo M, et al. Standardized biogeographic grouping
  system for annotating populations in pharmacogenetic research. *Clin Pharmacol Ther*
  2019. [doi:10.1002/cpt.1322](https://doi.org/10.1002/cpt.1322)
- Pratt VM, Everts RE, Aggarwal P, et al. Characterization of 137 genomic DNA reference
  materials for 28 pharmacogenetic genes: a GeT-RM collaborative project. *J Mol Diagn*
  2016. [doi:10.1016/j.jmoldx.2015.08.005](https://doi.org/10.1016/j.jmoldx.2015.08.005)
- Scheinfeldt LB, Gaedigk A, Pratt VM, et al. Consolidated pharmacogenetic and HLA
  reference material table. *J Mol Diagn* 2025.
  [doi:10.1016/j.jmoldx.2025.02.008](https://doi.org/10.1016/j.jmoldx.2025.02.008)
- Gaedigk A, Turner A, Everts RE, et al. Characterization of reference materials for
  genetic testing of CYP2D6 alleles. *J Mol Diagn* 2019.
  [doi:10.1016/j.jmoldx.2019.06.007](https://doi.org/10.1016/j.jmoldx.2019.06.007)
- Song L, Bai G, Liu XS, Li B, Li H. Efficient and accurate KIR and HLA genotyping with
  massively parallel sequencing data (T1K). *Genome Res* 2023.
  [doi:10.1101/gr.277585.122](https://doi.org/10.1101/gr.277585.122)
- Lee SB, Shin JY, Kwon NJ, Kim C, Seo JS. ClinPharmSeq: a targeted sequencing panel for
  clinical pharmacogenetics implementation. *PLoS One* 2022 — the PyPGx star-allele
  validation. [doi:10.1371/journal.pone.0272129](https://doi.org/10.1371/journal.pone.0272129)
- PyPGx source and resource bundle: https://github.com/sbslee/pypgx
