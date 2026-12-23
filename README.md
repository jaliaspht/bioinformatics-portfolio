# Bioinformatics portfolio

I work on population genomics, pharmacogenomics and rare disease analysis. This repo collects
projects I built to show how I approach those problems end to end, from raw variant calls to
something a clinician or researcher could actually use.

Each folder is a standalone project with its own README, test data and instructions.

| Project | What it does | Status |
|---|---|---|
| [clinical-variant/acmg-sf-v3.3](clinical-variant/acmg-sf-v3.3/) | Nextflow pipeline that screens a VCF for ACMG SF v3.3 secondary findings and writes a PDF report per sample | working, test profile in CI |
| [clinical-variant/pgx-cpic](clinical-variant/pgx-cpic/) | Star alleles and CPIC prescribing recommendations from a VCF (plus CYP2D6 and HLA from reads), with a report that says which calls the data supports | working, test profile in CI |
| population-genomics | | planned |
| association-study | | planned |

## Running things

The pipelines use Nextflow with either Docker or conda. Each project has a `test` profile that
runs on a laptop in a few minutes, so you can check it works before pointing it at real data.

## Contact

Najamulia Sayyidina, [GitHub @jaliaspht](https://github.com/jaliaspht)
