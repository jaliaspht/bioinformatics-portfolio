# Bioinformatics portfolio

I work on population genomics, pharmacogenomics and rare disease analysis. This repo collects
projects I built to show how I approach those problems end to end, from raw variant calls to
something a clinician or researcher could actually use.

Each folder is a standalone project with its own README, test data and instructions.

| Project | What it does | Status |
|---|---|---|
| [clinical-variant/acmg-sf-v3.3](clinical-variant/acmg-sf-v3.3/) | Nextflow pipeline that screens a VCF for ACMG SF v3.3 secondary findings and writes a PDF report per sample | working, test profile in CI |
| [clinical-variant/pgx-cpic](clinical-variant/pgx-cpic/) | Star alleles and CPIC prescribing recommendations from a VCF (plus CYP2D6 and HLA from reads), with a report that says which calls the data supports | working, test profile in CI |
| [population-genomics](population-genomics/) | Jupyter notebook asking how much Chinese population structure the 1000 Genomes East Asian samples capture, using chr20 and WBBC regional frequencies | working, unit tests in CI |
| association-study | | planned |

## Running things

The clinical-variant pipelines use Nextflow with either Docker or conda, and each has a `test`
profile that runs on a laptop in a few minutes, so you can check it works before pointing it at
real data. The population-genomics project is a notebook instead: a conda environment, a script
that fetches its own data, and one chromosome so the whole thing fits on a laptop.

## Contact

Najamulia Sayyidina, [GitHub @jaliaspht](https://github.com/jaliaspht)
