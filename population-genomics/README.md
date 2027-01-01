# Chromosome 20: 1000 Genomes and WBBC

A Jupyter notebook that asks how much of the genetic structure inside China the 1000 Genomes
East Asian samples actually capture, using chromosome 20 from the 1000 Genomes 30x release
and the published per-region allele frequencies from the Westlake BioBank for Chinese.

It matters because those 504 East Asian samples are what a lot of imputation panels and
population-frequency lookups rest on. WBBC sequenced 4,535 people across 29 Chinese
administrative divisions and found that Han Chinese split into four regional groups. If
1000 Genomes misses that, a frequency pulled from it for a Chinese patient is the wrong
frequency.

Everything runs on a laptop. The data is one chromosome, peak memory is under 1 GB, and the
slow step is an ancestry model that takes about 35 minutes.

## Quick start

```bash
git clone https://github.com/jaliaspht/bioinformatics-portfolio.git
cd bioinformatics-portfolio/population-genomics

conda env create -f environment.yml
conda activate popgen

./download_data.sh          # 687 MB, checksummed against the EBI manifest
jupyter lab chr20-1kg-wbbc.ipynb
```

`download_data.sh` splits the file into six ranges, because EBI throttles a single
connection to about 400 KB/s and six of them finish in four minutes instead of twenty-six.
It then checks the md5 against the release manifest. That check is not decoration: on my
first run the file arrived at exactly the right size with two corrupt blocks in it, and only
the checksum noticed.

The WBBC file has to be fetched by hand. Its server returns 403 to anything that is not a
browser, so save these two next to the 1000 Genomes data in `~/popgen_data/wbbc/`:

- <https://wbbc.westlake.edu.cn/data/WBBC.chr20.GRCh38.vcf.gz>
- <https://wbbc.westlake.edu.cn/data/WBBC.chr20.GRCh38.vcf.gz.tbi>

The notebook runs without it and skips the two sections that need it.

One gotcha that file is worth knowing about: it declares no INFO fields in its header. bcftools
then treats `AF` and `North_AN` as strings, and `bcftools query -f '%INFO/AF'` returns nothing
at all, with no error and no non-zero exit. The notebook writes a typed header and re-applies
it with `bcftools annotate -h` before reading anything.

## What the notebook does

| Step | Tool | Why |
|---|---|---|
| Import chr20, keep 2,504 unrelated samples, biallelic SNVs | PLINK2 | PCA and ancestry models assume unrelated individuals; the 30x release adds 698 relatives |
| LD prune, with and without the centromere masked | PLINK2 | See below. This is the step that decides whether the rest is meaningful |
| PCA, globally and within East Asia | PLINK2 | Continental structure, then the structure that the question is actually about |
| Ancestry proportions, K = 2 to 6 | fastmixture | Cross-validation picks K; the East Asian result is the interesting one |
| FST among populations | PLINK2 and `popgen_fst.py` | PLINK2 needs genotypes, which WBBC does not publish, so the notebook carries its own estimator |
| FST and frequency comparison against WBBC regions | `popgen_fst.py` | The only way to bring WBBC into a sample-level analysis |

## The thing one chromosome gets wrong

Single-chromosome analyses have a failure mode that whole-genome ones mostly avoid: a long
stretch of high linkage disequilibrium can take over a principal component, and that
component then describes a haplotype block rather than a population.

The notebook tests for it instead of assuming either way. For each PC it measures what share
of the squared loading falls in the single busiest megabase. Structure spreads out; an LD
artefact concentrates.

| PC | East Asia, unmasked | East Asia, centromere masked |
|---|---|---|
| PC1 | 3.9% | 4.3% |
| PC2 | 12.7% | 5.1% |
| PC3 | 13.4% | 3.6% |

PC2 and PC3 were mostly one region near the centromere. Reading a CHB-versus-CHS split off
the unmasked PC2 would have been reading a haplotype. The same thing happens to PC5 in the
global PCA, at 20% before masking and 4.6% after.

So the notebook masks chr20:25.5-34 Mb everywhere. That fixes this component. It does not
make 64 Mb behave like 3 Gb, and the limitations section says so.

## Checking the FST estimator

WBBC publishes sites and allele frequencies, never genotypes, so PLINK2 cannot compute
anything against it. `popgen_fst.py` implements Hudson's FST as a ratio of averages with a
weighted block jackknife, which takes frequencies and allele counts and nothing else.

Two checks before it gets pointed at WBBC:

- `tests/test_popgen_fst.py` simulates populations with a known FST under the
  Balding-Nichols model, including pairs as lopsided as 8,000 against 80 alleles, which is
  what WBBC South against Lingnan looks like.
- The notebook runs it against PLINK2's `--fst method=hudson` on the same 1000 Genomes data,
  one from frequencies and one from genotypes. They agree to 1.1e-8.

## What came out

Three results worth pulling out of the notebook.

**The chr20 FST reproduces the published genome-wide numbers.** All five WBBC region pairs
that Cong et al. report land within two jackknife standard errors of the values here, three of
them within one: North-South 0.00161 against 0.00150 published, Central-South 0.00085 against
0.00083. One chromosome, a different variant set, and a separate implementation agreeing with
a published result is the strongest check in the notebook.

**CHB and CHS are good proxies for three of the four regions, and poor for the fourth.**

| WBBC region | Closest 1000 Genomes population | FST |
|---|---|---|
| North (n=224) | CHB | 0.00024 |
| Central (n=50) | CHB | 0.00024 |
| South (n=4,035) | CHS | 0.00018 |
| Lingnan (n=63) | CHS | 0.00102 |

Lingnan Han, which is Guangdong, Guangxi and Hainan, sits four to six times further from its
best match than the other three regions do from theirs. That is the gap in the reference data.

**The coverage gap is in rare variants, not common ones.** Of WBBC chr20 sites above 5%
frequency, 99.2% are already in the 1000 Genomes call set. Below 0.1%, 89% are not — though
most of that is arithmetic rather than biology, since 504 East Asian samples cannot observe
a variant that appears in half a chromosome out of a thousand.

## Output

Figures land in `figures/`. Everything else is written to `~/popgen_data/work/`, which stays
out of the repo. Each PLINK2 call records the command that produced its output in a `.cmd`
file and reruns when the command changes, so a leftover file from a different variant set
cannot quietly be read as a current result. That one bit me during development, which is
why it is there.

## Limitations

The notebook has a section on this, which is the honest version. The short form: one
chromosome, no per-sample WBBC data, WBBC regional sample sizes from 4,000 down to about 60,
two different calling pipelines being compared, and ADMIXTURE swapped for fastmixture
because the published ADMIXTURE binary segfaults on WSL2 kernels that have the vsyscall page
turned off.

## References

1. Cong P-K, et al. Genomic analyses of 10,376 individuals in the Westlake BioBank for
   Chinese (WBBC) pilot project. *Nat Commun* 2022;13:2939.
   [doi:10.1038/s41467-022-30526-x](https://doi.org/10.1038/s41467-022-30526-x)
2. Byrska-Bishop M, et al. High-coverage whole-genome sequencing of the expanded 1000
   Genomes Project cohort including 602 trios. *Cell* 2022;185:3426-3440.
   [doi:10.1016/j.cell.2022.08.004](https://doi.org/10.1016/j.cell.2022.08.004)
3. Bhatia G, Patterson N, Sankararaman S, Price AL. Estimating and interpreting FST: the
   impact of rare variants. *Genome Res* 2013;23:1514-1521.
   [doi:10.1101/gr.154831.113](https://doi.org/10.1101/gr.154831.113)
4. Santander CG, Refoyo Martinez A, Meisner J. Faster inference of ancestry proportions.
   *Peer Community Journal* 2025;5:e23.
   [doi:10.24072/pcjournal.503](https://doi.org/10.24072/pcjournal.503)
