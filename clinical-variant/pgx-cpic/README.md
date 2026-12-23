# Pharmacogenomics report from a VCF (planned)

The next pipeline in this portfolio. It will take a germline VCF, call star alleles for the
CPIC pharmacogenes, translate diplotypes into phenotypes and write a per-sample PDF with the
matching CPIC drug recommendations.

Nothing runs yet. The plan is to build on PharmCAT for allele matching and spend the effort on
the parts that usually go wrong with VCF input: positions that were never genotyped being read
as reference, CYP2D6 and HLA calls that a VCF can't provide, and unphased samples with more than
one possible diplotype. Validation will be against the GeT-RM consensus genotypes for 1000
Genomes samples.
