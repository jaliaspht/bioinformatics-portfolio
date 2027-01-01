"""Hudson FST between two populations from allele frequencies alone.

PLINK2 computes FST from genotypes. WBBC only publishes per-site allele
frequencies and allele numbers, so its four Han regions need an estimator that
takes AF and AN. This module is that estimator, and the notebook checks it
against PLINK2 on the 1000 Genomes populations, where both can run.
"""
import numpy as np


def hudson_fst(p1, n1, p2, n2, pos, block_bp=2_000_000):
    """Return (FST, jackknife SE, number of sites used).

    p1, p2  alternate allele frequency per site
    n1, n2  number of alleles the frequency was computed from (AN)
    pos     base-pair position per site, for the jackknife blocks

    Hudson's estimator as a ratio of averages, which Bhatia et al. 2013 show is
    the one that stays unbiased when the two sample sizes differ. That matters
    here: WBBC South has about 4,000 samples and Lingnan about 60.
    """
    p1, n1, p2, n2, pos = (np.asarray(a, dtype=float) for a in (p1, n1, p2, n2, pos))
    # the -p(1-p)/(n-1) terms remove the upward bias that sampling noise alone
    # would put into (p1 - p2)^2
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)

    ok = np.isfinite(num) & np.isfinite(den) & (den > 0)
    if ok.sum() < 2:
        raise ValueError("fewer than 2 usable sites")
    num, den = num[ok], den[ok]
    block = (pos[ok] // block_bp).astype(int)

    # sum within blocks, then drop blocks one at a time
    block_num = np.bincount(block, num)
    block_den = np.bincount(block, den)
    sites = np.bincount(block)
    keep = sites > 0
    block_num, block_den, sites = block_num[keep], block_den[keep], sites[keep]

    est = block_num.sum() / block_den.sum()
    loo = (block_num.sum() - block_num) / (block_den.sum() - block_den)

    # Blocks hold unequal numbers of sites, so this is the weighted jackknife of
    # Busing et al. 1999 rather than the plain delete-one version.
    n_blocks = len(sites)
    h = sites.sum() / sites
    theta = n_blocks * est - ((1 - sites / sites.sum()) * loo).sum()
    pseudo = h * est - (h - 1) * loo
    se = np.sqrt(((pseudo - theta) ** 2 / (h - 1)).sum() / n_blocks)
    return est, se, int(ok.sum())
