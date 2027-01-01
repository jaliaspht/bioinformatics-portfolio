"""Check the estimator against populations whose FST is known by construction."""
import sys, pathlib
import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from popgen_fst import hudson_fst


def simulate(fst, n1, n2, n_sites=60_000, seed=0):
    """Balding-Nichols: two populations drifted from one ancestor by F.

    Allele frequencies drawn this way have expected Hudson FST equal to F, so
    the simulation gives a target to compare the estimate against.
    """
    rng = np.random.default_rng(seed)
    anc = rng.uniform(0.05, 0.95, n_sites)
    pos = np.sort(rng.integers(1, 64_000_000, n_sites))

    def drift():
        if fst == 0:
            return anc
        return rng.beta(anc * (1 - fst) / fst, (1 - anc) * (1 - fst) / fst)

    return rng.binomial(n1, drift()) / n1, rng.binomial(n2, drift()) / n2, pos


# the uneven pairs mirror WBBC: South is large, Central and Lingnan are tiny
@pytest.mark.parametrize("fst,n1,n2", [
    (0.0, 8000, 100),
    (0.0015, 8000, 450),     # the North-South Han value WBBC reports
    (0.004, 100, 126),
    (0.05, 200, 200),
])
def test_recovers_known_fst(fst, n1, n2):
    p1, p2, pos = simulate(fst, n1, n2)
    n_sites = len(pos)
    est, se, used = hudson_fst(p1, np.full(n_sites, n1), p2, np.full(n_sites, n2), pos)
    # sites that drifted to monomorphic in both populations carry no information
    # and are dropped, so "used" trails n_sites slightly at higher FST
    assert 0.99 * n_sites <= used <= n_sites
    assert abs(est - fst) < 4 * se          # within 4 jackknife standard errors
    assert abs(est - fst) < 0.1 * max(fst, 1e-4) + 1e-4


def test_unequal_sample_sizes_do_not_inflate():
    """A 100x difference in sample size must not create structure where there is none."""
    p1, p2, pos = simulate(0.0, 8000, 80, seed=3)
    est, se, _ = hudson_fst(p1, np.full(len(pos), 8000), p2, np.full(len(pos), 80), pos)
    assert abs(est) < 0.0005


def test_rejects_too_few_sites():
    with pytest.raises(ValueError):
        hudson_fst([0.5], [100], [0.5], [100], [1])
