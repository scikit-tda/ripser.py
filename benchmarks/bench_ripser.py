"""
Timing benchmarks for ripser.py, using pytest-benchmark.

These tests time whichever ``ripser`` is installed, so rebuild first if you're going
to swap robinhood/unordered_dense/std. This file is
not named ``test_*.py``, so ``pytest`` run doesn't collect it. To
run it, pass the path explicitly:

    pytest benchmarks/bench_ripser.py

See ``benchmarks/README.md`` for comparing builds.
"""

import functools

import numpy as np
import pytest
from scipy import sparse
from scipy.spatial.distance import pdist, squareform

pytest.importorskip("pytest_benchmark")

from ripser import ripser  # noqa: E402


def torus(rng, n, R=2.0, r=1.0):
    u, v = rng.uniform(0, 2 * np.pi, (2, n))
    return np.c_[
        (R + r * np.cos(v)) * np.cos(u), (R + r * np.cos(v)) * np.sin(u), r * np.sin(v)
    ]


def sparse_dm(pts, t):
    D = squareform(pdist(pts))
    D[D > t] = 0
    return sparse.coo_matrix(np.triu(D, 1))


@functools.cache
def inputs():
    """
    Build every input once. The draw order and seeds match the original
    timing scripts, so the inputs are identical to theirs.
    """
    rng = np.random.default_rng(0)
    T500 = squareform(pdist(torus(rng, 500)))
    X = {
        "torus_n500": T500,
        "random3d_n250": squareform(pdist(rng.uniform(size=(250, 3)))),
        "sparse_n5000": sparse_dm(rng.uniform(size=(5000, 2)), 0.06),
        "torus_n120": squareform(pdist(torus(rng, 120))),
    }
    rng = np.random.default_rng(1)
    X["random3d_n400"] = squareform(pdist(rng.uniform(size=(400, 3))))
    X["random4d_n100"] = squareform(pdist(rng.uniform(size=(100, 4))))
    return X


# (case id, input, ripser kwargs). Cases with "big" in the id take seconds
# per round; skip them with -k "not big".
CASES = [
    ("random3d_n250_maxdim2", "random3d_n250", {"maxdim": 2}),
    ("torus_n500_maxdim1", "torus_n500", {"maxdim": 1}),
    ("torus_n500_maxdim1_cocycles", "torus_n500", {"maxdim": 1, "do_cocycles": True}),
    ("sparse_n5000_maxdim1", "sparse_n5000", {"maxdim": 1}),
    ("torus_n120_maxdim3_thresh", "torus_n120", {"maxdim": 3, "thresh": 2.0}),
    ("big_random3d_n400_maxdim2", "random3d_n400", {"maxdim": 2}),
    ("big_random4d_n100_maxdim3", "random4d_n100", {"maxdim": 3}),
]


@pytest.mark.parametrize(
    "input_name,kwargs", [c[1:] for c in CASES], ids=[c[0] for c in CASES]
)
def test_ripser(benchmark, input_name, kwargs):
    X = inputs()[input_name]
    benchmark.extra_info.update(input=input_name, **kwargs)
    benchmark(ripser, X, distance_matrix=True, **kwargs)
