"""
Generate reference data in ``tests/data/reference_outputs.npz`` for ``test_reference_outputs.py``.

To run this script, run from the repository root:

    python -m tests.generate_reference_outputs

This records the current build's outputs as the expected ones, so only run it
on a build whose output you trust, or when an output change is intended and
has been checked.
"""

import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.spatial.distance import pdist

from tests.test_reference_outputs import REFERENCE_FILE, build_input, run_case


def noisy_circle(rng, n, noise=0.1):
    t = rng.uniform(0, 2 * np.pi, n)
    return np.c_[np.cos(t), np.sin(t)] + noise * rng.standard_normal((n, 2))


def torus(rng, n, R=2.0, r=1.0):
    u, v = rng.uniform(0, 2 * np.pi, (2, n))
    return np.c_[
        (R + r * np.cos(v)) * np.cos(u), (R + r * np.sin(v)) * np.sin(u), r * np.sin(v)
    ]


def dm_case(points, metric="euclidean", diag=None, **kwargs):
    arrays = {"condensed": pdist(X=points, metric=metric).astype(np.float32)}
    if diag is not None:
        arrays["diag"] = np.asarray(diag, dtype=np.float32)
    return "dm", arrays, kwargs


def make_cases():
    rng = np.random.default_rng(20261203)
    cases = {}

    circle = noisy_circle(rng, 80)
    cases["circle_cocycles"] = dm_case(circle, maxdim=1, do_cocycles=True)
    # Same input as circle_cocycles, stored once.
    cases["circle_coeff3_cocycles"] = (
        "dm",
        "circle_cocycles",
        {"maxdim": 1, "coeff": 3, "do_cocycles": True},
    )

    cases["torus_h2_cocycles"] = dm_case(torus(rng, 80), maxdim=2, do_cocycles=True)

    cases["random_thresh_h2"] = dm_case(rng.uniform(size=(60, 3)), maxdim=2, thresh=0.5)

    grid = np.stack(np.meshgrid(*[np.arange(k) for k in (4, 4, 3)]), -1)
    cases["grid_ties_h2_cocycles"] = dm_case(
        grid.reshape(-1, 3), maxdim=2, do_cocycles=True
    )

    cases["manhattan_coeff5"] = dm_case(
        rng.uniform(size=(50, 4)), metric="cityblock", maxdim=1, coeff=5
    )

    # Vertex births (nonzero diagonal): an edge can't appear before its
    # endpoints. A nonzero diagonal takes the sparse code path in C++.
    pts = rng.uniform(size=(40, 2))
    births = rng.uniform(0, 0.3, 40).astype(np.float32)
    kind, arrays, kwargs = dm_case(pts, diag=births, maxdim=1)
    i, j = np.triu_indices(40, 1)
    arrays["condensed"] = np.maximum(
        arrays["condensed"], np.maximum(births[i], births[j])
    )
    cases["vertex_births"] = (kind, arrays, kwargs)

    cases["n_perm_cocycles"] = dm_case(
        noisy_circle(rng, 100), maxdim=1, n_perm=30, do_cocycles=True
    )

    # Sparse distance matrix: a random point cloud, keeping edges <= 0.35.
    pts = rng.uniform(size=(70, 2))
    D = sparse.triu(
        sparse.csr_matrix(
            np.where(
                (d := np.linalg.norm(pts[:, None] - pts[None], axis=-1)) <= 0.35, d, 0
            )
        ),
        k=1,
    ).tocoo()
    cases["sparse_cocycles"] = (
        "sparse",
        {
            "row": D.row.astype(np.int32),
            "col": D.col.astype(np.int32),
            "data": D.data.astype(np.float32),
            "n": np.array(70),
        },
        {"maxdim": 1, "do_cocycles": True},
    )

    # Lower-star filtration on a smooth random image.
    y, x = np.mgrid[0:20, 0:30]
    img = sum(
        rng.uniform(0.5, 1)
        * np.sin(rng.uniform(0.1, 0.6) * x + rng.uniform(0, 6))
        * np.cos(rng.uniform(0.1, 0.6) * y + rng.uniform(0, 6))
        for _ in range(4)
    )
    cases["lower_star_img"] = ("img", {"img": img.astype(np.float32)}, {})

    return cases


def main():
    out = {}
    cases = make_cases()
    for name, (kind, arrays, kwargs) in cases.items():
        meta = {"kind": kind, "kwargs": kwargs}
        if isinstance(arrays, str):
            meta["input"] = input_name = arrays
        else:
            input_name = name
            for key, value in arrays.items():
                out[f"{name}/{key}"] = value
        out[f"{name}/meta"] = np.array(json.dumps(meta))
        # Run on the input exactly as the test will rebuild it.
        X = build_input(out, input_name, kind)
        for key, value in run_case(X, kind, kwargs).items():
            out[f"{name}/expected/{key}"] = value
    out["case_names"] = np.array(json.dumps(list(cases)))

    REFERENCE_FILE.parent.mkdir(exist_ok=True)
    np.savez_compressed(REFERENCE_FILE, **out)
    size_kb = Path(REFERENCE_FILE).stat().st_size / 1024
    print(f"Wrote {len(cases)} cases to {REFERENCE_FILE} ({size_kb:.0f} KB)")


if __name__ == "__main__":
    main()
