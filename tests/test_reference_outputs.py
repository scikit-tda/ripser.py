"""
Regression test against reference outputs saved from a known-good build.

``tests/data/reference_outputs.npz`` holds, for each case, the input data, the
arguments to call with, and the expected diagrams, cocycles, and ``num_edges``.
A case can reuse another case's input (``"input"`` in its meta). It is created
by ``python -m tests.generate_reference_outputs``. Only regenerate it when an
output change is intended and has been checked.

Inputs are stored as float32 distance matrices (since this is the precision the C++ core
works in), so results don't depend on platform-specific distance computations.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import pytest
from scipy import sparse
from scipy.spatial.distance import squareform

from ripser import lower_star_img, ripser

REFERENCE_FILE = Path(__file__).parent / "data" / "reference_outputs.npz"

# How a case's input is stored: a condensed distance matrix (with an optional
# diagonal of vertex births), a COO sparse distance matrix, or an image.


def build_input(
    data: Mapping[str, np.ndarray], name: str, kind: str
) -> np.ndarray | sparse.coo_matrix:
    """Rebuild a case's input from the arrays stored in the reference file."""
    if kind == "dm":
        D = squareform(data[f"{name}/condensed"].astype(np.float64))
        if f"{name}/diag" in data:
            np.fill_diagonal(D, data[f"{name}/diag"].astype(np.float64))
        return D
    if kind == "sparse":
        n = int(data[f"{name}/n"])
        return sparse.coo_matrix(
            (
                data[f"{name}/data"].astype(np.float64),
                (data[f"{name}/row"], data[f"{name}/col"]),
            ),
            shape=(n, n),
        )
    if kind == "img":
        return data[f"{name}/img"].astype(np.float64)
    raise ValueError(f"unknown case kind {kind!r}")


def run_case(
    X: np.ndarray | sparse.coo_matrix, kind: str, kwargs: dict[str, Any]
) -> dict[str, np.ndarray]:
    """Run ripser.py on one case and return its results in canonical form."""
    if kind == "img":
        return {"dgm0": np.asarray(lower_star_img(X), dtype=np.float64)}

    res = ripser(X, distance_matrix=True, **kwargs)
    out = {"num_edges": np.array(res["num_edges"])}
    for dim, dgm in enumerate(res["dgms"]):
        cocycles = res["cocycles"][dim] if kwargs.get("do_cocycles") else []
        dgm, cocycles = canonicalize(np.asarray(dgm, dtype=np.float64), cocycles)
        out[f"dgm{dim}"] = dgm
        if kwargs.get("do_cocycles") and dim > 0:
            lengths = [len(c) for c in cocycles]
            out[f"cocycles{dim}/offsets"] = np.cumsum([0] + lengths)
            out[f"cocycles{dim}/data"] = (
                np.concatenate(cocycles)
                if cocycles
                else np.zeros((0, dim + 2), dtype=np.int64)
            )
    return out


def canonicalize(
    dgm: np.ndarray, cocycles: list[np.ndarray]
) -> tuple[np.ndarray, list[np.ndarray]]:
    """
    Put a diagram (and its parallel list of cocycles, if any) in a canonical
    order, so a change in output order doesn't make the comparison fail.

    Each cocycle's rows are sorted. Diagram points are then sorted by
    (birth, death, cocycle), keeping every cocycle paired with its PD point.
    """
    if len(cocycles) == 0:
        return dgm[np.lexsort((dgm[:, 1], dgm[:, 0]))], []

    assert len(cocycles) == len(dgm), "cocycles should parallel the diagram"
    sorted_cocycles = [c[np.lexsort(c.T[::-1])] for c in cocycles]
    order = sorted(
        range(len(dgm)),
        key=lambda j: (dgm[j, 0], dgm[j, 1], sorted_cocycles[j].tobytes()),
    )
    return dgm[order], [sorted_cocycles[j] for j in order]


def load_cases():
    if not REFERENCE_FILE.exists():
        return []
    with np.load(REFERENCE_FILE) as data:
        return [
            (name, json.loads(str(data[f"{name}/meta"])))
            for name in json.loads(str(data["case_names"]))
        ]


@pytest.mark.parametrize("name,meta", load_cases())
def test_matches_reference(name: str, meta: dict[str, Any]) -> None:
    with np.load(REFERENCE_FILE) as data:
        X = build_input(data, meta.get("input", name), meta["kind"])
        expected = {
            key[len(f"{name}/expected/") :]: data[key]
            for key in data.files
            if key.startswith(f"{name}/expected/")
        }

    actual = run_case(X, meta["kind"], meta["kwargs"])

    assert sorted(actual) == sorted(expected), "different set of outputs"
    for key in sorted(expected):
        if key.startswith("dgm"):
            # Diagram values are input distances passed through float32, so
            # they should match exactly; the tolerance only absorbs
            # float32 -> float64 round-tripping.
            np.testing.assert_allclose(
                actual[key], expected[key], rtol=1e-7, err_msg=f"{name}: {key}"
            )
        else:
            np.testing.assert_array_equal(
                actual[key], expected[key], err_msg=f"{name}: {key}"
            )


def test_reference_file_exists() -> None:
    assert REFERENCE_FILE.exists(), (
        f"{REFERENCE_FILE} is missing; run `python -m tests.generate_reference_outputs`"
    )
