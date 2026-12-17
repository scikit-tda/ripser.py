"""
Tests for calling ripser from several threads, for releasing the GIL during the
C++ computation, for free-threaded Python, and for turning C++ exceptions into
Python exceptions.
"""

import os
import subprocess
import sys
import sysconfig
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from scipy import sparse
from scipy.spatial.distance import pdist, squareform

from ripser import ripser


def _cases():
    """(name, input, kwargs) for a mix of input types and options."""
    rng = np.random.default_rng(0)
    cloud = rng.uniform(size=(120, 3))
    D = squareform(pdist(rng.uniform(size=(100, 2))))
    D_sparse = sparse.coo_matrix(np.triu(np.where(D <= 0.3, D, 0), 1))
    return [
        ("cloud", cloud, {"maxdim": 2}),
        (
            "cloud_cocycles_coeff3",
            cloud,
            {"maxdim": 1, "coeff": 3, "do_cocycles": True},
        ),
        ("dense_thresh", D, {"distance_matrix": True, "thresh": 0.4}),
        ("sparse", D_sparse, {"distance_matrix": True, "do_cocycles": True}),
    ]


def _assert_same(a, b):
    assert a["num_edges"] == b["num_edges"]
    for x, y in zip(a["dgms"], b["dgms"]):
        np.testing.assert_array_equal(x, y)
    for cx, cy in zip(a["cocycles"], b["cocycles"]):
        assert len(cx) == len(cy)
        for x, y in zip(cx, cy):
            np.testing.assert_array_equal(x, y)


class TestThreads:
    def test_threads_match_sequential(self):
        """
        Test every case several times, interleaved, so hopefull different inputs and
        options run at the same time.
        """
        cases = _cases()
        expected = [ripser(X, **kw) for _, X, kw in cases]
        jobs = [i for _ in range(4) for i in range(len(cases))]
        with ThreadPoolExecutor(max_workers=4) as ex:
            results = list(ex.map(lambda i: ripser(cases[i][1], **cases[i][2]), jobs))
        for i, res in zip(jobs, results):
            _assert_same(res, expected[i])

    def test_gil_released_during_computation(self):
        """
        While the C++ computation runs in a worker thread, the main thread
        should keep running Python code. If the GIL were held for the
        whole computation, the main thread would stall for about as long
        as the computation takes.
        """
        X = squareform(pdist(np.random.default_rng(1).uniform(size=(300, 3))))
        ripser(X, distance_matrix=True, maxdim=2)  # warm up

        worker = threading.Thread(
            target=ripser, args=(X,), kwargs={"distance_matrix": True, "maxdim": 2}
        )
        start = last = time.perf_counter()
        stalled = 0.0
        worker.start()
        while worker.is_alive():
            now = time.perf_counter()
            # Gaps of a few ms are normal: with the GIL, the main thread waits
            # up to the 5 ms switch interval while the worker runs Python code.
            if now - last > 0.02:
                stalled += now - last
            last = now
        total = time.perf_counter() - start

        assert total > 0.1, "input too small to tell"
        assert stalled < 0.5 * total, (
            f"main thread stalled for {stalled:.3f}s of {total:.3f}s; "
            "is the GIL held during the C++ computation?"
        )


@pytest.mark.skipif(
    not sysconfig.get_config_var("Py_GIL_DISABLED"),
    reason="needs a free-threaded Python build",
)
def test_import_keeps_gil_disabled():
    """
    In this test, other imports could have enabled the GIL already so check
    in a fresh interpreter. Also, drop PYTHON_GIL so the default applies.
    """
    env = {k: v for k, v in os.environ.items() if k != "PYTHON_GIL"}
    out = subprocess.run(
        [
            sys.executable,
            "-W",
            "error::RuntimeWarning",
            "-c",
            "import sys, ripser; print(sys._is_gil_enabled())",
        ],
        capture_output=True,
        text=True,
        env=env,
    )
    assert out.returncode == 0 and out.stdout.strip() == "False", out.stderr


class TestCppExceptions:
    """
    A too-large maxdim overflows the simplex indices. The C++ code throws
    std::overflow_error, which used to abort the whole process. Its unclear if this will really
    raise a `MemoryError` in python, but as long as something is raised rather than bomb, thats fine.
    """

    def test_overflow_dense(self):
        X = np.random.default_rng(0).uniform(size=(200, 3))
        with pytest.raises(OverflowError, match="larger than maximum index"):
            ripser(X, maxdim=10)

    def test_overflow_sparse(self):
        D = squareform(pdist(np.random.default_rng(0).uniform(size=(200, 3))))
        D_sparse = sparse.coo_matrix(np.triu(D, 1))
        with pytest.raises(OverflowError, match="larger than maximum index"):
            ripser(D_sparse, distance_matrix=True, maxdim=10)
