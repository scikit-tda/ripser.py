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

    def test_gil_released_during_computation(self, monkeypatch):
        """
        While a worker thread is inside the C++ computation, the main thread
        should be able to run Python code.

        This doesn't measure time, which made earlier versions flaky on busy CI
        runners. A huge switch interval stops Python from ever taking the GIL
        away from a thread, so the GIL only changes hands when its holder
        releases it. The C++ call is wrapped to record when the worker enters
        and leaves it. The main thread needs the GIL to get past start(): if
        the C++ call releases it, the main thread continues while the worker
        is still inside, and if not, only after the worker has left.

        On free-threaded builds there is no GIL, so this passes trivially.
        """
        module = sys.modules["ripser.ripser"]
        cpp_call = module.DRFDM
        entered, left = threading.Event(), threading.Event()

        def wrapped(*args, **kwargs):
            entered.set()
            try:
                return cpp_call(*args, **kwargs)
            finally:
                left.set()

        monkeypatch.setattr(module, "DRFDM", wrapped)
        # Long enough (about 0.4 s) that the OS will schedule the main thread
        # at some point during the call, even on a busy machine.
        X = squareform(pdist(np.random.default_rng(1).uniform(size=(300, 3))))
        worker = threading.Thread(
            target=ripser, args=(X,), kwargs={"distance_matrix": True, "maxdim": 2}
        )

        interval = sys.getswitchinterval()
        sys.setswitchinterval(1000)
        try:
            worker.start()
            assert entered.wait(timeout=60)
            main_ran_during_call = not left.is_set()
            worker.join()
        finally:
            sys.setswitchinterval(interval)

        assert main_ran_during_call, (
            "the main thread could only run after the C++ computation "
            "finished; is the GIL held during it?"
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
