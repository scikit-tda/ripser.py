# Benchmarks

Timing benchmarks for ripser.py, using
[pytest-benchmark](https://pytest-benchmark.readthedocs.io). They time
whichever `ripser` is installed, so rebuild after changing the C++ or Cython
code.

    uv pip install -e ".[benchmarking]"
    pytest benchmarks/bench_ripser.py

The file isn't named `test_*.py`, so `pytest` (and CI) skips it.
Pass the path explicitly like above. A full run takes about a minute. Add
`-k "not big"` to skip the two slowest cases.

The inputs come from fixed seeds in the benchmark code for reproducibility.

## Build with robinhood

The PyPI wheels are built with the
[robinhood](https://github.com/martinus/robin-hood-hashing) hash map, which
makes ripser.py about 20% faster. Benchmark the same way:

    git clone --depth 1 https://github.com/martinus/robin-hood-hashing robinhood
    uv pip install -e ".[benchmarking]" --reinstall-package ripser --no-cache

`--no-cache` matters. uv doesn't know about the `robinhood/` folder, so
without it uv can silently reuse an earlier build that doesn't have
robinhood. To check which one you have:

    nm -C src/pyRipser*.so | grep -c robin_hood    # 0 means no robinhood

## Comparing two builds

Results are only comparable when they come from the same machine in the same
session, with the same robinhood setting. Save a run on each build, then
compare:

    # on the baseline build
    pytest benchmarks/bench_ripser.py --benchmark-save=baseline

    # rebuild with your change, then
    pytest benchmarks/bench_ripser.py --benchmark-save=change --benchmark-compare

`--benchmark-compare` with no value compares against the latest saved run.
Pass a run number (`--benchmark-compare=0001`) to pick a different one. Saved
runs go in `.benchmarks/` (git-ignored). To compare saved runs again later:

    pytest-benchmark compare 0001 0002 --columns=min,median,stddev

### Against a release

The quick way is to install the PyPI wheel in a second venv and run from the
repository root. The `ripser` package lives under `src/`, so the installed
release is the one imported:

    uv venv /tmp/ripser-release
    VIRTUAL_ENV=/tmp/ripser-release uv pip install ripser==0.6.15 pytest-benchmark
    /tmp/ripser-release/bin/pytest benchmarks/bench_ripser.py --benchmark-compare

Compared with a local robinhood build, the wheel is within a few percent. The
rest comes from the compiler: CI builds with GCC 14 in a manylinux image, and
a local build uses your system compiler and its defaults. Don't use
`--no-binary ripser`. The sdist doesn't include robinhood, so building from
it is about 20% slower.

For a precise comparison, build the release from its tag with the same
compiler and robinhood:

    git worktree add /tmp/ripser-0.6.15 v0.6.15
    cp -r robinhood /tmp/ripser-0.6.15/
    VIRTUAL_ENV=/tmp/ripser-release uv pip install --no-cache /tmp/ripser-0.6.15
    git worktree remove --force /tmp/ripser-0.6.15

Check the release build with `nm -C` on the `pyRipser*.so` in the venv's
`site-packages/`, and print `ripser.__file__` in each venv to confirm
which build is imported.

## Results from the upstream sync

These results compare `upstream-sync` at 491ffa4 and
0.6.15 built from its tag. Both used robinhood, GCC 15.2,
CPython 3.13 and ran back to back on an AMD Threadripper 3960X (`schedutil`
governor, boost on). Output is identical to 0.6.15; only time and memory
change.

| Case                          | 0.6.15    | Sync      | Change |
| ----------------------------- | --------- | --------- | ------ |
| `random3d_n250_maxdim2`       | 836.3 ms  | 412.0 ms  | −50.7% |
| `torus_n500_maxdim1`          | 188.4 ms  | 159.2 ms  | −15.5% |
| `torus_n500_maxdim1_cocycles` | 185.3 ms  | 161.1 ms  | −13.0% |
| `sparse_n5000_maxdim1`        | 178.1 ms  | 180.4 ms  | +1.3%  |
| `torus_n120_maxdim3_thresh`   | 32.0 ms   | 49.4 ms   | +54.7% |
| `big_random3d_n400_maxdim2`   | 3999.4 ms | 1708.6 ms | −57.3% |
| `big_random4d_n100_maxdim3`   | 444.6 ms  | 281.8 ms  | −36.6% |

Below are results from larger inputs, each run in a fresh process, alternating builds. Time is the
min of 3 calls. Memory is the growth in peak RSS (`ru_maxrss`) during the
first call. COO inputs come from `cKDTree.sparse_distance_matrix` on uniform
points in the unit square (upper triangle only).

| Case                                            | 0.6.15  | Sync    | Change | 0.6.15 memory | Sync memory |
| ----------------------------------------------- | ------- | ------- | ------ | ------------- | ----------- |
| COO, n=20000, r=0.03, maxdim 1                  | 1036 ms | 971 ms  | −6%    | 62 MB         | 29 MB       |
| COO, n=20000, r=0.03, maxdim 2                  | 7168 ms | 6612 ms | −8%    | 419 MB        | 29 MB       |
| COO, n=50000, r=0.02, maxdim 1                  | 3811 ms | 3953 ms | +4%    | 149 MB        | 89 MB       |
| Dense, 400 points in 3D, maxdim 2               | 3276 ms | 1477 ms | −55%   | 312 MB        | 4 MB        |
| Dense, 400 points in 3D, `thresh=0.4`, maxdim 2 | 129 ms  | 140 ms  | +9%    | 16 MB         | 4 MB        |

In summary:

- **Dense input, no `thresh`:** 13–57% faster, and memory growth drops from
  hundreds of MB to a few MB.
- **Explicit `thresh`:** slower (+9% to +55%), with about 4× less memory.
- **Sparse/COO input:** about the same speed (−8% to +4%; reruns in the other
  order varied by ±4%), with 1.7–15× less memory.

On a laptop, sparse/COO input was 20–60% slower, so speed for sparse
input depends on the machine. The memory savings was valid on both.

### Step 3

Step 3 (faster vertex enumeration and the k-major binomial table) against
0.6.15 built from its tag, both with robinhood, GCC 15, back to back on one
machine (min time):

| Case                          | 0.6.15    | Step 3    | Change |
| ----------------------------- | --------- | --------- | ------ |
| `random3d_n250_maxdim2`       | 730.4 ms  | 705.0 ms  | −3.5%  |
| `torus_n500_maxdim1`          | 181.9 ms  | 176.3 ms  | −3.1%  |
| `torus_n500_maxdim1_cocycles` | 184.4 ms  | 174.7 ms  | −5.3%  |
| `sparse_n5000_maxdim1`        | 170.2 ms  | 148.6 ms  | −12.7% |
| `torus_n120_maxdim3_thresh`   | 31.8 ms   | 29.5 ms   | −7.1%  |
| `big_random3d_n400_maxdim2`   | 3277.5 ms | 3068.7 ms | −6.4%  |
| `big_random4d_n100_maxdim3`   | 408.4 ms  | 389.4 ms  | −4.6%  |

Earlier runs, from the standalone scripts on the same inputs, built
without robinhood. Min of 7 runs (min of 3 for the `big_` cases):

| Case                          | Before step 3 | Vertex enumeration | + binomial table |
| ----------------------------- | ------------- | ------------------ | ---------------- |
| `random3d_n250_maxdim2`       | 0.951 s       | 0.937 s            | 0.938 s          |
| `torus_n500_maxdim1`          | 0.192 s       | 0.182 s            | 0.182 s          |
| `torus_n500_maxdim1_cocycles` | 0.194 s       | 0.183 s            | 0.183 s          |
| `sparse_n5000_maxdim1`        | 0.182 s       | 0.166 s            | 0.165 s          |
| `torus_n120_maxdim3_thresh`   | 0.036 s       | 0.033 s            | 0.033 s          |
| `big_random3d_n400_maxdim2`   |               | 4.41 s             | 4.41 s           |
| `big_random4d_n100_maxdim3`   |               | 0.50 s             | 0.50 s           |
