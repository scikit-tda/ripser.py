# Upstream provenance of `ripser.cpp`

`ripser.cpp` is a maintained fork of the C++ code from
[Ripser/ripser](https://github.com/Ripser/ripser) by Uli Bauer (MIT license).

## Synced upstream commit

|                 |                                                                           |
| --------------- | ------------------------------------------------------------------------- |
| Upstream commit | [`286d369`](https://github.com/Ripser/ripser/commit/286d369) (2020-01-27) |
| Synced in       | ripser.py 0.6.0 (commit `0f81316`)                                        |

Upstream changes cherry-picked since then:

- Skip simplex assembly in the top dimension: upstream
  [`b330e04`](https://github.com/Ripser/ripser/commit/b330e04), ripser.py
  `f831bce` (0.6.2).

Update the table above whenever `ripser.cpp` is synced with a newer upstream
commit, and record the new commit in `CHANGELOG.md`.

## Local modifications

1. **No command-line program.** There is no `main()` or file reading. The entry
   points `rips_dm` and `rips_dm_sparse` return a `ripserResults` struct
   (`births_and_deaths_by_dim`, `cocycles_by_dim`, `num_edges`).
   Also, `pyRips.pxd`
   declares them for `pyRipser.pyx`. `ripser.h` declares a plain C
   interface (`c_rips_dm`, `c_rips_dm_sparse`). Upstream prints intervals to
   stdout instead.
2. **Representative cocycles** (`compute_cocycles`, the `do_cocycles` flag).
3. **Vertex births / lower-star filtrations** (`get_vertex_birth`, used for
   0-dimensional pairs) from a sparse distance matrix's diagonal.
4. **Sparse input in coordinate (COO) form**
   (`sparse_distance_matrix(int* I, int* J, value_t* V, ...)`).
5. **Enclosing radius** used as the threshold when it is infinite.
6. **Windows / MSVC fixes** (struct packing, `1L` handling, extra includes).
7. **Optional robinhood hash map** (`USE_ROBINHOOD_HASHMAP`, using
   `robin_hood::hash`), enabled when a `robinhood/` checkout is present at
   build time.
8. **Reformatted.** The whole file was reformatted, so plain diffs against
   upstream are mostly noise. Run both through the same clang-format style
   before comparing or merging.

## Checking a sync

`tests/test_reference_outputs.py` compares diagrams, cocycles and `num_edges`
against outputs saved from a known-good build
(`tests/data/reference_outputs.npz`). If a sync intentionally changes outputs,
check the differences, then regenerate with
`python -m tests.generate_reference_outputs`.
