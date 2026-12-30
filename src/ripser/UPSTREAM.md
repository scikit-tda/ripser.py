# Upstream provenance of `ripser.cpp`

`ripser.cpp` is a maintained fork of the C++ code from
[Ripser/ripser](https://github.com/Ripser/ripser) by Uli Bauer (MIT license).

## Synced upstream commit

|                 |                                                                           |
| --------------- | ------------------------------------------------------------------------- |
| Upstream commit | [`01add51`](https://github.com/Ripser/ripser/commit/01add51) (2023-06-19) |
| Synced in       | PRs #246 and #249, first released in v0.7.0                               |

This brings in everything up to upstream v1.2 and later, including zero-apparent
pairs, resettable coboundary enumerators and the transposed binomial table.
Upstream has had no commits since `01add51`. The exceptions are listed under
"Upstream changes not taken" below.

Update the table above whenever `ripser.cpp` is synced with a newer upstream
commit, and record the new commit in `CHANGELOG.md`.

Previous sync: upstream
[`286d369`](https://github.com/Ripser/ripser/commit/286d369) (2020-01-27), in
ripser.py 0.6.0 (commit `0f81316`). The top-dimension skip from upstream
[`b330e04`](https://github.com/Ripser/ripser/commit/b330e04) was cherry-picked
in `f831bce` (0.6.2), but never took effect until it was fixed during this sync.

## Upstream changes not taken

- [`6eab66e`](https://github.com/Ripser/ripser/commit/6eab66e), upstream's removal of struct
  packing. We still pack
  `entry_t` with the `PACK` macro, which is the same as upstream's
  [`2532afd`](https://github.com/Ripser/ripser/commit/2532afd). There might be issues with
  Windows wheels here.
- The `dim_max > 0` guard on `reverse` in [`b330e04`](https://github.com/Ripser/ripser/commit/b330e04).
  It only matters if `maxdim=0`.
- Two style refactors in a comparator split
  ([`fd53851`](https://github.com/Ripser/ripser/commit/fd53851)) and the
  `hash_map`/`hash` aliases
  ([`9b7f0a3`](https://github.com/Ripser/ripser/commit/9b7f0a3)). We keep our
  own `hash_map` class and always use `std::hash` (local modification 7).
- Command-line-only changes like `473e510`,
  `5d41b60`, `a76214f`, `cc57969`, `f9e2039`. See local modification 1.

## Local modifications

Hopefully this helps the next person as we try to keep track of modifications we make to ripser.

1. There is no CLI, `main()`, or file reading. The entry
   points `rips_dm` and `rips_dm_sparse` return a `ripserResults` struct
   (`births_and_deaths_by_dim`, `cocycles_by_dim`, `num_edges`).
   Also, `pyRips.pxd`
   declares them for `pyRipser.pyx`. `ripser.h` declares a plain C
   interface (`c_rips_dm`, `c_rips_dm_sparse`). Upstream prints intervals to
   stdout instead.
2. We have representative cocycles (`compute_cocycles`, the `do_cocycles` flag).
   Apparent pairs don't change them since an apparent column already reduces
   directly to its pivot, so the reference test's cocycles match exactly.
3. Vertex births and lower-star filtrations (`get_vertex_birth`, used for
   0-dimensional pairs) from a sparse distance matrix's diagonal.
4. Sparse input in coordinate (COO) form
   (`sparse_distance_matrix(int* I, int* J, value_t* V, ...)`).
5. Enclosing radius used as the threshold when it is infinite. As in
   upstream's `main()` since
   [`1c0959d`](https://github.com/Ripser/ripser/commit/1c0959d), `rips_dm`
   then keeps the dense matrix, whose random access makes apparent pairs much
   cheaper to find.
6. Windows / MSVC fixes (struct packing, `1L` handling, extra includes).
   The out-of-class `simplex_coboundary_enumerator` specializations name
   `ripser<compressed_lower_distance_matrix>` and
   `ripser<sparse_distance_matrix>` in full, because MSVC rejects the plain
   `ripser` that upstream uses there.
7. **No robinhood hash map.** Upstream can use robin_hood
   (`USE_ROBINHOOD_HASHMAP`); we always use `std::unordered_map` and
   `std::hash`. Since apparent pairs, the pivot map gets so few lookups that
   robinhood was worth at most 1.7% on our benchmarks, so it was removed
   (#247). Wheels up to 0.7.1 were built with it.
8. The whole file was reformatted, so plain diffs against
   upstream are mostly noise. Run both through the same clang-format style
   before comparing or merging (see "Checking a sync").
9. Upstream reuses its
   coboundary and boundary enumerators as function-local `static`s, which stay
   bound to the first `ripser` object created. That's fine for upstream's
   command-line program, but ripser.py creates a new object for every call, so
   later calls would read freed memory
   ([Ripser/ripser#55](https://github.com/Ripser/ripser/issues/55)). Ours are
   `std::unique_ptr` members, created in the constructor.
10. Upstream's
    `sparse_distance_matrix::operator()` searches for `{j, 0}`, which misses an
    entry for `j` with a negative diameter. Ours can have those, from
    lower-star filtrations of negative values.
11. `dim_max` isn't clamped to
    `n - 2`, `get_modulo` uses a mask when the modulus is 2, and
    `coefficient_t` is signed, so cocycle coefficients can be normalized to
    the range around zero.

## Checking a sync

`tests/test_reference_outputs.py` compares diagrams, cocycles and `num_edges`
against outputs saved from a known-good build
(`tests/data/reference_outputs.npz`). If a sync intentionally changes outputs,
check the differences, then regenerate with
`python -m tests.generate_reference_outputs`.

`benchmarks/` has the speed benchmarks (see `benchmarks/README.md`).

To compare with upstream, format the upstream `ripser.cpp` at the synced
commit, the one at the new commit and ours with this clang-format style. Then
diff them, or run
`git merge-file --diff3 ours.cpp base.cpp upstream.cpp`:

```yaml
BasedOnStyle: LLVM
IndentWidth: 4
BreakBeforeBraces: Linux
PointerAlignment: Left
AccessModifierOffset: -4
SpaceAfterCStyleCast: true
AlwaysBreakTemplateDeclarations: Yes
SpacesBeforeTrailingComments: 2
```
