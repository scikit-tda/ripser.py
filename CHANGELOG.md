# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Changed

- Removed the optional robinhood hash map. Builds from source, sdists and wheels now all use `std::unordered_map`. On the 0.7 code the difference is at most about 2%, and you no longer need to clone an archived repository to build ripser with the same performance as the wheels. (#247)

### Removed

- Drop win32 wheels from builds (since numpy 2.6.0 dropped them).

## [0.7.1] - 2026-12-17

### Added

- `ripser` releases the GIL while the C++ code runs, so calls in separate threads run in parallel.

### Changed

- Building from source requires Cython 3.1 or newer.
- Linux builds compile with `-fno-semantic-interposition`, so GCC can inline
  calls between functions in the C++ backend (#254, thanks @MClemot).
- Installing `ripser` no longer installs Cython. It is only needed to build
  from source.

### Fixed

- On free-threaded Python (3.14t), importing `ripser` turned the GIL back on
  for the whole process. The extension now declares free-threading support,
  and the free-threaded wheels are tested in CI.
- C++ errors aborted the Python interpreter, which killed Jupyter kernels.
  They now raise Python exceptions: `OverflowError` when simplex indices
  outgrow 56 bits (for example, a large `maxdim` for the number of points),
  and `MemoryError` when memory runs out.
- Building from the sdist failed with an old numpy, which broke the
  conda-forge builds of 0.6.16 and 0.7.0. It now ships only the Cython
  source, which is compiled against the numpy present at build time, and it
  includes the data file the reference-output tests need.

## [0.7.0] - 2026-12-15

### Changed

- Update the C++ backend to upstream [Ripser](https://github.com/Ripser/ripser)
  commit `01add51`, from `286d369`. This brings in upstream v1.2's
  zero-apparent pairs, resettable coboundary enumerators, faster vertex
  enumeration and a faster binomial table. Persistence diagrams, cocycles and
  `num_edges` are identical to 0.6.15. See `src/ripser/UPSTREAM.md` for what
  was synced and what we changed.
- CI tests Python 3.8 through 3.15.

### Deprecated

- 0.7 is the last release series to support Python 3.8 and 3.9 and 32-bit
  Windows (win32). The next minor release will require Python 3.10 or newer,
  and pip on older Pythons will keep installing the latest 0.7.x release.

### Fixed

- The skip of simplex assembly in the top dimension, added in 0.6.2, never
  took effect. It now does, saving time and memory in the top dimension.
- Undefined behaviour when computing `max_simplex_index` on 32-bit platforms,
  including the win32 wheels.

## [0.6.16] - 2026-12-11

### Changed

- `ripser` and `Rips` raise `ValueError` if `coeff` is not a prime between 2 and 251. Other values never gave valid results.

### Fixed

- `coeff` primes from 131 to 251 crashed the Python interpreter. Coefficients of 128 and up overflowed in the C++ code.

## [0.6.15] - 2026-05-26

### Added

- Benchmarks in `benchmarks/`, using pytest-benchmark.
- A reference-output test that checks diagrams, cocycles and `num_edges`
  against saved outputs.
- Add correlation_to_distance method to convert correlation matrices to metric spaces.

## [0.6.14] - 2025-12-07

### Fixed

    - CI changes to include macos wheels and fixing broken wheels. No code changes.

## [0.6.13] - 2025-11-26

### Fixed

    - Fix broken wheel and conda builds for macos. Include python 3.14. Use ruff for linting and formatting. Update CI actions.
    - No code changes.

## [0.6.11]

    - Update cocycle notebook (fix #83).

## [0.6.10]

    - Update build process to include python code and wheels. No code change.

## [0.6.9]

    - Convert package to `src` style.
    - Fix build command not including python source files.

## [0.6.8]

    - Update CD commands for newer build system.

## [0.6.7]

    - Failed to build wheels. This version does not exist.

## [0.6.6]

    - Failed to build wheels. This version does not exist.

## [0.6.5]

    - Bugfix for lower star filtrations with edges that come in at exactly 0 (courtesy of Riccardo Ceccaroni)

## [0.6.4]

    - Add some includes to ripser.cpp for newer Ubuntu/C++ environments

## [0.6.3]

    - Update numpy header

## [0.6.2]

    - Prevent simplex assembly in last dimension for improved memory usage (courtesy of Umberto Lupo)

## [0.6.1]

    - Lazy import plotting dependencies

## [0.6.0]

    - Update C++ backend to commit 286d369 of [ripser](https://github.com/Ripser/ripser) but keeping same functionalities
    - Add support to robinhood hashmap into the C++ Backend
    - Update CI in order to compile C++ with robinhood enable
    - Enable Enclosing radius when threshold is set to infinity

## [0.5.5]

    - Updating CI/CD pipeline.

## [0.5.4]

    - Fixing issue with inconsistent answers from different scipy.sparse formats, courtesy of Umberto Lupo

## [0.5.3]

    - Adding link to ripser++ GPU version by Simon Zhang

## [0.5.2]2]

    - Cocycle indices now correspond to point cloud indices, even
      when a greedy permutation is in use

## [0.4.1]

    - Fixed packing so C++ is MSVC compatible.

## [0.4.0]

    - Added license to distributed packages.

## [0.3.2]2]

    - Added support for greedy permutations.
    - Outsourced plotting to persim.
    - Outsourced data construction in examples to tadasets.
    - Revamped documentation.

## [0.3.0]

    - Completed JOSS review, thanks @lmcinnes and @arokem!!
    - Documentation details updated.

## [0.2.7]

    - Updating home url

## [0.2.6]6]

    - Update license to MIT.

## [0.2.5]

    - Docs and notebooks revamp.
    - Support for Windows.

## [0.2.4]

    - Interface redesign

## [0.2.3]

    - Support for lower star filtrations
    - Notebook on lower star filtrations

## [0.2.1]1]

    - Sparse distance matrix support
    - Two additional notebooks about sparsity
    - Language agnostic bindings support
    - Bug fixes (filtrations with low number of points)

## [0.2.0]

    - Bug fixes (int rounding error for small magnitude threshold)

## [0.1.7]

    - Generation of cocycles.
    - Handle inf in C code and in plotting.
    - Many new options for plotting diagrams.
