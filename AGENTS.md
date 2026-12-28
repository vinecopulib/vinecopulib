# AGENTS.md

Normative engineering spec for contributors and coding agents working on
this repository: scope, API-stability policy, module boundaries, build
modes, conventions, and where to look for what.

For the **user-facing pitch** and install pointers see
[README.md](README.md); for the **release-by-release history** see
[NEWS.md](NEWS.md); for **prose documentation** of the math and the API
see the `docs/` folder (`*.dox`) and the rendered
[website](https://vinecopulib.github.io/vinecopulib/). This file does not
duplicate those — it concentrates on engineering invariants that survive
across PRs.

## Project overview

`vinecopulib` is a **header-only C++17 library** for vine-copula and
bivariate-copula inference, built on
[Eigen](https://eigen.tuxfamily.org/). It provides high-performance
implementations of the core features of the
[VineCopula R package](https://github.com/tnagler/VineCopula): inference
algorithms for both vine-copula and bivariate-copula models, with
nonparametric and multi-parameter families, lower runtimes, and lower
memory consumption in high dimensions.

It depends on one sister library, [`wdm`](https://github.com/tnagler/wdm)
(weighted Kendall's τ / Spearman's ρ / Pearson etc.), pulled in at
configure time (see [Build & tooling](#build--tooling)). It is **not** a
git submodule, and there is no vendored `lib/` tree.

This repository is the **upstream**. Two interface libraries wrap it and
track its tags: [`rvinecopulib`](https://github.com/vinecopulib/rvinecopulib)
(R) and [`pyvinecopulib`](https://github.com/vinecopulib/pyvinecopulib)
(Python). Behavior and API changes here ripple downstream.

Three design principles inform the rest of this file:

- **This repo is upstream.** A signature change, a renamed CMake option,
  or a shifted numerical default propagates to R and Python. Weigh every
  public-API change against that blast radius and record it in
  [NEWS.md](NEWS.md).
- **Header-only, with an optional precompiled mode.** The `.hpp`
  (declaration) / `.ipp` (inline implementation) split is the single
  source of truth; there are no generated, gitignored artifacts to keep
  in sync. The `VINECOPULIB_PRECOMPILED` build merely *derives* `.cpp`
  translation units from the same `.ipp` files — see
  [Build modes](#build-modes).
- **Code is quantitatively sensitive.** Pseudo-observation transforms,
  h-functions, the Rosenblatt cascade, family parameterizations,
  Kendall's-τ ↔ parameter maps, TLL interpolation grids, and JSON
  round-trips all encode mathematically precise behavior. Small
  "obvious-looking" changes can silently break copula identities. Treat
  numerical paths as correctness-critical and prefer round-trip / parity
  tests over structural ones.

## Scope

### Included

- **Bivariate copula modeling** — every family in `BicopFamily`
  ([bicop/family.hpp](include/vinecopulib/bicop/family.hpp)): `indep`,
  `gaussian`, `student`, `clayton`, `gumbel`, `frank`, `joe`,
  `bb1/6/7/8`, `tawn`, and the nonparametric `tll` (transformation local
  likelihood) and `atoms8` (penalized exponential family); with rotations
  (`0/90/180/270`), mixed-discrete handling (`var_types` of `"c"`/`"d"`), and
  family-set constraints via `FitControlsBicop`. `atoms8` is in neither
  `bicop_families::all` nor `bicop_families::nonparametric`.
- **Vine copula modeling** — `Vinecop` with Dissmann selection over
  maximum spanning trees (`mst_prim` / `mst_kruskal`) and random
  spanning trees (`random_weighted` / `random_unweighted`), and
  user-supplied `RVineStructure` / `CVineStructure` / `DVineStructure`.
  Truncation, dependence thresholding, sparse (mBICv) selection,
  threading, and family sets are exposed through `FitControlsVinecop`.
- **Vine structures** — `RVineStructure` and its `CVineStructure` /
  `DVineStructure` specializations, the underlying `TriangularArray<T>`
  container, and random-structure simulation.
- **Dependence measures** — via `wdm` (Kendall's τ, Spearman's ρ, etc.),
  used as edge-weighting criteria during structure selection.
- **Quasi-random sampling** — `sobol` (up to 21201 dimensions) and
  `ghalton`, behind `simulate_uniform`.
- **Pseudo-observations** — `to_pseudo_obs` (rank-normalize to the unit
  hypercube), the canonical input transform for copula fitting.
- **Numerics infrastructure** — bound-constrained MLE (Brent and BFGS),
  bilinear interpolation grids for TLL, 1-d numerical integration, a
  thread pool, and JSON (de)serialization.

### Excluded (explicit)

- **Copula families outside the bound set.** New parametric families are
  added *here*, in `bicop/` (see [Extension points](#extension-points)) —
  but the set is otherwise fixed; don't reach for ad-hoc families.
- **1-d marginal estimation (`kde1d`).** Marginal KDE lives only in the
  downstream `pyvinecopulib` wheel. `vinecopulib` operates on copula
  data (uniform margins); it does not ship `kde1d`.
- **Binding / interface code.** The R (`rvinecopulib`) and Python
  (`pyvinecopulib`) wrappers are separate repositories. The only
  binding-aware hook here is the `INTERFACED_FROM_R` conditional in
  [misc/tools_interface.hpp](include/vinecopulib/misc/tools_interface.hpp)
  (RcppThread + R printing/interrupts when compiled inside R).
- **Higher-level estimators.** Scikit-learn-style estimators, PyTorch
  evaluators, and forest ensembles are entirely a `pyvinecopulib`
  concern. Nothing of the sort belongs here.

## API stability & releases

`vinecopulib` follows **semantic versioning** (`MAJOR.MINOR.PATCH`). The
authoritative version lives in `CMakeLists.txt` and
[version.hpp](include/vinecopulib/version.hpp) — deliberately not repeated here,
so this file cannot go stale. Because the R and Python interfaces pin a tag of
this repo, public-API changes are real breaks for downstream users.

- **Record every change in [NEWS.md](NEWS.md).** A release groups its entries
  under `### BREAKING API CHANGES`, `### BEHAVIOR CHANGES`, `### NEW FEATURES`,
  `### PERFORMANCE`, `### BUG FIXES`, `### BUILD SYSTEM AND DEPENDENCIES` and
  `### DOCUMENTATION AND TOOLING`, with every item tagged by its PR number
  (e.g. `(#637)`). There is no separate `CHANGELOG.md`. Keep an entry to a few
  lines: what changed, and what it means for someone using the library.
  Derivations, measurements and the alternatives weighed belong in the pull
  request, for the same reason comments do not carry them (see
  [Coding conventions](#coding-conventions)).
- **Bump both version macros in
  [version.hpp](include/vinecopulib/version.hpp)** on release:
  `VINECOPULIB_VERSION` (encoded integer, `800` for 0.8.0 —
  `major*100000 + minor*100 + patch`) and `VINECOPULIB_LIB_VERSION`
  (string, `"x_y[_z]"` — currently `"0_8"`).
- **Prefer deprecation over a hard break.** When a rename is unavoidable, ship
  both spellings for a cycle and document the migration; the 1.0.0 removals
  had been deprecated since 0.3.1. Recent examples: `mst_algorithm` →
  `tree_algorithm` and the `"prim"`/`"kruskal"` → `"mst_prim"`/`"mst_kruskal"`
  value renames (#637); the CMake option `VINECOPULIB_BUILD_SHARED_LIBS` →
  `VINECOPULIB_PRECOMPILED` (#641). There is no `DEPRECATED` macro at present —
  1.0.0 removed its last users along with the macro. Reintroduce one when it is
  next needed rather than leaving a macro with no callers.

## Project layout

```text
vinecopulib/
  AGENTS.md, CLAUDE.md           # this file + thin pointer (`@AGENTS.md`)
  README.md, NEWS.md, LICENSE, .zenodo.json
  CONTRIBUTING.md, CODE_OF_CONDUCT.md, SECURITY.md, CITATION.cff
  CMakeLists.txt                 # 24-line entry point; includes the cmake/ modules
  .clang-format, .clang-tidy     # Mozilla style; enforced tidy checks
  .codespellrc                   # codespell: en-US + typos
  .codespell-prose.txt           # the banned-word list
  .pre-commit-config.yaml        # runs codespell locally
  codecov.yml                    # coverage service config

  include/
    vinecopulib.hpp              # umbrella header — the canonical user include
    vinecopulib/
      version.hpp                # VINECOPULIB_VERSION / VINECOPULIB_LIB_VERSION
      bicop/
        class.hpp                # Bicop (the public facade)
        family.hpp               # BicopFamily enum + bicop_families:: group lists
        fit_controls.hpp         # FitControlsBicop
        abstract.hpp             # AbstractBicop (internal base)
        autodiff.hpp             # AutodiffBicop: values and derivatives from one closed form
        parametric.hpp, elliptical.hpp, archimedean.hpp,
        extreme_value.hpp, kernel.hpp           # family base classes
        gaussian.hpp ... atoms8.hpp             # the 14 families
        tools_select.hpp         # bicop candidate generation / pre-selection
        implementation/*.ipp     # inline definitions (one per .hpp)
      vinecop/
        class.hpp                # Vinecop (the public facade)
        rvine_structure.hpp      # RVineStructure + C/DVineStructure
        fit_controls.hpp         # FitControlsVinecop (: public FitControlsBicop)
        tools_select.hpp         # VinecopSelector (Dissmann + random trees)
        implementation/*.ipp
      misc/
        tools_stats.hpp          # pseudo-obs, QRNG, distributions, dep. measures
        tools_stats_sobol.hpp, tools_stats_ghalton.hpp
        tools_eigen.hpp, tools_stl.hpp
        tools_autodiff.hpp       # Jet (forward-mode AD) and cancellation-free primitives
        tools_optimization.hpp, tools_transforms.hpp  # Brent/BFGS MLE
        tools_interpolation.hpp  # InterpolationGrid (TLL, ATOMS8)
        tools_serialization.hpp, nlohmann_json.hpp # JSON
        tools_thread.hpp, tools_interface.hpp, tools_batch.hpp  # parallelism
        tools_integration.hpp, tools_constants.hpp
        triangular_array.hpp     # TriangularArray<T> (vine container)
        fit_controls.hpp         # FitControlsConfig (optional-field builder)
        implementation/*.ipp

  cmake/                         # options, dependency/header discovery, targets
    options.cmake, findDependencies.cmake, findHeaders.cmake,
    compilerDefOpt.cmake, buildTargets.cmake, codeCoverage.cmake,
    findR.cmake, printInfo.cmake
    templates/                   # Config.cmake.in, rscript.hpp.in, *.R parity tests
  test/                          # GoogleTest; test_all.cpp + one TU per area in src_test/
  examples/                      # bicop/, vinecop/, benchmark/ — standalone projects
                                 # (benchmark/ is an old chrono harness, unrelated to benchmarks/)
  benchmarks/                    # google/benchmark suite, parity_dump, quadrature_study
  scripts/                       # parity comparison, benchmark baselines, version check
  bench_results/                 # benchmark and parity output (gitignored)
  docs/                          # Doxyfile.in, Doxyfile-mcss.in, *.dox, snippets/
  .github/workflows/             # continuous_integration, release, release-drift, codeql, docs
```

The listing above is the orientation, not an inventory: directories come and go,
so check the tree rather than trusting it to be exhaustive.

There is **no** `src/` of library `.cpp` files, **no** `lib/` /
`contrib/` vendored tree, and **no** git submodules. The contribution
workflow lives in [CONTRIBUTING.md](CONTRIBUTING.md), this file, and CI.

## Build & tooling

CMake **3.20–4.0**, C++ **17**. The 24-line root
[CMakeLists.txt](CMakeLists.txt) sets the standard, the project version,
and includes the `cmake/` modules in order.

### Build modes

The `VINECOPULIB_PRECOMPILED` option (default **OFF**) selects between two
ways of building the `vinecopulib` target — see
[cmake/buildTargets.cmake](cmake/buildTargets.cmake) and
[cmake/findHeaders.cmake](cmake/findHeaders.cmake):

- **OFF (header-only, the default):**
  `add_library(vinecopulib INTERFACE)`. The install ships the `.hpp` *and*
  `.ipp` trees; users just `#include <vinecopulib.hpp>`.
- **ON (precompiled):** `findHeaders.cmake` derives `.cpp` translation
  units from the `.ipp` files (it strips the `inline` keyword and the
  license header and prepends the matching `#include`), compiles them into
  a real library (PIC, `WINDOWS_EXPORT_ALL_SYMBOLS`), and installs the
  binary instead of the `.ipp` files. This is what CI builds and installs.

The `.ipp` files are the source of truth in both modes — never hand-author
a `.cpp` under the generated tree.

### Options

| Option | Default | Effect |
| --- | --- | --- |
| `VINECOPULIB_PRECOMPILED` | `OFF` | Compile a real library vs. header-only `INTERFACE`. |
| `BUILD_TESTING` | `ON` | Build the GoogleTest suite (fetches GoogleTest + finds Rscript). |
| `VINECOPULIB_SANITIZERS` | `OFF` | Add `-fsanitize=address,undefined` to Debug builds. |
| `VINECOPULIB_CODE_COVERAGE` | `OFF` | Add `--coverage` flags (Debug + `BUILD_TESTING`, non-Windows). |
| `VINECOPULIB_STRICT_COMPILER` | `OFF` | GCC: `-Werror` plus a long list of `-W…` flags. |
| `VINECOPULIB_BUILD_DOC` | `OFF` | Add the Doxygen `doc` target. |
| `VINECOPULIB_BUILD_BENCHMARKS` | `OFF` | Build the benchmark suite (fetches google/benchmark). |
| `VINECOPULIB_NATIVE_ARCH` | `OFF` | Tune Release for the build machine's CPU (not redistributable). |

Default `CMAKE_BUILD_TYPE` is `Release` when unset. The developer-facing
switches apply to a top-level build only, so consumers pulling the project in
via `add_subdirectory` / `FetchContent` keep their own settings.

### Dependencies

Discovered in
[cmake/findDependencies.cmake](cmake/findDependencies.cmake):

- **Eigen3** — `find_package(Eigen3 REQUIRED CONFIG)`; or set
  `EIGEN3_INCLUDE_DIR`. Target: `Eigen3::Eigen`.
- **Boost ≥ 1.75** — CONFIG mode only (`CMP0167` removes `FindBoost`); or set
  `Boost_INCLUDE_DIRS`. Target: `Boost::headers`. Deliberately narrowed to three
  header-only components — keep it that way, and prefer the standard library
  when it suffices: **Graph** (`adjacency_list` and the spanning-tree engines
  behind `tree_algorithm`), **Math** (distributions, constants, special
  functions, `quadrature::tanh_sinh` for 1-d integration, `tools::minima`),
  and **Random** (`mt19937`, behind QRNG scrambling and structure simulation).
- **wdm 0.3.2** — `find_package(wdm 0.3.2 QUIET)` with a **FetchContent
  fallback** that clones `tnagler/wdm`. This project does not install it.
- **Threads** — required.
- **GoogleTest 1.14** — FetchContent, only when `BUILD_TESTING`.
- **Rscript** (optional) — enables the R parity tests; see
  [cmake/findR.cmake](cmake/findR.cmake).
- **Doxygen** — only when `VINECOPULIB_BUILD_DOC`.

Setting `EIGEN3_INCLUDE_DIR`, `Boost_INCLUDE_DIRS` or `wdm_INCLUDE_DIRS` skips
the matching `find_package`. The build links these dependencies by target name,
so `findDependencies.cmake` defines the target from the given path instead
(`vinecopulib_add_header_only_target`), and records it in the installed package
so a consumer can resolve it too. A dependency added to a link line needs both,
or a caller-supplied path configures and then fails to link.

Global compile definitions set in
[cmake/compilerDefOpt.cmake](cmake/compilerDefOpt.cmake) (and mirrored in
the umbrella header): `BOOST_NO_AUTO_PTR`,
`BOOST_ALLOW_DEPRECATED_HEADERS`, `BOOST_MATH_PROMOTE_DOUBLE_POLICY=false`,
`BOOST_ALL_NO_LIB`. Release flags `-O3 -DNDEBUG`, Debug
`-g -O0 -DDEBUG`; always-on warnings `-Wall -Wextra -Werror=return-type`.
`-march=native` (`-mcpu=apple-m1` on Apple silicon) is opt-in behind
`VINECOPULIB_NATIVE_ARCH`, since the result only runs on CPUs at least as new
as the builder's.

### Build / test / install

The authoritative recipes are in CI
([.github/workflows/continuous_integration.yml](.github/workflows/continuous_integration.yml)):

```bash
# Debug build (header-only) + run tests
mkdir debug && cd debug
cmake .. -DCMAKE_BUILD_TYPE=Debug
make
bin/test_all            # or: ctest

# Release build, precompiled, install, then test
mkdir release && cd release
cmake .. -DCMAKE_BUILD_TYPE=Release -DVINECOPULIB_PRECOMPILED=ON
make && sudo make install
bin/test_all
```

`make` produces the test executables under `<build>/bin/`. ctest is wired
up via `gtest_discover_tests(test_all)` on non-Windows and
`add_test(NAME vinecopulib_tests COMMAND test_all)` on Windows
([test/CMakeLists.txt](test/CMakeLists.txt)).

### Formatting, linting, docs

- **clang-format** — [.clang-format](.clang-format) is exactly
  `BasedOnStyle: Mozilla`. CI's `style` job runs
  `clang-format-14 --dry-run --Werror` over `*.{h,hpp,ipp,cpp,cc}`,
  excluding the vendored
  [misc/nlohmann_json.hpp](include/vinecopulib/misc/nlohmann_json.hpp).
  Format with clang-format 14 before committing.
- **codespell** — [.codespellrc](.codespellrc) enables the `en-GB_to_en-US`
  dictionary, which is what enforces the American-English rule under
  [Coding conventions](#coding-conventions), alongside the banned-word list
  in [.codespell-prose.txt](.codespell-prose.txt). CI's `spelling` job runs
  it over `git ls-files`, and `pre-commit run --all-files` runs the same
  check locally. Where a banned word is the right word, wrap the lines in
  `codespell:ignore-begin` / `codespell:ignore-end`. NEWS.md, the vendored
  JSON header, and the Doxyfile templates are excluded.
- **clang-tidy** — [.clang-tidy](.clang-tidy) enables a broad check set
  (`bugprone-*`, `performance-*`, `modernize-*`, `cppcoreguidelines-*`,
  …) and is **enforced** on pull requests by the `clang-tidy (diff)` job:
  one pass over the changed `*.cpp` / `*.cc` through `clang-tidy-diff.py`,
  and a repo-wide pass over two translation units that between them reach
  every library header. Use clang-tidy 14.
- **docs** — `cmake .. -DVINECOPULIB_BUILD_DOC=ON && make doc` runs Doxygen.
  The website is built with [m.css](https://github.com/mosra/m.css) via
  `doxygen.py docs/Doxyfile-mcss`; see
  [docs/create-docs.md](docs/create-docs.md).

## Working on this repo

### Inspection order

Before changing code, read in this order:

1. `AGENTS.md` (this file) — invariants and boundaries.
2. `docs/*.dox` — the prose primers (`overview.dox`,
   `overview-bicop.dox`, `overview-vinecop.dox`, `setup.dox`) and the
   rendered website.
3. The public header you're about to touch (the `.hpp`), then its
   `implementation/*.ipp`.
4. The matching `test/test_<topic>.cpp` (and its logic in
   `test/src_test/`) for expected behavior.

Match existing local patterns rather than introducing new ones.

### Definition of done

For any behavior change:

- Diffs are scoped to the task; no opportunistic refactors that span
  unrelated files.
- Tests added or extended (GoogleTest). Prefer extending an existing
  `test/test_<topic>.cpp` over duplicating logic.
- Public-API or behavior changes are recorded in [NEWS.md](NEWS.md)
  under the appropriate `### …` heading with a PR number; breaking
  changes use the `DEPRECATED` macro where a soft migration is feasible.
- Doxygen `//!` comments on changed declarations are kept accurate
  (downstream `pyvinecopulib` extracts them via libclang to build its
  Python docstrings, so keep them clean and self-contained).
- Run the validation sequence: `clang-format-14`, a Debug build +
  `bin/test_all`, and — for anything touching the install/precompiled
  path — a `VINECOPULIB_PRECOMPILED=ON` release build.
- **Fix what you find.** A defect uncovered along the way is addressed, not
  annotated, worked around, or left for later behind an explanatory comment.
  When the real fix actually belongs in a separate change, say so in the PR
  description and open an issue for it — a comment is not a substitute.
- **Never merge to `main` without express consent.** Open the pull request, get
  it green, and stop. A green matrix and an approved plan are not authorization
  to merge — the maintainers merge, after review. Where changes build on one
  another, **stack the pull requests** (each branching off the previous one)
  rather than merging to unblock yourself. This applies equally to pushing tags
  and to changing repository settings.
- **Squash on merge: one pull request, one commit on `main`.** The iterations
  taken to reach a working state are review history, not project history, so the
  squashed message — not the intermediate commits — is what has to explain the
  change. Write it as the summary of the whole pull request: what changed, why,
  and anything a future reader needs (behavior changes, follow-ups). The
  `(#NNN)` suffix keeps the pull request discoverable from `git log`, which is
  where [NEWS.md](NEWS.md) entries are sourced.

## Coding conventions

- **Style: `BasedOnStyle: Mozilla`** (2-space indent, ~80-column),
  enforced by clang-format 14.
- **Comments are documentation, not history.** Keep them short and aimed at
  whoever reads the code next: the constraint, the invariant, or the reason a
  non-obvious choice is required. Previous bugs, benchmark numbers, review
  discussion, and the reasoning behind a change belong in the commit message
  and the PR description. If a comment needs a paragraph, it probably belongs
  there instead. This applies equally to CMake, CI workflows, and configs.

  The test: **would the comment still make sense in a file that had never had
  the bug?** If yes it is documentation; if it only reads as a contrast with
  what the code used to do, it is history and belongs in the commit message.

  ```cmake
  # documentation — states the constraint
  # 3.20 for cmake_path(); the upper bound opts into policies up to 4.0.

  # history — only makes sense against the old code
  # 3.20 is the real floor: the previous 3.14 could not configure at all.
  ```

- **American English** in code, comments, documentation, commit messages, and
  changelog entries: *behavior*, *normalize*, *center*, *modeling*, *honored*.
- **Compiler warnings.** Do not suppress warnings with diagnostic pragmas.
  Fix the underlying code instead, including in vendored headers when the
  warning originates there. If a warning cannot reasonably be fixed, keep any
  exception narrowly scoped and document why it is unavoidable.
- **Declaration / implementation split.** Every public `foo.hpp`
  declares the interface and ends with
  `#include <vinecopulib/<module>/implementation/foo.ipp>`. The `.ipp`
  holds the definitions, each marked `inline` (this is what makes
  header-only correct and what the precompiled mode strips). See
  [bicop/class.hpp](include/vinecopulib/bicop/class.hpp) /
  [bicop/clayton.hpp](include/vinecopulib/bicop/clayton.hpp) for the
  pattern.
- **Naming.** Classes and enums are `PascalCase` (`Bicop`, `Vinecop`,
  `RVineStructure`, `FitControlsBicop`, `BicopFamily`); enum *values*,
  methods, and free functions are `snake_case` (`get_family`, `select`,
  `to_pseudo_obs`); private member variables carry a trailing underscore
  (`family_`, `rotation_`, `var_types_`). Tool headers are
  `tools_<domain>.hpp`.
- **Namespaces.** Everything public lives in `vinecopulib`. Infrastructure
  is grouped under `vinecopulib::tools_{stats,eigen,stl,select,…}`; family
  group lists under `vinecopulib::bicop_families`.
- **Doxygen.** Comments use `//! @brief` / `@details` / `@param` /
  `@return` / `@see` / `@literature`, with backticked inline code and
  fenced code blocks — **not** numpydoc. Keep declarations documented;
  see the per-family docs on the `BicopFamily` enum in
  [bicop/family.hpp](include/vinecopulib/bicop/family.hpp) for the house
  style.

  **Write for the caller, not the implementer.** Doxygen text says what a
  method does, what its arguments mean, and what it returns — never how it is
  computed internally. The algorithm a method delegates to, which helper it
  calls, why a branch exists, and what it does or does not allocate are all
  implementation details: they belong in the code, the commit message, or
  nowhere. These comments are the downstream Python and R docstrings, so a
  sentence that only makes sense to someone reading this file is noise to
  every user who ends up reading it.

  **Do not restate what a sibling overload already documents.** Overloads
  differing in one argument get a short `@brief` and only the text specific to
  them; shared semantics live once, in the base overload or in an `@name`
  group block (see the `//! @name Stats methods with per-row parameters` group
  in [bicop/implementation/class.ipp](include/vinecopulib/bicop/implementation/class.ipp),
  where each per-row overload is a one-line `@brief`). Copying the sibling's
  `@details`, its literature reference, or its edge-case list into a new
  overload is duplication that will drift.
- **Parameter passing.** Read-only parameters come in by `const&`. A parameter
  the body needs as a mutable working buffer — `Vinecop::pdf`, `pdf_full`,
  `rosenblatt`, `scores*`, `gradient`, `hessian*`, which pass `u` to
  `collapse_data_inplace()` or move it onward — is taken **by value and moved**,
  never `const&`: a reference would force an extra n × d copy inside. Value
  parameters that are stored (the `FitControls` setters) are likewise by value
  and `std::move`d into the member. Converting either kind to `const&` is a
  performance regression, not a cleanup, even though clang-tidy may suggest it.
- **C++17 + Eigen.** `Eigen::MatrixXd` / `VectorXd` are the primary
  types; prefer `.array()`, `.unaryExpr`, and the helpers in
  [misc/tools_eigen.hpp](include/vinecopulib/misc/tools_eigen.hpp)
  (`trim`, `remove_nans`, `unaryExpr_or_nan`, …) over hand-rolled loops.
  Templates are used sparingly; lambdas + `std::function` are the norm in
  implementations.

## Module boundaries

### `bicop/`

- **`Bicop`** ([class.hpp](include/vinecopulib/bicop/class.hpp)) is the
  public facade: a model is `(family, rotation ∈ {0,90,180,270},
  parameter matrix, var_types)`. It exposes `fit` / `select`, the
  evaluation methods (`pdf`, `cdf`, `hfunc1/2`, `hinv1/2`, `simulate`),
  fit statistics (`loglik`, `aic`, `bic`, `mbic`), the parameter↔τ maps
  (`parameters_to_tau`, `tau_to_parameters`), and JSON I/O (`to_json`,
  `to_file`, and constructors from a file / `nlohmann::json`).
- **`AbstractBicop`** ([abstract.hpp](include/vinecopulib/bicop/abstract.hpp))
  is the internal polymorphic base, reached only through `Bicop` (never
  use it directly). The hierarchy is
  `AbstractBicop → {ParBicop → {EllipticalBicop, ArchimedeanBicop,
  ExtremeValueBicop, …}, KernelBicop}`, with one class per family
  (`GaussianBicop`, `ClaytonBicop`, `TllBicop`, …). Subclasses implement
  the `*_raw` primitives (`pdf_raw`, `hfunc1_raw`, …); the base adds
  rotation, discrete handling (`pdf_c_d`, `pdf_d_d`), and numeric
  inverses. The Archimedean families and Tawn instead write their density,
  h-functions and distribution function once (`pdf_parts`, `hfunc1_parts`,
  `cdf_parts`) and get the `*_raw` values, `cdf` and every derivative from the
  `AutodiffBicop` mixin
  ([autodiff.hpp](include/vinecopulib/bicop/autodiff.hpp)).
- **`FitControlsBicop`**
  ([fit_controls.hpp](include/vinecopulib/bicop/fit_controls.hpp)) — the
  fit knobs: `family_set` (defaults to `bicop_families::all`),
  `parametric_method` (`"mle"`/`"itau"`), `nonparametric_method`
  (`"constant"`/`"linear"`/`"quadratic"`) + `mult` + `grid_size`,
  `selection_criterion` (`"loglik"`/`"aic"`/`"bic"`/`"mbic"`), `weights`,
  `psi0`, `preselect_families`, `allow_rotations`, `num_threads`.
- **`BicopFamily` + `bicop_families::`**
  ([family.hpp](include/vinecopulib/bicop/family.hpp)) — the 14 family
  values and 14 group lists (`all`, `parametric`, `nonparametric`,
  `one_par`, `two_par`, `three_par`, `elliptical`, `archimedean`,
  `extreme_value`, `bb`, `rotationless`, `lt`, `ut`, `itau`). The group
  lists are the canonical way to constrain a fit's search space.
- **`tools_select`** — bicop candidate generation and quick
  pre-selection used during fitting.

### `vinecop/`

- **`Vinecop`** ([class.hpp](include/vinecopulib/vinecop/class.hpp)) — a
  vine is `(RVineStructure, pair copulas, var_types)`. It exposes `select`
  (structure + families) and `fit` (refit families/params on a fixed
  structure), evaluation (`pdf`, `pdf_full`, `cdf` (Monte-Carlo),
  `simulate`, `rosenblatt`, `inverse_rosenblatt`), per-edge and bulk
  accessors (`get_pair_copula`, `get_all_families`, …), structure
  accessors (`get_matrix`, `get_struct_array`, `get_order`), fit
  statistics (`loglik`/`aic`/`bic`/`mbicv`), `truncate`, the asymptotic
  helpers (`scores`, `scores_full`, `gradient`, `scores_cov`, `hessian`,
  `hessian_full`), and JSON I/O.
- **`RVineStructure` / `CVineStructure` / `DVineStructure`**
  ([rvine_structure.hpp](include/vinecopulib/vinecop/rvine_structure.hpp))
  — the tree structure as an R-vine matrix / triangular array, with
  truncation, the precomputed `needed_hfunc1/2` masks, validity checks,
  and `RVineStructure::simulate` for random structures. C- and D-vines are
  order-determined specializations.
- **`FitControlsVinecop`**
  ([fit_controls.hpp](include/vinecopulib/vinecop/fit_controls.hpp))
  inherits `FitControlsBicop` and adds the structure knobs: `trunc_lvl`,
  `tree_criterion`
  (`"tau"`/`"rho"`/`"hoeffd"`/`"mcor"`/`"cxi"`/`"joe"`/`"custom"`,
  the last backed by `tree_criterion_function`), `threshold`,
  `tree_algorithm` (`"mst_prim"` default, `"mst_kruskal"`,
  `"random_weighted"`, `"random_unweighted"`), `select_trunc_lvl` /
  `select_threshold` / `select_families`, `show_trace`, and `seeds`.
- **`VinecopSelector`**
  ([tools_select.hpp](include/vinecopulib/vinecop/tools_select.hpp)) — the
  internal Dissmann selection engine: builds trees level-by-level
  (`select_all_trees`, `sparse_select_all_trees`), weighting edges by the
  chosen dependence criterion and choosing a spanning tree per the
  `tree_algorithm`.

### `misc/`

Infrastructure shared across both modules:

- **`tools_stats`** ([tools_stats.hpp](include/vinecopulib/misc/tools_stats.hpp))
  — `to_pseudo_obs`, `simulate_uniform` (dispatching to `ghalton` for
  `d ≤ 300` and `sobol` otherwise when `qrng=true`), normal/Student-t
  densities·CDFs·quantiles, bivariate normal/t CDFs, dependence-measure
  matrices (via `wdm`), and the `BoxCovering` machinery for discrete-ties
  latent-sample recovery.
- **`tools_optimization` + `tools_transforms`** — Brent's bracketing search
  in one dimension and BFGS above it, behind an `Optimizer` wrapper; the engine
  for parametric MLE. Bound constraints are handled by transforming the
  parameters (`tools_transforms`) rather than by the optimizer.
- **`tools_interpolation`** — `InterpolationGrid`, the bilinear unit-square
  grid backing the `tll` and `atoms8` families, with Sinkhorn margin
  normalization and `integrate_1d` / `integrate_2d`.
- **`tools_serialization` + `nlohmann_json.hpp`** — JSON (de)serialization
  of matrices, vectors, and triangular arrays; `nlohmann_json.hpp` is
  vendored verbatim (excluded from formatting and coverage).
- **`tools_thread` + `tools_interface` + `tools_batch`** — a `std::thread`
  `ThreadPool`, batched work partitioning, and the `INTERFACED_FROM_R`
  switch that swaps in RcppThread + R printing/interrupt handling when the
  library is compiled inside R. **Never include `tools_thread.hpp`
  directly; always pull it implicitly through `tools_interface.hpp`.**
- **`triangular_array.hpp`** — `TriangularArray<T>`, the ragged container
  that mirrors a (possibly truncated) vine.
- **`tools_eigen`, `tools_stl`, `tools_integration`, `tools_constants`** —
  Eigen/STL helpers, 1-d numerical integration (Boost.Math `tanh_sinh`
  quadrature), and constants.

## Public API

The Doxygen [website](https://vinecopulib.github.io/vinecopulib/) and the
`docs/*.dox` overviews are the source of truth for signatures and
parameter docs. Quick orientation:

- **Core classes** — `Bicop`, `Vinecop`, `RVineStructure`,
  `CVineStructure`, `DVineStructure`, `FitControlsBicop`,
  `FitControlsVinecop`.
- **Families** — the `BicopFamily` enum and the `bicop_families::` group
  lists.
- **Free functions** (`vinecopulib::tools_stats`) — `to_pseudo_obs`,
  `simulate_uniform`, `sobol`, `ghalton`, plus the distribution helpers
  (`dnorm`/`pnorm`/`qnorm`, `dt`/`pt`/`qt`, …).

All of the above are reachable through the single umbrella include
[`vinecopulib.hpp`](include/vinecopulib.hpp), or via the narrower module
headers (`vinecopulib/bicop/class.hpp`, etc.).

## Tests

GoogleTest, under [test/](test/). `test/test_all.cpp` is just `main()`; the
tests live one translation unit per area in `test/src_test/test_*.cpp`, with
fixtures and helpers in `test/src_test/include/`. Each area is its own **OBJECT**
library — a test's only visible effect is the static initializer that registers
it, so a static library would drop it at link time and the suite would run zero
tests while exiting 0. `test/CheckTestCount.cmake` guards against exactly that.

Conventions:

- **Run** `bin/test_all`, or `ctest -j` (the R fixtures are parallel-safe: each
  test gets its own exchange directory). Neither depends on the working
  directory.
- **Iterate on one area** with `make test_<area>_only`, which compiles and runs
  only that area; the objects are shared with `test_all`, so nothing is compiled
  twice. `--gtest_filter` selects a subset without rebuilding.
- **Coverage** is collected on the Ubuntu/GNU Debug CI build
  (`-DVINECOPULIB_CODE_COVERAGE=ON`, target `vinecopulib_coverage`) and
  uploaded to Codecov; [codecov.yml](codecov.yml) ignores `test/` and the
  vendored `nlohmann_json.hpp`.
- **R parity tests** are optional, behind `VINECOPULIB_R_PARITY_TESTS`
  (default ON iff Rscript is found). The `cmake/templates/*.R` scripts
  cross-check parametric bicop / vinecop results against **VineCopula >= 2.6.2
  from GitHub, not CRAN**; with the option off the tests skip rather than fail.
  The whole `VinecopTest` fixture skips with them, so an area filtered down to
  those tests runs nothing.
- **Data races** are outside what `VINECOPULIB_SANITIZERS` covers: the address
  and UB sanitizers cannot see one, and neither can be combined with
  `-fsanitize=thread`. The `thread sanitizer` CI job builds the areas that
  drive the thread pool with that flag, in a build tree of its own and with
  clang — GCC 11's runtime loses the happens-before edge across
  `pthread_cond_timedwait`, which `ThreadPool::wait()` relies on.
- **Golden values and parity**: the golden-value tests are the CI-enforced part;
  the before/after `parity_dump` comparison is a manual tool for numerical
  changes. Both are documented in [scripts/README.md](scripts/README.md).
- **Round-trip / parity invariants to preserve** when touching numerics:
  JSON `to_file` → constructor round-trips for `Bicop`, `Vinecop`, and
  `RVineStructure`; copula identities (h-function ↔ inverse, Rosenblatt ↔
  inverse-Rosenblatt, parameter ↔ τ); and agreement with the downstream R
  / Python wrappers, which test against this library's output.

## Extension points

- **New copula family.** Add `bicop/<name>.hpp` (declaration, subclassing
  the right base — `EllipticalBicop`, `ArchimedeanBicop`,
  `ExtremeValueBicop`, or `KernelBicop`) and
  `bicop/implementation/<name>.ipp` (the `inline` definitions of the
  `*_raw` primitives and the τ↔parameter maps; a family with a closed form
  can provide `pdf_parts`, `hfunc1_parts` and `cdf_parts` through
  `AutodiffBicop` instead, which derives the primitives and their
  derivatives). Register the
  tag in the `BicopFamily` enum and the relevant `bicop_families::` group
  lists in [bicop/family.hpp](include/vinecopulib/bicop/family.hpp), wire it into
  candidate generation in `bicop/tools_select`, add a `test/test_*.cpp`
  case, and document it in [NEWS.md](NEWS.md). Downstream wrappers then
  bump their pin.
- **New structure-selection algorithm.** Extend the `tree_algorithm`
  dispatch in `vinecop/tools_select` and accept the new value in
  `FitControlsVinecop`.
- **New dependence / tree criterion.** Add it alongside the wdm-backed
  criteria in `tools_stats` and accept it as a `tree_criterion` value.
- **New quasi-random method.** Slot it in beside `sobol` / `ghalton` in
  `tools_stats`, behind `simulate_uniform`.

## Maintaining this file

If a coding agent or reviewer keeps repeating the same correction — about
a convention this repo enforces — update `AGENTS.md` rather than relying
on tribal knowledge. Do not add ephemeral, user-specific, or
machine-local preferences here. [NEWS.md](NEWS.md) is the place for
release-by-release context; this file is for invariants.
