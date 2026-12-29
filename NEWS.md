## vinecopulib 1.1.0 (unreleased)

### BREAKING API CHANGES

* `tools_stats::ace()` and its helpers `cef()`, `win()`, `next_power_of_two()`
  and `SmoothingWorkspace` are removed without a replacement.
  `tools_stats::pairwise_mcor()` still gives the maximal correlation (#816)

* `tools_stats::BoxCovering` takes bounds and samples as `Eigen::Vector2d`
  (#816)

### BEHAVIOR CHANGES

* Selecting the truncation level (`select_trunc_lvl`) keeps the trees up to the
  level of smallest mBICv, as `Vinecop::get_mbicv()` reports it, among the trees
  fitted. Each tree is weighed against the independence copulas it replaces and
  every fitted tree is checked, so selected levels change, and are 0 when no
  tree improves on independence (#809)

* The bandwidth of `tll` fits adapts to how strongly the density is curved,
  instead of to the correlation and the maximal correlation. Every `tll` fit
  changes. Where the data look Gaussian, it smooths as much as it did with
  `nonparametric_mult` between 1.1 and 1.3. It smooths less as they concentrate
  on ridges or clusters: X, U and ring shapes, or strong tail dependence. Fits
  to continuous data are more accurate for nearly all copulas, the more so the
  further from Gaussian and the larger the sample. The bandwidth neither
  vanishes with the correlation nor depends on the order of the observations,
  does not collapse when observations are repeated, as in a bootstrap sample,
  and uses the effective sample size if there are weights (#816)

* The maximal correlation (`tools_stats::pairwise_mcor()`, the tree criterion
  `"mcor"`) is computed directly instead of by an iteration that never settled
  for part of the weakly dependent samples. It does not depend on the order of
  the observations, and counts an observation with weight two as two. Values
  increase, for the usual parametric copulas by 0.01 to 0.1 in large samples and
  by up to 0.2 at 50 observations. It takes a tenth of the time or less (#817,
  #816)

* `tools_stats::pairwise_mcor()` treats weights and missing values like the
  other dependence measures: infinite weights and weights that are all zero are
  an error instead of NaN, and incomplete observations are dropped (#816)

### PERFORMANCE

* Speed up `tll` fits: the sums over the observations at the grid points are
  products of small matrices, and data that are pseudo-observations already
  are not sorted again. The sums leave out observations more than ten bandwidths
  away from a grid point. Fitted grids change in the last digits (#816)

* Speed up `tll` fits to discrete data: finding the observations compatible
  with an interval-censored one takes less time, with the same result (#816)

* The h-functions of `tll` and their inverses look up the integrals along the
  grid lines instead of summing them at each evaluation. Values change in the
  last digits (#816)

* Skip Kendall's tau and the tail statistics in `Bicop::select()` when no
  candidate family uses them, as for `tll` and `indep` (#816)

### BUG FIXES

* Selecting the truncation level or the threshold (`select_trunc_lvl`,
  `select_threshold`) weighs each tree by the mBICv prior with its counts of
  independence and non-independence pair copulas the right way round. They were
  exchanged, so the selection minimized a different criterion than
  `Vinecop::get_mbicv()` reports and could truncate too early or too late (#809)

* Selecting both the truncation level and the threshold returns from 20
  variables on, instead of refitting the independence model forever (#809)

* Selecting the threshold keeps a truncation level set through `trunc_lvl`,
  which it used to ignore (#809)

* `Vinecop::truncate()` updates the log-likelihood of a fitted model, so
  `get_loglik()`, `get_aic()`, `get_bic()` and `get_mbicv()` describe the
  truncated model instead of combining its penalty with the log-likelihood of
  the untruncated one (#809)

* The derivatives of the Clayton, Gumbel, Frank, Joe, Tawn, BB1, BB6, BB7 and
  BB8 densities, h-functions and log densities (`Bicop::pdf_deriv()` to
  `logpdf_deriv2()`, and through them the scores and Hessians of `Vinecop`) are
  accurate over the whole unit square and parameter range. Near the corners, at
  large parameters and near independence they overflowed, returned NaN, lost
  their digits to cancellation, or were evaluated at a parameter moved away from
  independence. The h-functions of these families, and the Clayton, Frank and
  BB densities, are accurate there too; elsewhere they change in the last
  digits (#813, #815)

* The BB8 h-functions are correct near the upper corner at large parameters:
  at θ = 8, δ = 1 and u = (0.9988, 0.9907), `hfunc2()` returned 0.549 instead
  of 0.99999993 (#815)

* `Bicop::cdf()` of the Clayton, Gumbel, Frank, Joe, BB1, BB6, BB7 and BB8
  copulas is accurate to the last digits over the whole unit square and
  parameter range. Near the corners, near independence and at large parameters
  it lost up to every digit: the Frank distribution function at θ = 35 was off
  by 1.6e-3 near (1, 1), and the BB1 one returned 1 at θ = 0. This reaches the
  likelihood of discrete data (#815)

* Family preselection in `Bicop::select()` compares the two tails using every
  observation, each with its own weight: it dropped one observation per tail
  and paired the others with the first weights of the sample. Weighted
  selections can change (#812, #814)

* `tll` fits no longer depend on rounding errors where the data leave parts of
  the unit square empty: with small bandwidths, coarse grids, about 100
  observations or fewer, or nearly perfect dependence, mostly with the
  `"quadratic"` method. Such fits differed between builds, could miss uniform
  margins, and gave perfectly dependent data a log-likelihood below that of
  independence. Regions without observations nearby now fall back to
  independence, and the density is positive everywhere. Other fits change by
  about 1e-8 on top of the new bandwidth, except for the log-likelihood of
  observations that had a density of nearly zero (#818, #816)

* `Bicop::get_npars()` of quadratic `tll` fits is accurate where observations
  lie close to a line, which changes AIC and BIC there (#818, #816)

* A `tll` fit to a sample with a correlation of zero on the normal scale has a
  finite bandwidth instead of NaN (#816)

* The maximal correlation of a small or gridded sample is not rounding noise
  anymore: `tools_stats::pairwise_mcor()` could scale noise up to a correlation,
  0.57 for the independent points of a 3 x 3 grid (#817, #816)

* `tools_stats::dnorm()` underflows to zero in the far tails. With Eigen 3 it
  returned 2.2e-309 beyond |x| = 37.7, except for the last elements of an
  array (#819, #816)

* A `tll` fit to a few observations, or with all the weight on one, returns a
  finite model. With up to three observations, and sometimes with a few more, it
  had no parameters or, for discrete data, read out of bounds. A fit without any
  observation left is an error instead of a crash (#816)

### BUILD SYSTEM AND DEPENDENCIES

* The Clayton, Gumbel, Frank, Joe, Tawn, BB1, BB6, BB7 and BB8 families
  compute their density, h-functions, distribution function and derivatives
  from one closed form each, by automatic differentiation (new internal headers
  `misc/tools_autodiff.hpp` and `bicop/autodiff.hpp`). This replaces about
  20,000 lines of ported and generated derivative code, and the derivative
  generator in `tools/derivs` (#813, #815)

### DOCUMENTATION AND TOOLING

* The release workflow and the weekly release-drift check read the version
  from `project()` when it lists its languages, so a release is titled and
  archived with its version, and the check compares the declared one (#803,
  #809)

* CI follows `ubuntu-latest` to Ubuntu 26.04 and GCC 15: clang-tidy stays at
  version 14 on an Ubuntu 24.04 runner, and the coverage build leaves test
  sources out while capturing, which lcov 2.4 requires (#809)

## vinecopulib 1.0.1 (October 5, 2026)

### BEHAVIOR CHANGES

* Seeded simulations draw uniforms on a 2^-53 grid from wdm's generator: the
  same draws on every platform, but not those of earlier versions (#799)

* `tools_stats::to_pseudo_obs()` with random ties and seeds gives each
  column seeds of its own, so columns tied in the same rows are not ordered
  alike (#799)

* A `tll` pair's distribution function and probabilities are its density's
  mass, no longer rescaled along one argument, and evaluate faster (#799)

### NEW FEATURES

* `tools_stats::to_pseudo_obs()` and `to_pseudo_obs_1d()` take a `scale` below
  which distinct values rank partly as tied (#799)

### BUG FIXES

* A `Bicop` or `Vinecop` with discrete variables loaded from JSON or CBOR now
  evaluates with its stored variable types. Previously the reloaded model
  reported the types correctly but computed densities, h-functions, and CDFs as
  if every variable were continuous (#789)

* `tools_stats::pnorm` clamps its argument before calling Eigen's `erf`, so
  infinite and very large arguments give exactly 0 or 1 with every Eigen
  release. Eigen 5 returns NaN from `erf` at infinity, which turned the box
  bounds in `find_latent_sample` into NaN and read past the end of the box
  covering: the segfault reported for discrete models built against Eigen 5.
  The covering itself now also assigns coordinates of exactly 1 to the last
  cell instead of one past it (#792)

* A discrete `tll` fit moves continuously with its data, so last-bit
  differences between builds no longer change it like a new seed (#798, #799)

* A `tll` pair no longer depends on the order of its arguments, so a selected
  vine equals a refit of its structure; its margins are normalized to
  convergence, and `tools_stats::pairwise_mcor()` is symmetric (#799)

* A `tll` fit with `nonparametric_method = "linear"` estimates the density
  correctly when the bandwidth is correlated, and `"linear"` and `"quadratic"`
  report the correct effective degrees of freedom (#800)

### BUILD SYSTEM AND DEPENDENCIES

* Requires wdm 0.3.2; `USE_BOOST` is no longer defined (#799)

* CI builds and tests against Eigen 5.0.1 as well as 3.4.0, with the address
  and undefined-behavior sanitizers, so a regression that only one major
  version exposes is caught (#792)

### DOCUMENTATION AND TOOLING

* `docs/tll/tll_and_interpolation.tex` describes the `tll` estimator, its grid
  and its normalization, with the derivations (#800)

## vinecopulib 1.0.0 (September 18, 2026)

The first stable release. It collects a large amount of work: analytic
derivatives and asymptotic-inference tooling, conditional simulation, discrete
and per-observation-parameter surfaces, substantially faster evaluation and
fitting, a modernized C++17 build, and documentation whose every example is
compiled and run in CI.

Several changes require action. See
[docs/migrating-to-1.0.md](docs/migrating-to-1.0.md) — in particular the
`FitControlsBicop` / `FitControlsVinecop` constructor argument that was inserted
in the middle, which compiles silently against old positional calls and does the
wrong thing.

### BREAKING API CHANGES

* `nonparametric_grid_size` is a new `FitControlsBicop` and `FitControlsVinecop`
  constructor argument, inserted after `nonparametric_mult`. Positional calls
  written against earlier releases still compile and silently rebind every later
  argument; see the migration guide (#654)

* Rename `Bicop::as_continuous()` to `with_var_types()`, which takes the types
  rather than assuming both continuous and so goes in either direction. The old
  spelling is the default argument: `bc.as_continuous()` becomes
  `bc.with_var_types()` (#777)

* Name the observations `u` on `Bicop::fit` / `select` / the data constructor
  and on `Vinecop::fit` / `select` / the two data constructors, which is what
  every evaluation method already calls them. A C++ caller passing positionally
  is unaffected; a binding that lifts the parameter name (Python, R) sees `u`
  instead of `data` (#781)

* Add a `doc_lint` target, which parses the whole include tree and publishes
  nothing. `FILE_PATTERNS` named a curated list of public headers, so every
  file outside it -- all of `tools_select`, `tools_eigen`, `tools_batch` -- was
  never read, and its comments drifted without the warnings-as-errors build
  noticing. `doc` still publishes exactly what it did (#781)

* Qualify three `EXCLUDE_SYMBOLS` entries that were substrings: `*ace*` matched
  `FitControlsVinecop::get_show_trace` and `set_show_trace`, dropping two public
  accessors from the site and their doc comments from the check (#781)

* Remove `FitControlsVinecop::get_truncation_level`,
  `get_select_truncation_level`, `set_truncation_level` and
  `set_select_truncation_level`, deprecated since 0.3.1. Use the `trunc_lvl`
  spellings. The four had no definitions, so calling one was a link error (#718)

* Remove `Vinecop::select_all` and `Vinecop::select_families`, deprecated since
  0.3.1. Use `select`, which selects the structure unless the object already
  carries one (#718)

* Rename `Vinecop::hessian_avg` to `hessian` and the former `hessian` to
  `hessian_full`, matching the `pdf` / `pdf_full` pair (#679)

* Replace `tools_serialization::triangular_array_to_json` and
  `json_to_triangular_array` with `TriangularArray::to_json()`, a JSON
  constructor, and `to_list()`. The on-disk format is unchanged (#680)

* Delete `misc/tools_bobyqa.hpp`. No public signature changes, but the header is
  gone for anyone including it directly (#685)

* `Vinecop`'s data constructor no longer defaults its `matrix` argument, which
  made `Vinecop(data)` ambiguous (#709)

* The public umbrella header no longer disables Boost's concept assertions.
  Consumers reaching Boost through `vinecopulib.hpp` may see concept diagnostics
  that were previously suppressed in their own translation units (#714)

* `VINECOPULIB_VERSION` is now a plain decimal literal. It was written with
  leading zeros, making it an octal constant, so any consumer comparing against
  it was comparing a different number than it looked like

* Require C++17, CMake 3.14 and Boost 1.75. The installed target is
  `vinecopulib::vinecopulib`; the unqualified name remains as an alias (#711)

* Rename the CMake options to a `VINECOPULIB_` prefix and remove the unprefixed
  `OPT_ASAN`, `CODE_COVERAGE`, `STRICT_COMPILER` and `BUILD_DOC`. Sanitizers now
  default to off, and `-march=native` is behind `VINECOPULIB_NATIVE_ARCH` so the
  default release build is redistributable (#711)

* Remove the `BUILD_SHARED_LIBS` option; use `VINECOPULIB_PRECOMPILED` (#662)

* Eigen is found in CONFIG mode, so a module-mode-only Eigen install no longer
  configures (#658)

### BEHAVIOR CHANGES

* Every discrete `tll` evaluation moves, by up to `1e-9` on the density and
  `9e-10` on the log-likelihood; parametric families are bit-identical (#771)

* `Vinecop::pdf()` is the exponential of a log-space sum rather than a running
  product of edge densities, so its values move at the `1e-15` level (observed
  maximum `1.4e-15` relative across the parity sweep). Downstream bit-for-bit
  comparisons against this library need re-baselining; see BUG FIXES (#770,
  #779)

* `to_pseudo_obs(..., "random")` returns different values for a given seed, and
  every discrete `tll` fit moves with it, because the jitter it applies goes
  through that path. wdm's random tie-breaking assigned its offsets one step out
  of phase, so a tie group of two always came out equal and larger groups lost
  one rank; ranks are now a permutation of `1, ..., n` as intended. Requires the
  wdm bump under BUILD SYSTEM AND DEPENDENCIES (#754)

* `Vinecop::fit` throws when the model has no pair copulas to fit, rather than
  returning and leaving it unfitted, and a model whose structure is truncated at
  zero records the independence fit (`loglik` 0) instead; see BUG FIXES (#752)
* Every `tll` fit changes, continuous and discrete alike. The interpolation
  grid's margins are now balanced and rescaled to a tolerance rather than by
  three fixed sweeps, `hfunc` and `hinv` no longer floor the interpolated
  density at `1e-4`, and the discrete latent sample no longer depends on which
  variable is passed first. Grids, densities, h-functions, `loglik`, `aic`,
  `bic` and `mbicv` all move, so family and structure selection can differ.
  `tll` is the default family; see BUG FIXES (#751)
* The density of a discrete/discrete pair changes where an atom is narrower than
  `5e-5`: the collapsed argument is now the atom midpoint for both h-function
  evaluations, so `pdf`, and any `loglik` over such observations, move by
  `O(atom width)`; see BUG FIXES (#744)

* Every discrete or mixed fit with a nonparametric (`tll`) pair copula changes:
  the fitted grid, density, `loglik`, `aic`, `bic` and `mbicv` all move, so
  family and structure selection can differ. `tll` is the default family, so
  this is the default path for discrete data. Continuous fits are unaffected;
  see BUG FIXES (#739)

* TLL fits change near the boundary of the unit square: the endpoint clamping of
  the interpolation grid was removed, so every `tll` fit differs slightly from
  0.7.3 (#654)

* Kendall's tau of `bb6`, `bb7`, `bb8` and `tawn` changes. Four numerical
  defects in `parameters_to_tau` are fixed, the worst of which returned about
  1e-11 where the true value was 0.33; see BUG FIXES (#713)

* Maximum-likelihood estimates shift in the low digits: BOBYQA is replaced by
  Brent and BFGS (#685)

* `file_to_json` and `json_to_file` now throw on I/O failure instead of failing
  silently, and a `.cbor` extension selects the binary encoding (#684)

* The R-vine structure is stored with the conditioned variable on the diagonal,
  so `get_matrix()`, `get_order()`, `get_struct_array()` and edge orientation
  differ for the same model. Densities and log-likelihoods do not (#702)

### NEW FEATURES

* Evaluate mixed-discrete densities of `tll` pair copulas as exact rectangle
  probabilities on the interpolation grid rather than as differences of four
  `cdf` values, which costs one power of the atom width instead of two: the
  worst relative error at the widths inner vine trees reach drops from `3e-8`
  to `4e-11` (#771)

* Add `Vinecop::logpdf()`, the per-observation log-density, alongside a `logpdf`
  field on the `pdf_full()` result. A vine density is a product of one factor
  per edge, so `pdf()` underflows to `0` in high dimensions or under strong
  dependence while the log-density is still an ordinary double; `logpdf()` is
  the accurate way to obtain it, and `loglik()` sums it (#770)

* Add `"cxi"` as a `tree_criterion`, weighting edges by Chatterjee's xi
  symmetrized as `max(xi(X, Y), xi(Y, X))`. Like `"hoeffd"` it picks up
  non-monotonic dependence, and unlike it, it detects functional relationships
  even when they are not smooth (#754)

* `Vinecop::reorient` and conditioning-aware selection now support truncated
  models. Only the trees a model stores take part in the re-orientation and the
  truncation level is preserved, so `FitControlsVinecop::set_conditioning_set()`
  can be combined with `trunc_lvl`, `select_trunc_lvl` and thresholding; a model
  truncated at zero is independence, and its conditioning variables are moved to
  the tail of the order (#752)

* Add scores, gradient, Hessian and score covariance to `Bicop` and `Vinecop`,
  with `scores_full` and `hessian_full` exposing the per-edge intermediates for
  callers that need several of them (#645, #683, #699)

* Add analytic derivatives of the density and h-functions for every parametric
  family, including the BB families, Tawn and TLL; other families fall back to
  finite differences (#683, #687, #694)

* Add conditional simulation: `Vinecop::simulate_conditional`,
  `FitControlsVinecop::set_conditioning_set` for conditioning-aware structure
  selection, and `reorient` to relabel an already-fitted vine (#696, #697)

* Add conditioning-set overloads to `rosenblatt` and `inverse_rosenblatt`, which
  reorient the vine through non-owning views rather than copying pair copulas
  (#715)

* Accept and document both the expanded `2d` and compact `d + k` data layouts
  consistently across bivariate and vine copula operations, including the
  Rosenblatt transforms and conditional simulation (#729)

* Evaluate copulas with one parameter set per observation: `pdf`, `cdf`,
  h-functions, `loglik`, `simulate` and the derivative methods on `Bicop`, and
  the corresponding `Vinecop` surfaces (#675, #699, #719)

* Add `Vinecop::pdf_full`, returning the density together with the per-edge
  densities and h-functions computed along the way (#669, #699)

* Add `Bicop::get_taildep` and `Bicop::get_beta` for tail-dependence
  coefficients and Blomqvist's beta (#682)

* Allow a user-supplied `tree_criterion` function for structure selection, via
  `set_tree_criterion_function()` and `tree_criterion = "custom"` (#674)

* Add `RVineTrees`, an explicit edge-list view of a structure, with
  `Vinecop::get_trees()` and an `RVineStructure` constructor from it (#698)

* Add a `nonparametric_grid_size` control for the TLL interpolation grid (#654)

* Persist models as CBOR as well as JSON, selected by the file extension (#684)

### PERFORMANCE

* Speed up the bivariate evaluation engine and tighten allocation in the
  derivative cascade (#681)

* Speed up shared Eigen, thread and integration primitives (#689)

* Speed up `tools_stats`: SIMD `qnorm`, the bivariate normal and t kernels,
  pseudo-observations and `BoxCovering` (#690)

* Speed up TLL fitting and evaluation through fused interpolation (#691, #751, #771)

* Speed up vine evaluation and structure selection (#692)

* Compute the Student t score's degrees-of-freedom terms once per call (#693)

* Speed up the `RVineTrees` peel; results are byte-identical (#701)

* Exit structure selection early when the graph is already a tree (#661)

### BUG FIXES

* `Vinecop::fit()` no longer lets the edges of a tree race on the h-functions.
  Each edge reads columns that edges of higher index write, so only the serial
  order gave every one of them the previous tree's values; with more than one
  thread they now read a snapshot of it (#774)

* `ThreadPool::wait()` and `join()` consume the exception they report, so a
  pool that ran a failing job is usable again; it used to rethrow the stale
  exception and silently drop the jobs pushed since. `join()` now stops its
  threads even when a job threw (#774)

* `Vinecop::loglik()` leaves out the observations that have no likelihood
  instead of returning `NaN` for the whole sample, matching `Bicop::loglik()`;
  `aic()`, `bic()` and `mbicv()` follow it. Evaluation is unchanged and still
  propagates `NaN`, which is the house convention: a missing value has no
  density, but it also has no likelihood to contribute. A log-density of
  `-inf` is not a missing value and is kept. The per-observation-parameters
  overload also honors the empty-`u` convention now, reporting the value
  recorded by the fit rather than summing over zero rows and returning `0`
  (#770)

* `Vinecop::loglik()` is finite whenever the log-likelihood is representable,
  and so are `aic()`, `bic()` and `mbicv()`, which route through it. The density
  was accumulated as a running product over up to `d(d-1)/2` edges, so a true
  log-density below about `-745` underflowed to exactly `0` and the
  log-likelihood to `-inf`; the accumulator is now in log space. A genuinely
  zero edge density still gives `-inf`, which is correct. The discrete branch of
  `scores_full()` differenced two densities floored at `1e-20`, so on such a row
  both legs were equal and the score came out `0` rather than wrong-and-visible;
  it now differences the log-densities directly (#770)

* `Vinecop::pdf()` and `logpdf()` do not depend on how many rows they are
  handed, nor on `num_threads`. Past a thousand rows Eigen reaches its
  vectorized logarithm, which rounds differently from the scalar one, so the
  log-space accumulator above had made a batch's own length visible in its
  result; the logarithm and the final exponential are now taken elementwise.
  Measured `2-3%` faster at `d = 5`, `10` and `25` besides (#779)

* `Bicop::parameters_to_tau()`, `parameters_to_taildep()` and
  `parameters_to_beta()` check the shape of their argument, which used to go
  straight to the leaf family and be indexed positionally. `eigen_assert` is
  compiled out of a release build, so a wrong shape read past the end of its own
  storage and an empty matrix dereferenced a null pointer (#761)

* `RVineStructure(mat)` rejects an empty array. Every validity check is vacuous
  at `d = 0`, and `find_trunc_lvl()` then wrapped `d - 1` around and indexed a
  row that does not exist. The guard is unconditional, because `check = false`
  reaches `find_trunc_lvl()` too (#761)

* `Vinecop::set_var_types()` requires one entry per variable. A longer vector
  was rejected but a shorter one was stored and then indexed per variable,
  reading out of bounds on every later evaluation; `Bicop::set_var_types()` has
  always required exactly two (#761)

* `Bicop::get_tau()` returns the limiting value for the Joe copula at
  `theta = 2` instead of `NaN`. Its Kendall's tau,
  `1 + 2 [psi(2) - psi(2/theta + 1)] / (2 - theta)`, has a removable
  singularity there: the bracket and the denominator vanish together, so the
  quotient evaluated to `NaN` at exactly that point and lost most of its
  significant digits nearby. The limit is `1 - psi'(2) = 2 - pi^2/6`, and a
  series expansion now covers a small neighbourhood, agreeing with the closed
  form to about `1e-10` where the direct quotient does not. `theta = 2` is an
  ordinary interior point of the parameter space that a user can specify
  directly or reach from a fit.

* `RVineStructure::struct_array()`, `min_array()`, `needed_hfunc1()` and
  `needed_hfunc2()` throw when the requested tree or edge is not stored, rather
  than reading past the trapezoid. `TriangularArray::operator()` asserts its
  bounds and `assert` is compiled out of a release build, so a truncated
  structure -- which stores only `trunc_lvl` rows -- segfaulted on any tree
  above its truncation. These four accessors are public, so the crash was
  reachable from a few lines of user code in any binding.

* Validate the pair-copula store in the `RVineTrees` constructor rather than
  indexing it blindly: an empty store means independence on every edge, and one
  that does not cover the structure array is an error instead of a read past its
  end. `Vinecop::fit` no longer returns silently when the model has no pair
  copulas to fit; a vine whose structure is truncated at zero now records the
  independence fit (`loglik` 0) rather than staying unfitted (#752)

* Make a `tll` fit a function of the data rather than of the argument order.
  `InterpolationGrid`'s margin normalization ran three row-then-column sweeps,
  which left the second margin exact and the first off by up to 3.3e-2 at
  strong dependence -- so a fitted grid was not a copula density in one
  direction -- and did not commute with transposition. Averaging the two sweep
  orders balances the margins and makes the result exactly equivariant, so
  `Vinecop::select` and a refit on the selected structure now agree to ~4e-15
  where they differed by 7e-2 (#742, #751)

* Draw the discrete latent sample from pseudo-random rather than quasi-random
  numbers, and make it independent of argument order. A low-discrepancy
  sequence is a deterministic near-lattice whose coordinates are negatively
  dependent by construction, so using one as per-observation noise attenuated
  the recovered sample's dependence -- by up to 0.35 in Kendall's tau, and
  asymmetrically, so that `find_latent_sample(u1, u2)` recovered the
  dependence well while `find_latent_sample(u2, u1)` lost a third of it and in
  one case flipped its sign. Since `Vinecop::select` reuses pair copulas in
  either orientation, roughly half the discrete `tll` edges of a vine got the
  degraded draw. The draw remains reproducible, and the two argument orders now
  agree bit for bit (#742, #751)

* Stop `hfunc` and `hinv` from flooring the interpolated density at `1e-4`.
  `pdf` floors at `1e-20` and `cdf` not at all, so on a strongly dependent
  `tll` fit -- where two thirds of the grid can sit below `1e-4` -- the
  h-functions were not the conditional cdf of the density the same object
  reported, by up to 7.5e-5 (#742, #751)

* Collapse a degenerate atom to its midpoint once in `AbstractBicop::pdf_d_d`.
  Both degenerate branches assigned the midpoint to one endpoint and then
  recomputed it from the value they had just written, so the second h-function
  was evaluated at `(a + 3b) / 4` rather than at the midpoint again. `pdf`
  values change for discrete pairs whose atom is narrower than `5e-5`. The
  parity harness now covers the discrete/discrete leaf, which had no case at
  all, so a change there is no longer invisible to it (#744)
  
* Read an empty pair-copula store as independence in the paths that still
  assumed a full one, completing (#729). `Vinecop::reorient` and `get_trees`
  indexed the store out of bounds, `truncate` gave it tree slots holding no pair
  copula at all, which `pdf` then dereferenced, and deserializing a vine written
  without pair copulas threw a JSON type error instead of round-tripping (#743)

* Compute a real discrete density for kernel pair copulas. `KernelBicop`
  overrode `pdf`, `hfunc1` and `hfunc2` to return the continuous quantity at the
  atom midpoint, so the difference quotients in `AbstractBicop::pdf_c_d` /
  `pdf_d_d` were unreachable. The midpoint rule violates
  `sum_atoms c * (u1 - u1^-) = 1` by up to 10% without converging, reached 40%
  per cell, and shifted a three-dimensional discrete vine's `loglik` by 6.5
  (#739)

* Use the latent sample when fitting a `tll` pair copula to discrete data.
  `TllBicop::fit` assigned `find_latent_sample`'s result to `psobs` but fitted on
  `z_data`, which was already built from the jittered ranks, so declaring a
  variable discrete had no effect on the fitted grid at all (#736, #739)

* Report `select_threshold` rather than `select_trunc_lvl` on the
  "Select threshold" line of `FitControlsVinecop::str()` (#735)

* Remove the declaration of `tools_stats::dependence_matrix`, which had no
  definition anywhere in the library, so any call to it failed to link (#735)

* Treat omitted pair-copulas as implicit independence during evaluation of a
  `Vinecop` constructed from a full structure, preventing conditional
  simulation from accessing an empty pair-copula store (#729)

* Fix four numerical defects in `parameters_to_tau`: Tawn's `A''` evaluated to
  `inf * 0` for small psi and cancelled to a negative value elsewhere, its
  integrand peaks away from 1/2 for asymmetric parameters, and the BB7 and BB8
  integrands cancelled to exactly zero near their boundaries (#713)

* Fix the TLL CDF and the two-dimensional integration it relies on (#659, #667)

* Make `inverse_rosenblatt` thread-safe (#712)

* Evaluate a custom tree criterion serially, since a user-supplied callable is
  not required to be thread-safe (#722)

* Fix Wilson's algorithm for random spanning trees (#653)

* Fix a typo in `pdf_d_d` and adjust the threshold for analytical derivatives
  (#664)

* Fix starting parameters for discrete models (#677)

* Handle edge-case parameter shapes in per-row evaluation (#700)

* Include the thread header explicitly where it was relied on transitively
  (#676)

* Synchronize `ThreadPool`: it read the stop flag, the job queue, the busy
  count and the stored exception without holding its mutex, a data race that
  could let a worker exit or `wait()` return with jobs still queued. An
  exception stored by a job now also wakes `wait()` (#764)

* Fix `tools_stats::find_latent_sample`, which counted its sweeps in a
  `uint16_t` against a `size_t niter`: a count above 65535 wrapped to zero and
  the loop never terminated. Results are unchanged (#764)

### BUILD SYSTEM AND DEPENDENCIES

* Require CMake 3.20, with an upper bound of 4.0, and find Boost in CONFIG
  mode only, since `CMP0167` removes the `FindBoost` module. `findHeaders.cmake`
  takes paths apart with `cmake_path()` rather than matching them as text
  (#774)

* Record the dependency include paths in the installed package, so a build
  configured with `-DEIGEN3_INCLUDE_DIR` and friends produces one that a
  consumer can resolve (#774)

* Fix `-DEIGEN3_INCLUDE_DIR=<path>` and `-DBoost_INCLUDE_DIRS=<path>`: either
  skips the matching `find_package`, and the build links Eigen and Boost by
  target name, so that target was never defined. All three dependency paths now
  define the target they stand in for, as `wdm_INCLUDE_DIRS` already did (#774)

* Fix the precompiled build when the source path contains a regex
  metacharacter, such as `vine+copulib`: `findHeaders.cmake` matched
  path-derived patterns as regexes, and generated none of the headers (#774)

* Update the vendored nlohmann/json from 3.9.1 to 3.12.0, now stored verbatim
  instead of reformatted, with the patches that remove its suppressed compiler
  diagnostics re-applied. The on-disk JSON and CBOR formats are unchanged
  (#765)

* Require wdm 0.3.0, for Chatterjee's xi and for the random tie-breaking fix
  (#754)

* Fix `-Dwdm_INCLUDE_DIRS=<path>`, which configured but failed every link with
  `cannot find -lwdm`: the build links wdm by target name, and that target is
  only defined on the `find_package` and FetchContent paths. It is now defined
  for a caller-supplied path too (#754)

* Regenerate the precompiled translation units when the header they are derived
  from changes. The `.ipp` to `.cpp` translation runs at configure time, and
  `CONFIGURE_DEPENDS` on the glob only re-runs it when the set of files changes,
  so editing a header in a `VINECOPULIB_PRECOMPILED` build tree silently linked
  the previous implementation. A CI step now edits an `.ipp` and checks that its
  translation unit follows (#753)

* Modernize the CMake project: `GNUInstallDirs`, a namespaced export,
  `target_compile_features`, an architecture-independent version file,
  `CMakePresets.json`, and appended rather than assigned compiler flags, so
  distribution hardening flags and user `CXXFLAGS` survive (#711)

* Replace the byte-offset arithmetic in the `.ipp` to `.cpp` code generation
  with a regex, and add real dependency edges, so an edited `.ipp` can no longer
  leave a stale generated source behind (#711)

* Reduce Boost to Graph, Math and Random. Odeint, Bimap, Assign, Unordered and
  Concept are gone; `std::optional` replaces the `boost::optional` shim (#711,
  #713, #714)

* Build one test binary plus one per area, make the R parity tests
  parallel-safe, and make R optional behind `VINECOPULIB_R_PARITY_TESTS` (#717)

* Rebuild the CI, release and analysis workflows, with version-consistency,
  header-only-install, benchmark, documentation and clang-tidy jobs, plus
  release automation and a weekly check for a release that was written up but
  never tagged

* Safeguard the vendored `nlohmann_json.hpp` against a newer Xcode (#678)

* Fix several Windows CI issues (#647, #655) and drop the deprecated macos-13
  runner (#663)

### DOCUMENTATION AND TOOLING

* Rewrite the user documentation. Every example is now a `\snippet` of a source
  under `docs/snippets/`, compiled and run in CI, and new pages cover discrete
  variables, conditional simulation, and scores and Hessians. Doxygen runs with
  `WARN_AS_ERROR`

* Publish the website from CI. Every pull request renders the m.css site and
  uploads it as an artifact, and a `v*` tag commits it to `gh-pages`, so the
  published documentation can no longer lag the code (#731)

* Document where the Kendall's tau maps apply. `tau_to_parameters` is available
  only for the one-parameter families in `bicop_families::itau`, notably not for
  `student` (#723)

* Add a benchmark suite, a numerical parity harness and golden-value tests, with
  `benchmarks/README.md` and `scripts/README.md` describing both (#688)

* Add `CONTRIBUTING.md`, `CITATION.cff`, `SECURITY.md`, `CODE_OF_CONDUCT.md`,
  `docs/releasing.md`, and issue and pull-request templates

* Clear the clang-tidy backlog and widen the enabled checks (#710)

* Add `AGENTS.md`, a normative engineering spec for the repository (#672)

* Document per-family parameters, rotations and tail dependence on the
  `BicopFamily` enum, and the property getters and setters that the Python
  bindings extract (#668, #670)

* Seed the RNG-dependent unit tests to remove flakiness (#686)

* Decompose `VinecopSelector` for readability (#695)

* Add a ThreadSanitizer CI job, and one covering what the build system
  promises users. `VINECOPULIB_SANITIZERS` adds the address and UB sanitizers,
  neither of which sees a data race (#774)

* Add a codespell-based spelling and prose check, run in CI and available as a
  pre-commit hook: `en-GB_to_en-US` enforces American English, and
  `.codespell-prose.txt` bans a list of filler terms. Also fixes the typos and
  British spellings it surfaced across the headers and documentation (#762)

* Enforce the clang-format style in CI (#646, #649)

* Fix documentation typos and the mBIC formula (#660, #665, #703, #716)

* Report only actionable CodeQL results: Eigen now installs and resolves
  outside the workspace, so its own findings are no longer attributed to this
  repository, and the two query classes that cannot be satisfied here are
  excluded through a config file (#764)

## vinecopulib 0.7.3 (April 23, 2025)

### BREAKING API CHANGES

* The `mst_algorithm` option to `FitControlsVinecop` has been renamed to `tree_algorithm` to
  allow for alternative spanning tree algorithms (#637).
* `tree_algorithm`'s default value is now `"mst_prim"` instead of `"prim"`, and `"mst_kruskal"`
  replaces `"kruskal"` (#637).
* The CMake option `VINECOPULIB_BUILD_SHARED_LIBS` has been changed to `VINECOPULIB_PRECOMPILED`
  to better reflect its purpose (#641).

### NEW FEATURES

* Allow for random spanning trees as alternatives to the MST-based structure selection using
  `tree_algorithm` in `FitControlsVinecop` with `"random_weighted"` or `"random_unweighted"`
  (#637).

### BUG FIXES

* Decouple edge insertion from criterion computation in `VinecopSelector` to fix randomness
  issues in structure selection when using multiple threads (#640)

## vinecopulib 0.7.2 (March 7, 2025)

### BUG FIXES

* More build system updates by @jschueller (#633)

* Fix deprecation warning in json header (#634)

* Fix TLL speed issues related to FFT (#635)

## vinecopulib 0.7.1 (January 15, 2025)

### NEW FEATURES

* Add `allow_rotation` option to `FitControlsBicop` and `FitControlsVinecop`
  to allow for the rotation of the pair copulas (#628).

* Add a `FitControlsConfig` struct to create flexible and yet safe constructors
  for `FitControlsBicop` and `FitControlsVinecop` (#629).

### BUG FIXES

* Restrict parameter range for fitting Tawn copulas; fix handling of their 
  shape/argument order (#620).

* Compute and save loglik/nobs in `Vinecop::fit()` (#623)

* Disable unwanted compiler output related to BOOST_CONCEPT checks (#624)


## vinecopulib 0.7.0 (January 2, 2025)

### NEW FEATURES

* Use analytical derivatives in discrete pdf/hfuncs (#572)
* Allow for alternative for `"prim"` vs `"kruskal"` in MST-based model selection (#577)
* Improve the dependencies install script to use it in other projects (#576)
* Add tawn copula (#579)
* Improve doc (#580, #585, #607)
* Allow for the discrete Rosenblatt transform (#581)
* Add `Vinecop::fit()` (#584)
* Improve `Bicop::str()` (#588) and `Vinecop::str()` (#589)
* Properly handle discrete variables for the TLL family (#597)
* Weighted pseudo-observations (#602)
* Cross-platform random numbers and add seeds options to `to_pseudo_obs` (#603)
* Improve performance by
    * aligning with the `R` defaults (e.g., `BOOST_NO_AUTO_PTR`, `BOOST_ALLOW_DEPRECATED_HEADERS`, `BOOST_MATH_PROMOTE_DOUBLE_POLICY=false`, `std::string nonparametric_method = "constant"` for the TLL instead of `"quadratic"`, `-O3 -march=native` compiler flags) and add benchmarking example (#592, #611, #613),
    * using `Eigen` element-wise operations instead of `boost` whenever possible (#598, #612),
    * using binary search in the TLL for `get_indices` (#613).

### BUG FIXES

* Improve stability in BB7 PDF (#573)
* Revamped CI/CD pipeline, tests discoverable by CTest, boost version on windows (66cf8b0)
* Fix ASAN issues (#583)
* Fix interface includes and other CMake issue (#586, #599, #601, #608, by @jschueller)

## vinecopulib 0.6.3 (Februrary 20, 2023)

### BUG FIXES

* Replace bitwise ops on boolean operands (#563)

* Handle `NaN`s in `to_pseudo_obs()` (#566)

* Replace calls to `sprintf` in boost libraries (#565)

## vinecopulib 0.6.2 (August 24, 2022)

* updated cmake setup (#549)

* improved documentation (missing data and Rosenblatt transforms)

* better parallelization when there is a small number of edges (#555)

## vinecopulib 0.6.1 (July 13, 2021)

### BREAKING API CHANGES

* refactored serialization using `nlohmann::json` instead of `boost::property_tree` (#539):

    * `to_json` and `to_ptree` methods of both `Bicop` and `Vinecop` objects
    are respectively renamed as `to_file` and `to_json`

    * internal structure of the serialized objects is changed (i.e., not
    possible to read the old files with the new functions)

### BUG FIXES

* use `num_threads` in recursive calls to the inverse Rosenblatt (#535)

* force TLL to be nonnegative (#532)

* fix number of parameters for TLL (#530)

* fix bugs in `Vinecop` print methods (#544)

## vinecopulib 0.5.5 (November 23, 2020)

### BUG FIXES

* fix little bug in copula selection based on mBIC (#527)

* stabilize BB7 copula pdf (#526)

* fix threshold selection for (near-)independent data (#523)

* fix `Vinecop::select()` for 1-dimensional models with discrete variables (#521)

* fix user-visible variable types messed up in `Bicop::flip()` (#519)

## vinecopulib 0.5.4 (September 30, 2020)

### BUG FIXES

* fix uninitialized number of parameters for TLL family (#515)

* fix Kendall's tau of Frank copula for par \<= 3 (#513)

* fix `Vinecop::pdf()` when discrete variables are present (#514)

## vinecopulib 0.5.3 (August 11, 2020)

### NEW FEATURES

* allow 1-dimensional models (#499)

* make AIC default selection criterion (#502)

### BUG FIXES

* make Bicop/Vinecop objects indepent of copied-from-objects (#503)

* enforce parameters bounds in tau_to_parameters for Archimedean families (#507)

## vinecopulib 0.5.2 (May 7, 2020)

### NEW FEATURES

* `str()` methods for `FitControlsBicop` and
  `FitControlsVinecop` (#494)

### BUG FIXES

* fix documentation (#482, #493)

* fix bug in `RVineStructure::simulate()` (#492)

* fix tll family with comonotonic data (#491)

* fix weights handling in family preselection (#490)

* fix archimidean h-functions near independence (#488)

* safety net for NA structure weights (#487)

* fix code qix quality issues (#486)

* fix `Vinecop::str()` (#484)

## vinecopulib 0.5.1 (November 25, 2019)

### BUG FIXES

* fix out of range bug for weighted TLL influence when sample size is small
  (#479).

## vinecopulib 0.5.0 (November 25, 2019)

### NEW FEATURES

* modelling discrete variables with bivariate or vine copulas. (#454)

* selection of partially specified R-vine structures. (#457)

* convenience classes `DVineStructure()`/`CVineStructure()` for D- and
  C-vine structures. (#464)

* new criterion for tree selection: `"joe"` corresponds to -log(1-r^2),
  where r is the pairwise partial correlation. (#426)

* random sampling of R-vine structures. (#429)

* (de)serialization methods `to/from_ptree/json()` for `RVineStructure`
  objects. (#435)

* some improvements in memory efficiency. (#460)

### BREAKING API CHANGES

* `Vinecop` ctors: interchanged order of `structure` and `pair_copulas`,
  removed unpopular versions, new argument `var_types`. (#465)

* removed `tools_stats::simulate_uniform(n, d, seeds)` to avoid implicit
  conversion. (#430)

* `calculate_npars()` becomes `get_npars()`. (#431)

* by default, `RVineStructure::get_struct_array()` and
  `RVineStructure::struct_array()` objects return the structure array in the
  original order (as opposed to natural order). An additional argument is
  available to ask for the old behavior. (#437, #439)

* removed `TriangularArray<T>::operator[]` to access columns.
  `TriangularArray`s are now stored row-major and provide a new constructor
  `TriangularArray<T>(std::vector<std::vector<T>> rows)`. (#433)

### BUG FIXES AND OTHER IMPROVEMENTS

* better support for 0-truncated structures. (#462)

* prevent 0/0 in normalization of `BicopFamily::tll` fits. (#463)

* use `std::shufle()` instead of `std::random_shuffle()` to remain\
  C+17-compliant. (#451)

* ensure consistency in manually created `Bicop(BicopFamily::tll, ...)`,
  with fitted versions. (#446)

* fixed order of ranks in `to_pseudo_obs(.., "first")`. (#469)

* safer computation of multivariate normal cdf. (#475)

## vinecopulib 0.3.2 (July 3, 2019)

### NEW FEATURES

* new `Vinecop::str()` method (#420)

* enhanced extensibility of `RVineStructure`, `Vinecop`, and
  `VinecopSelector` classes and  (#419)

### BUG FIXES

* fix interval adjustment for Brent parameter optimization (#414)

* clean up includes to improve build times (#412)

* better printing for tll family (#415)

* fix batches when `num_threads = 0` (#418)

## vinecopulib 0.3.1 (April 5, 2019)

### NEW FEATURES

* refactoring for enhanced extensibility of the class `Vinecop` (#407)

* add an `str` method to `RVineStructure` (#406)

* simplify algorithms by reversing definition of natural order (#387)

* improve selection of truncation level (#373)

* add truncate methods for `TriangularArray`, `RVineStructure` and `Vinecop`
  (#372)

### DEPRECATED FUNCTIONS

* `FitControlsVinecop` methods like `get_truncation_level()` are now
  deprecated in favor of the shorter `get_trunc_lvl()` versions.

### BUG FIXES

* fix triangular array print method (#405)

* fix potential nan when using Kendall's tau inversion to fit (#403)

* stabilize clayton pdf close to independence (#402)

* fix warning-generating typos in the tests (#391)

* fix deprecated warnings from gtest (#390)

* initializer list constructor for `VinecopSelector` (#384)

* fix baseline criterion in `Bicop::select()` (#382)

* use the `trunc_lvl` of `vine_struct` in `select_families` (#380)

* fix incompatible size (#378)

* remove definitions of `pairwise_rho` and `pairwise_hoeffd` (#375)

* fix windows warnings (#371)

* use `std::log()` (#370)

## vinecopulib 0.3.0 (August 9, 2018)

### NEW FEATURES

* new function `Vinecop::rosenblatt()` for computing the Rosenblatt
  transformation (#367).

* faster algorithms for nonparametric copulas based on bilinear interpolation
  (#357).

* refactor vine structures and related algorithms with triangular arrays to
  improve efficience of truncated models (#347, #354, #365).

* improve random number generation: allow for seeds and quasi-random
  numbers (#342, #356).

* improved parallelization for fitting vine copula models (#338, #344).

* parallelized versions of many algorithms including pdf, cdf and simulation
  (#339, #363).

* allow weights for observations (#336).

### BUG FIXES

* fix cdf of StudentBicop (#353).

* improve numerical stability (#345, #350).

* fix gcc-8 warning (#340).

## vinecopulib 0.2.8 (May 4, 2018)

### NEW FEATURES

* new getters for Kendall's tau (#319).

* log-likelihood as a new data member for AbstractBicop and Vinecop
  (`loglik_`), initialized as NAN and set by fitting
  routines like `fit` and `select` (#327).

* new getters for the log-likelihood (#327).

### BUG FIXES

* fix truncation of pdf values (#320).

* use increased search interval for parameter estimation when initial fit is
  unreasonable (#322).

* ensure that boundaries are respected for Joe's `hinv` methods (#323).

* improve numerical stability by more restrictive parameter bounds for Joe
  and BB7 copulas (#324, #325).

* bandwidth adjustment for family `"tll"` (#326).

## vinecopulib 0.2.7 (March 1, 2018)

### NEW FEATURES

* new criterion for tree selection `"mcor"` (#309).

### BUG FIXES

* fix bandwidth scaling for family `"tll"`(#309).

## vinecopulib 0.2.6 (February 22, 2018)

### NEW FEATURES

* add checks for data in (0, 1) (#305).

* add scaling by `mcor` to estimate the bandwidth of `TllBicop` (#302) .

* add mBICV to select the truncation level and threshold (#304).

### BUG FIXES

* improve Windows build (#301, #302).

* fix `hoeffd` in `calculate_criterion` (#297).

## vinecopulib 0.2.5 (January 14, 2018)

### NEW FEATURES

* speed up vine copula algorithms by pre-computing information related to
  the vine structure (#292).

* the selected threshold parameter can be returned from the `Vinecop`
  object (#290).

### BUG FIXES

* fix storage order of pair copulas when structure is fixed (#289).

* fixed selection algorithm for threshold and truncation level (#290, #294,
  \#295).

## vinecopulib 0.2.4 (December 29, 2017)

### BUG FIXES

* adapt Vinecop's `simulate()` and `pdf()` to truncated vines (#279)

* make bb8 lower bound ensure feasible computations in `parameters_to_tau()`
  (#278 and #280)

* default initialize Rcout (#277).

## vinecopulib 0.2.3 (November 18, 2017)

### NEW FEATURES

* faster implementation of Archimedean pdfs (#274).

### BUG FIXES

* add safeguards for estimation of `Bicop`/`Vinecop` objects with
  insufficient data (#273).

* fix segfault issue in completing a truncated vine fit (#272).

* make `par_method = "itau"` respect the parameter bounds (#271).

## vinecopulib 0.2.2 (November 9, 2017)

### NEW FEATURES

* allow `"loglik"` as selection criterion (#267).

### BUG FIXES

* make interpolation grid symmetric around (0.5, 0.5) again (#268).

## vinecopulib 0.2.1 (November 7, 2017)

### NEW FEATURES

* faster vine copula estimation and selection by parallelizing further
  sub-routines (#259).

* enhanced cross-platform compatibility and addition of a `STRICT_COMPILER`
  option for gcc (#261).

* increased precision of maximum-likelihood estimators (#264).

### BUG FIXES

* made arguments of pairwise dependence measures consistent (#258).

* fixed `itau` estimation method for Frank copulas (only allowed for positive
  parameters) (#263).

## vinecopulib 0.2.0 (October 30, 2017)

### LIBRARY TYPE

* library is now header only by default (#246), with an option to compile it
  as a shared library (#249).

### DEPENDENCIES

* removed dependency on `NLopt` (#239).

### NEW FEATURES

* NA handling (#237, #238).

* parallelized selection/estimation of (pair-) copulas (#240).

* efficient storage and fitting of truncated vines (#248).

* Brent line search for (profile-) maximum-likelihood estimation of one-
  parameter families (#255).

* more restrictive parameter bounds for Archimedean families, ensuring their
  numerical stability (#256).

### BUG FIXES

* error thrown whenever `Vinecop` or `Bicop` constructors are called with
  datasets containing a single row (#251).

* ensure `const` correctness of `Vinecop` and `Bicop` member functions (#225).

* made order of inverse Rosenblatt consistent for d = 2 and d > 2 (#232).

* fixed bug in interpolation near upper right corner (#233).

* interpolation grid is now symmetric around (0.5, 0.5) (#234).

* stabilized quadratic tll estimator near zero (#235).

* stabilized Archimedean pdfs (#256).

## vinecopulib 0.1.0 (August 23, 2017)

### NEW FEATURES

* read/write `Bicop` and `Vinecop` objects (#205) using
  `boost::property_tree::ptree` with `to_ptree()`, `to_json()`, and
  constructors taking `const char   *filename` or a
  `boost::property_tree::ptree` for both classes.

* sparse selection of vine copulas (#206) using new data members in
  `FitControlsVinecop`:
      _`bool select_truncation_level` whether the truncation is selected
       automatically.
      _ `bool select_threshold` whether the threshold parameter is selected
       automatically.
      \* `double threshold` sets a fixed threshold parameter.

* local likelihood estimators (#216) have been implemented by refactoring the
  `tll0` family into a more general `tll` family, where approximations of
  degrees zero, one and two can be fitted by setting the new
  `std::string nonparametric_method` data member of `FitControlsBicop`
  respectively as `constant`, `linear` and `quadratic` (default).

* Kendall's tau (#211) and normalization (#215) for kernel estimators.

* support for clang compiler on linux (#201, #202, #203).

* option to omit R-vine matrix check in `Vinecop` constructors (#198).

### BUG FIXES

* replacing throw `std::string` with throw `std::runtime_error` in
  `tools_opimization.cpp` (#204).

* ensure valid starting parameters in `Bicop::fit()` (#209, #210).

* fix appveyor and travis problems (#208, #212, #213).

## vinecopulib 0.0.3 (June 7, 2017)

### NEW FEATURES

* new functions `Bicop::cdf()` and `Vinecop::cdf()` for evaluating the
  cumulative distribution function of bivariate and vine copulas (#177, #189).

* the constructor of the `RVineMatrix` class now checks whether it is
  provided with a valid R-vine matrix (#192).

* extended documentation to build the library under Windows (#188).

* extended continuous integration tests for Windows (#150, #169).

### BUG FIXES

* vinecopulib.dll is installed to `lib/` instead of `bin/` (#149).

* more pleasing and portable formatting of error messages (#147, #156, #159,
  \#165).

* fixed bugs in `Bicop::select()` caused by `0`s and `1`s or unsufficient
  data (#173, #180).

* fixed compatibility issue with CMake 3.8 (#167).

* fixed uninitialized memory issues on Windows (#169).

## vinecopulib 0.0.2 (March 31, 2017)

### MAJOR CHANGES

* all `tools_xxx` namespaces are no sub-namespaces of `vinecopulib` (#130).

* header files are encapsulate in an addtional `vinecopulib/` folder, i.e.,
  `include/vinecopulib/subdir/file.hpp` (#126).

* removed abitility to extract the git revision (#124).

* new header `misc/tools_interface.hpp` where interface-specific behavior
  can be defined (for example, a custom version of `std::cout`) (#136).

### BUG FIXES

* fix `mat.array() = 0` error on some compilers (#131).

* add missing `<exception>` header (caused errors on not fully C++11
  compliant compilers, #139).

## vinecopulib 0.0.1 (March 29, 2017)

Initial release.
