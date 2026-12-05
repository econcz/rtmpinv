# rtmpinv 3.1.0

Version 3.1.0 implements the changes of pytmpinv 5.1.0 (the per-cell
stopping rule of the reduced model) and requires rclsp 3.1.0 (as pyclsp
5.1.0).

## Added
* Reduced model: the result elements `converged`, `TRUE` if the sweeps met
  their stopping rule within `sweep_limit`, every block fit of the last
  sweep converged and no cell was replaced, and `check`, a list with
  `change` (the stopping criterion of the last sweep) and `residual` (the
  largest residual of a total or known value of `x`), each in units of its
  tolerance; `NULL` in the full model.

## Changed
* Requires rclsp ≥ 3.1.0 (componentwise tolerances, connected blocks,
  range-safe norms; see its NEWS).
* Reduced model: the warning at `sweep_limit` reports the largest change of
  a cell in units of its tolerance (and times q/(1 − q) of a slow
  contraction) instead of the absolute change.
* Documentation: the Lasso table (α = 0) of README Example 4 is one of many
  tables with the same, smallest L1 distance to the anchor (6.8889, also
  attained by the Elastic Net and Ridge tables), and the solver returns one
  of them; the README now says so, instead of suggesting that α = 0 selects
  a different fit. Found in an external review (of pytmpinv).
* Documentation and tests for the CRAN submission: the "Dense matrices"
  limitation of `?tmpinv` writes the products of m and p as in the rest of the
  page (Markdown had set them in italics); the description of `S` is reworded
  to fit the PDF manual; the reference in DESCRIPTION has the form
  `Bolotov (2025) <doi:...>`; the tests require rclsp ≥ 3.1.0 instead of major
  version 3 and no longer use `F` as a variable name.

## Fixed
* Reduced model: the sweeps stopped when the largest change of a cell was
  below `tolerance`·max|x|, a tolerance of the largest cell, so that small
  cells next to large ones could stop far from the fit, without a warning:
  the 4 × 4 table diag(10⁸, 1, 1, 1) with its diagonal known, x ≥ 0 and
  `reduced = c(3, 3)` stopped after 22 sweeps at 0, 0.22 and 0.22 on the
  unit diagonal instead of 1, while the unit cells still moved by up to 0.5
  per sweep (with `tolerance = 1e-12`, after 45 sweeps at 0.99995). The
  sweeps now stop when the change of every cell is at most `tolerance` times
  its own scale (the larger of |x_ij| and the terms |b_k| + Σ|x| of its
  smallest row, column or known value) plus a rounding floor
  30·eps·max(‖b‖₂, max|x|), and, while they contract steadily by a factor q
  (0.5 ≤ q < 1), when the change times q/(1 − q), the distance it can leave
  to the fit, is; such a contraction is extrapolated along the last sweep by
  q/(1 − q) (clipped to the bounds, undone if the next sweep moves the table
  more). The table above is now met to 2·10⁻⁹ after 27 sweeps (27 sweeps
  also in units of 10⁻⁹, 10⁶ and 10¹⁶⁰ and with an upper bound of 2·10⁸,
  as in pytmpinv 5.1.0), and README Example 5 takes 22 sweeps instead of 35
  (known values met to 6.0·10⁻¹⁰ instead of 1.1·10⁻⁷). In pytmpinv 5.1.0,
  on 654 reduced-model fits (random tables with mixed magnitudes, units,
  signs, bounds, repeated known cells and inconsistent totals), the fits
  whose totals or known values differ from those of the full model by more
  than 100 times `tolerance` times their terms without a warning fell from
  278 to 2 (both with `converged` `FALSE`). Found in an external review (of
  pytmpinv).
* Reduced model: when the sweeps stop, every total and known value of the
  table is checked against sqrt(`tolerance`) times its terms plus 4 times
  the tolerances of its cells; if one is unmet while the row and column
  totals agree (their sums differ by at most the smallest tolerance of a
  total), a warning is issued (known values or bounds that conflict with
  the totals, or sweeps that stopped far from the fit). Totals that disagree
  cannot be met by any table and are fitted by least squares, as in the
  full model, without a warning.
* A complex side of `bounds` (e.g. `c(0, 2+7i)`, also in a list or a data
  frame) signals the `tmpinvError` "bounds must be real, not complex."
  instead of a less specific one (`list(0, 2+7i)` signaled a length
  mismatch). In pytmpinv, a NumPy complex scalar was made real. Found in an
  external review (of pytmpinv).

# rtmpinv 3.0.1

Version 3.0.1 fixes the defects found in an external review of version 3.0.0
(as pytmpinv 5.0.1).

## Changed
* Documentation: the README, the help pages (roxygen) and the comments were
  fact-checked and restyled (shorter paragraphs and lists); the code, the
  comments and the examples are wrapped at 80 characters. No change in
  behavior.

## Fixed
* Reduced model: `r` > 1 with more than one block raises an error. Every
  block fit built its residual slacks from its own model rows given the
  other blocks, so that the sweeps did not minimize a common objective: a 4
  × 4 table with unit totals, a known unit diagonal and x ≥ 0, whose only
  solution is the identity, gave 0.625 on the diagonal with every block
  *'optimal'*. With one block, `r` > 1 is kept (the result equals the full
  model). Found in an external review.
* Reduced model: the sweeps stop when the largest change of a cell is below
  `tolerance`·max|x| (`tolerance` for a zero table) instead of
  `tolerance`·max(1, max|x|), which stopped a table in units of 10⁻⁹ after
  one sweep (a row error of 1.875 after the conversion back); the threshold
  scales with the magnitude of the table, which fixes the premature stop in
  small units (the number of sweeps can still change with the units, and for
  0 < α < 1, the elastic-net estimate of Step 2 depends on the units, in the
  full model as well, since its L1 and L2 terms scale differently). Found in
  an external review.
* A 3-D array `M` raises an error ("M must be a numeric matrix.") instead of
  being flattened into one column. Found in an external review.
* Requires rclsp ≥ 3.0.1 (the bound tolerance of the first step).
* Documentation: the reduced model converges toward a least-squares fit of
  the full problem with `r` = 1 if every block keeps the nonzero singular
  directions needed for its least-squares update (`rcond` is applied to each
  block separately); `fixed` is the final working set of the first step.
* Documentation: the sweeps of the reduced model converge toward a
  least-squares fit of the full problem if every block keeps the nonzero
  singular directions needed for its least-squares update (as with the
  default cutoff); with a cutoff `rcond`, applied to each block, the fit
  depends on the partition `reduced`. The relative stopping threshold fixes
  the premature stop in small units, but the number of sweeps can still
  change with the units. Found in a second external review.

# rtmpinv 3.0.0

Version 3.0.0 implements the methodology of pytmpinv 5.0.0 (the Python
implementation of TMPinv) and of pyclsp 5.0.0 (through rclsp 3.0.0), which
enforces bounds on the unknowns exactly.

The preparation of version 3.0.0 — code changes, tests and documentation —
was assisted by Claude (Anthropic), an AI assistant.

## Added
* Runnable examples on the help page of `summary.tmpinv()` (full and reduced
  model). Found in an external review.
* `zero_diagonal = "exact"`: sets the bounds of the diagonal cells to
  `c(0, 0)`, so that the diagonal is exactly zero (in the full and in the
  reduced model); a `tmpinvError` is signaled if the bounds of a diagonal
  cell exclude 0 or for another string. `zero_diagonal = TRUE` keeps its
  meaning (soft model rows x_kk = 0).
* Native bounds: the cell bounds (one pair per cell, as normalized by
  `tmpinv()`) are passed to `rclsp::clsp(bounds = ...)`, block-wise in the
  reduced model (previously, `bounds` were removed from the arguments passed
  to `clsp()`).
* `slack_sign` argument: restricts the slacks of `S` to be >= 0 (ignored in
  the reduced model); `NULL` (default) means `TRUE` if `S` is supplied.
* `sweep_limit` argument (default 100): the maximum number of block sweeps
  of the reduced model; a warning is issued if the sweeps do not converge
  within it, and a `tmpinvError` is signaled if it is < 1.
* `sweeps` element of the result: the number of block sweeps of the reduced
  model (`NULL` in the full model).
* `replaced` element of the result: logical m x p matrix of the cells set to
  `replace_value`.
* `call` element of the result (the matched call), printed by `print()`.
* Pass-through of all arguments of `rclsp::clsp()` via `...`, documented:
  `Z`, `rcond`, `scale` and CVXR solver arguments (e.g. `solver =`), besides
  the explicit `r`, `final`, `alpha`, `tolerance` and `iteration_limit`.
* Bounds given as `NA`, `NaN` or `Inf`/`-Inf` denote an unbounded side; bounds
  as an (m p) x 2 matrix or data frame, as a list of pairs (a pair may be a
  list such as `list(0, NULL)`) and as a single pair are accepted; malformed
  bounds (wrong length or shape, non-numeric values, low > high, low = Inf,
  high = -Inf) signal a `tmpinvError`. pytmpinv's fix "a tuple of bound
  pairs was treated as a single pair" does not apply to R, where a list of
  pairs was already read as one pair per cell.
* All errors are conditions of class `c("tmpinvError", "error",
  "condition")` (documented in `?tmpinvError`), with the messages of
  pytmpinv's `TMPinvInputError`; invalid arguments of CLSP signal a
  `clspError` of rclsp.
* Validation in the reduced model: grouped totals (`i` or `j` > 1) signal a
  `tmpinvError` instead of failing in CLSP.
* `summary(object, i = NULL)` with an explicit block index `i` (1-based).
* Test suite: 29 tests, 28 of them ported from pytmpinv 5.0.0 (all but its
  check of non-numeric NumPy inputs, which is replaced by a check of
  `replace_value`; references computed with
  base R and rclsp, including the
  equivalence of the bounded first step with an independent bounded
  least-squares solution of the canonical system, and fault injection with a
  mocked first step).
* README with a description of the method, seven runnable examples with
  their output, a user reference, warnings and troubleshooting, limitations,
  the R-specific differences, a cross-check against pytmpinv 5.0.0 and
  citation.

## Changed
* Error messages end with a period ("M and b_val must have the same number
  of rows: ... vs ....", and through rclsp 3.0.0). Found in an external
  review.
* Bounds are enforced exactly by CLSP: by bounded-variable least squares
  (verified by the KKT conditions, with a CVXR fallback) in Step 1 and as
  constraints in Step 2. Out-of-bound values can no longer occur in a CLSP
  estimate, also in the reduced model.
* `replace_value` applies only to the cells of a full or block model whose
  bounded Step 1 did not converge (`model$status$step1` starting with
  "not converged") and to the cells that violate their bounds by more than
  `tolerance` after the symmetrization (`symmetric = TRUE` with asymmetric
  bounds). `NULL` now means "no replacement". With `symmetric = TRUE`, the
  replaced cells are mirrored, so that `x` stays symmetric.
* `S` is validated against the number of totals, `length(b_row)` +
  `length(b_col)` (previously m + p plus the internal bound rows), and its
  slacks are signed by default (`slack_sign = TRUE` when `S` is supplied),
  so that S_kk = +1/-1 makes a total a "<="/">=" condition on its feasible
  side, as documented.
* Reduced model: the full problem is solved by block-coordinate
  (Gauss-Seidel) sweeps. Each block is fitted by CLSP with the other blocks
  fixed, i.e. with the row and column totals minus the current sums of the
  other blocks, its known values and its bounds (as CLSP bounds instead of
  additional constraint rows), without slacks; the sweeps start from the
  minimum-norm table of the totals (with the known values, clipped to the
  bounds) and stop when the largest change of a cell is below `tolerance` *
  max(1, max |x|). They converge toward a least-squares fit of the full
  problem (not necessarily the minimum-norm one); a sweep costs one CLSP fit
  per block. `model` holds the block fits of the last sweep, and `replaced`
  refers to them; `S` and `slack_sign` are ignored.
* `alpha` is a single value in [0, 1] and `NULL` means alpha = 1 (rclsp
  3.0.0); `rcond` is a cutoff on the singular values of A Z (rclsp 3.0.0);
  `final` defaults to `NULL` (`TRUE`), and the defaults of `rcond` and
  `scale` are those of rclsp.
* `x` is a copy of the CLSP estimate when cells are replaced, so that
  `model$x` keeps the unreplaced estimate.
* `print()` shows the call, the type of the model (blocks and sweeps of a
  reduced model), `x`, the replaced cells and the statuses of the fit(s).
* Documentation: the totals, known values and soft zero-diagonal rows are
  described as least-squares rows, together with the exact enforcement of
  the bounds, the meaning of Step 2 and the block sweeps of the reduced
  model; the examples use row-major known cells.
* Imports: `rclsp (>= 3.0.0)`; Suggests: `testthat (>= 3.1.7)`.

## Fixed
* `reduced` and `sweep_limit` were converted with `as.integer()`, which
  truncated `reduced = c(3.9, 3)` and `sweep_limit = 1.9` and converted
  complex values, strings, dates and `TRUE`; a function as `sweep_limit`
  signaled "cannot coerce type 'closure' to vector of type 'integer'".
  They are now checked as in pytmpinv: `reduced` must be a pair of whole
  numbers ("reduced must be a pair of whole numbers (rows, columns), each
  >= 3."; "Each reduced block must be at least (3, 3) ..." for a smaller
  one), and `sweep_limit` in the reduced model a positive whole number
  ("sweep_limit must be a positive whole number.", which replaces
  "sweep_limit must be at least 1."); a `sweep_limit` above
  `.Machine$integer.max` (`1e300`, rejected before) is used as
  `.Machine$integer.max`. The README no longer says that pytmpinv
  converts `reduced` with `int()`. Found in an external review.
* A class whose `as.double()` method fails signaled its own error in
  `as.numeric()`; `b_row`, `b_col` and `b_val` now signal a `tmpinvError`
  ("b_row must be a numeric vector."), and `M` "M must be a numeric
  matrix.", as in rclsp and rlppinv. Found in an external review.
* `tolerance = NULL` gave an `NA` replacement mask, and `print()` signaled
  "missing value where TRUE/FALSE needed" (in the reduced model,
  `tolerance = "a"` warned "NAs introduced by coercion"); an `S` without
  columns (`matrix(numeric(), 4, 0)`) warned "no non-missing arguments to
  max"; dates and times became their days or seconds since 1970.
  `tolerance = NULL` is now the default, an invalid `tolerance` signals the
  `clspError` of rclsp in both models, an `S` without columns is
  `S = NULL`, and a `Date`, `POSIXct`, `POSIXlt` or `difftime` as `b_row`,
  `b_col`, `S`, `M` or `b_val` signals a `tmpinvError` ("b_row must be
  numeric, not a date or time (convert it to numbers explicitly)."). Through
  rclsp 3.0.0, a vector of solvers signals a `clspError` instead of "the
  condition has length > 1", and Step 2 stays in the subspace of `Z`. Found
  in an external review.
* Totals of more than one dimension were flattened (`b_row = array(0, c(2,
  2, 2))` gave an 8 x 2 table), factors became their level codes
  (`b_row = factor(c("red", "blue"))` gave the row totals 2, 1), `i = 1e300`
  signaled "invalid 'length.out' value" and a data frame as
  `zero_diagonal` a coercion error ("'length = 2' in coercion to
  'logical(1)'"); they now signal a `tmpinvError` ("b_row must be a vector
  (or a matrix of one row or column), got shape (2, 2, 2).", "b_row must be
  numeric, not a factor.", "i and j are too large: the table would have
  more than 2147483647 cells.", "zero_diagonal must be TRUE, FALSE or
  \"exact\"."). Through rclsp 3.0.0, the bound tolerance of Step 1 and the
  equality rows of Step 2 follow the units of `A` as well as those of `b`
  (tables, whose `A` is of 0/1, were not affected), the Lasso example of
  the README (alpha = 0, a non-unique minimizer) now returns another
  solution with the same objective, and `iteration_limit = 1e300` is stored
  as `.Machine$integer.max`. The README notes that an abbreviated argument
  name matching several arguments (e.g. `tmpinv(b = ...)`) signals R's own
  error "argument 1 matches multiple formal arguments", since R matches the
  names before `tmpinv()` runs. Found in an external review.
* `summary(object, i)` of a reduced model converted `i` with
  `as.integer()` before checking it: a function, an environment, a list
  containing a function or an unevaluated expression signaled an internal
  R error ("cannot coerce type 'closure' to vector of type 'integer'"),
  and `TRUE`, `"1"`, `list(1)`, `1+0i` and `factor(1)` were accepted as
  block 1; `i` must now be a single numeric (not logical) whole number in
  1..`length(model)`, else a `tmpinvError` ("i must be in 1..6 for reduced
  model."). Found in a rerun of an external stress test.
* A function, an environment or a pairlist as `S`, and a function or an
  environment as `b_row`, `b_col`, `b_val` or `reduced`, signaled internal
  R errors ("cannot coerce type 'closure' to vector of type 'any'"); they
  now signal a `tmpinvError` ("S must be a numeric matrix.", "reduced must
  be a numeric vector."). Through rclsp 3.0.0, bounds that no Step 2
  minimizer can reach (e.g. 1e12) are no longer passed to the solver.
  Found in a rerun of an external stress test.
* The README notes that the effect of 0 < alpha < 1 depends on the units
  of the table (see the limitations of rclsp). Through rclsp 3.0.0, a
  matrix, a list of vectors or logical values as the candidates `alphas`
  of `rclsp::cv_alpha(result$model)` signal a `clspError` (previously
  flattened or read as 1).
* Ragged lists for `b_row`, `b_col`, `b_val` or `reduced` (e.g.
  `b_row = list(1, c(2, 3))`) signaled internal R errors; they now signal
  a `tmpinvError` ("b_row must be a numeric vector."). Through rclsp 3.0.0,
  Step 2 also checks its equality error in the units of z (see the rclsp
  NEWS). Found in an external stress test.
* An unevaluated expression as an argument (e.g. `S = quote(x)`) was
  evaluated by `do.call()` ("object 'x' not found"); it now signals the
  `tmpinvError` "S must be data, not an unevaluated expression.". Found in
  the rerun of an external stress test.
* `symmetric = "no"` was read by `isTRUE()` as `FALSE` (pytmpinv:
  truthy, symmetrized), and complex totals were made real; they now
  signal a `tmpinvError` ("symmetric must be TRUE or FALSE.", "b_row must
  be real, not complex."). Found in a fourth external review.
* Through rclsp 3.0.0: the KKT check of the bounded Step 1 is weighted by
  the column lengths (see the rclsp NEWS); the README now prints the
  weighted `kkt_error`.
* A malformed `replace_value` (e.g. `"x"`) was turned into `NA` by
  `as.numeric()` with a coercion warning; it now signals the
  `tmpinvError` "replace_value must be NULL, NA or a number.", as in
  pytmpinv. Found in an external review.
* Through rclsp 3.0.0: the bound tolerances of Steps 1 and 2, the CVXR
  bounded least-squares fallback and the residual-sign cutoff of `r` > 1
  follow the scale of the problem, so that tables in small units give the
  same estimate (see the rclsp NEWS); the README Lasso example
  (alpha = 0) returns another of the equally optimal tables.
* Through rclsp 3.0.0: bounds that no Step 2 minimizer can reach (e.g. an
  upper bound of 1e12) are no longer passed to the solver, whose accuracy
  they degraded; see the rclsp NEWS. Found in a rerun of an external stress
  test.
* Through rclsp 3.0.0: bounded estimates of tables in small units (e.g.
  totals of order 1e-4) could stop at a bound, and `rcond = NaN` signaled
  an internal error; see the rclsp NEWS. A test now covers the rejection of
  empty `bounds` (`list()`, `numeric(0)`, a zero-row matrix) with a
  `tmpinvError`.
* Fractional, non-positive, missing or non-scalar `i` and `j` were
  truncated by `as.integer()` (e.g. `i = 1.9` was taken as 1); they now
  signal "<name> must be a positive whole number." (a `tmpinvError`).
* Through rclsp 3.0.0: a fit no longer changes the session's
  random-number state.
* `S` was rejected for grouped totals (`i`, `j` > 1), since the expected
  number of rows was computed from the dimensions of the table instead of
  the number of totals.
* The reduced model with grouped totals sliced `b_row`/`b_col` by the cell
  indices and failed in CLSP (now rejected with a `tmpinvError`).
* The reduced model did not reproduce the totals: every block was fitted
  independently with one slack per total, so that the assembled table
  overshot the totals. With the block sweeps, the totals are reproduced
  (README, Example 5: relative error 3e-9).
* `zero_diagonal = TRUE` with a known diagonal cell in `M` silently removed
  the soft row x_kk = 0, since the rows were merged by their coefficients
  only (in rclsp and in the reduced model): for 2 x 2 totals of 2 with
  x11 = 3, the least-squares table is [[1.2, 1.1], [1.1, 0.6]] (squared
  residual 5.4). All rows are now kept; the reduced
  model accepts repeated cells in `M` and passes every row of a cell to its
  block with its own value (as in the full model, so that rho, the NRMSE
  and the refinement with `r` > 1 refer to the supplied rows; a one-block
  reduced model equals the full model).
* The known values of the examples were taken in column-major order
  (`as.numeric(X)`) for the row-major cells of `M`.
* Through rclsp 3.0.0: the dependency range admitted CVXR 1.8.2 with the
  current S7 1.0.0, in which `CVXR::Variable()` fails and every second step
  fell back to zhat; rclsp now requires CVXR >= 1.9.3 (README updated, a
  regression test checks a bounded Ridge fit). Found in an external review.
* README: the error table quoted "M and b_val must have the same number of
  rows." for the actual "M and b_val must have the same number of rows: …
  vs ….". Found in an external review.
* README: `tolerance` was said to set the verification tolerance of the
  second step; it sets its bound tolerance sqrt(tolerance)·s_u, while the
  equality rows are verified against sqrt(tolerance)·f (as in the rclsp
  README). Found in an external review.

## Removed
* The iterative bound-handling heuristic of `tmpinv()` (freezing the
  in-bound cells as known values in `M`, re-solving up to `iteration_limit`
  times, and replacing the remaining out-of-bound cells by
  `replace_value`).
* The internal arguments `b_lim` and `C_lim` (bounds as constraint rows with
  slacks), and the bound rows and slack columns built for each block of the
  reduced model.
* The block slacks of the reduced model (one slack per block-wise total,
  `S` = I), replaced by the block sweeps.
* The unused `print.summary.tmpinv()` method (`summary()` returns a
  `"summary.clsp"` object).

## Breaking
* rclsp >= 3.0.0 (and hence CVXR >= 1.9.3) is required.
* Estimates with `bounds` differ from 2.0.0: they are exact bounded
  least-squares estimates (Step 1) and, with `final = TRUE`, the bounded
  table selected by alpha (Step 2), instead of the result of the heuristic.
* `replace_value` has a new scope (non-converged fits and bound violations
  after the symmetrization), and `replace_value = NULL` keeps the estimate.
* Vectors of `alpha` and the NRMSE rule for `alpha = NULL` are removed in
  rclsp 3.0.0: a vector or list signals a `clspError`, and `NULL` means
  alpha = 1. A numeric `rcond` has a different effective cutoff.
* `S` must have `length(b_row)` + `length(b_col)` rows, and its slacks are
  signed by default (`slack_sign = FALSE` restores free slacks).
* The reduced model is estimated by block-coordinate sweeps (different
  estimates, no block slacks, `slack_sign` ignored, `model` from the last
  sweep) and rejects grouped totals.
* `zero_diagonal = TRUE` no longer drops the row x_kk = 0 of a known
  diagonal cell, and `M` with repeated cells is accepted in the reduced
  model (estimates differ in these cases).
* Errors are `tmpinvError` conditions; `summary()` of a reduced model takes
  the block index as the argument `i`.

# rtmpinv 2.0.0

## Changes
* Synchronized the package with `rclsp` 2.0.0.

# rtmpinv 1.1.0

## Changes
* Updated the minimum R version to R 4.3 to match CVXR 1.8.x requirements.
* Synchronized the package with `rclsp` 1.1.0.

# rtmpinv 1.0.0

## Changes in CLSP
* Synchronized the package with `rclsp` 1.0.0.
* Added support for the `cond_tolerance` argument, passed through to the
  underlying CLSP solver.

## Bug fixes
* Improved row-wise matrix vectorization and reconstruction to match NumPy
  row-major behavior where required.
* Improved handling of bound-constrained iterative refinement.
* Added support for upper and lower bounds in reduced models.

# rtmpinv 0.3.0

## Bug fixes
* Updated CVXR integration for CVXR 1.8.x compatibility.

# rtmpinv 0.2.0

## New Features
* Developed full support for upper/lower bounds in reduced models.
* Fixed zero-diagonal constraint handling.

# rtmpinv 0.1.0

* Initial CRAN release.
