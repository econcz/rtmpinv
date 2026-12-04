#' Conditions signaled by TMPinv
#'
#' @description
#' Invalid inputs of the Tabular Matrix Problems via Pseudoinverse Estimation
#' (TMPinv) routines are signaled as R conditions of class
#' \code{c("tmpinvError", "error", "condition")} (the counterpart of
#' \code{TMPinvInputError} in the Python package \pkg{pytmpinv}). They can be
#' caught selectively, e.g.
#' \code{tryCatch(tmpinv(...), tmpinvError = function(e) ...)}. The condition
#' carries the elements \code{message} and \code{code} (\code{NULL} unless an
#' error code is given).
#'
#' Invalid arguments passed on to the CLSP estimator (e.g. \code{alpha})
#' signal a condition of class \code{"clspError"} of \pkg{rclsp} (see
#' \code{\link[rclsp]{clspError}}). Numerical steps that do not reach their
#' target issue ordinary warnings (the counterpart of Python's
#' \code{RuntimeWarning}) and still return a result; the outcome is recorded
#' in the \code{status} element of the fitted CLSP object(s).
#'
#' @section Messages and warnings:
#' Each item gives the condition class and the message, then its cause and
#' remedy.
#'
#' - ***tmpinvError*: i must be a positive whole number. / j must be
#'   a positive whole number.** `i` or `j` is fractional (e.g. 1.9), <= 0,
#'   `NA`, infinite, non-numeric or not a single value; it is no longer
#'   truncated.
#' - ***tmpinvError*: Both b_row and b_col must be provided. /
#'   Minimum length for b_row and b_col is 2. / b_row and b_col must not contain
#'   inf or NaN.** Missing, too short or non-finite totals (`NA` included).
#' - ***tmpinvError*: b_row must be real, not complex. / b_row must
#'   be a numeric vector. / S must be a numeric matrix. / S must be data, not an
#'   unevaluated expression.** Complex, ragged or non-numeric data (e.g. a
#'   function or an environment as `S` or `reduced`, or a list of totals
#'   that are not single numbers), or an unevaluated expression (e.g.
#'   `S = quote(x)`), which is not run as code. Also a class whose
#'   `as.double()` method fails (its own error was signaled before; likewise
#'   "b_val must be a numeric vector." and "M must be a numeric matrix.").
#' - ***tmpinvError*: b_row must be numeric, not a factor.**
#'   (likewise `b_col`, `b_val`, `S`, `M`) A factor, also in a
#'   list or a data frame, which would become its level codes
#'   (`factor(c("red", "blue"))` gave the row totals 2, 1).
#' - ***tmpinvError*: b_row must be numeric, not a date or time
#'   (convert it to numbers explicitly).** (likewise `b_col`, `b_val`,
#'   `S`, `M`) A `Date`, `POSIXct`, `POSIXlt` or
#'   `difftime`, also in a list, which would become its days or seconds since
#'   1970 (or a count in the units of a `difftime`).
#' - ***tmpinvError*: b_row must be a vector (or a matrix of one row
#'   or column), got shape (...).** (likewise `b_col`) Totals of more than one
#'   dimension: `array(0, c(2, 2, 2))` was read as 8 row totals. A vector or a
#'   one-column (one-row) matrix is accepted.
#' - ***tmpinvError*: i and j are too large: the table would have
#'   more than 2147483647 cells.** The m*p columns of the model do not fit in an
#'   R matrix (e.g. `i = 1e300`, which signaled an invalid `length.out`); a
#'   smaller table can still exceed the memory (see Limitations).
#' - ***tmpinvError*: Bounds length ... does not match number of
#'   variables .... / bounds must be NULL, a (low, high) pair, or a sequence of
#'   (low, high) pairs. / bounds must satisfy low <= high. / bounds must be
#'   real, not complex.** Malformed `bounds`: the number of pairs must be 1 or
#'   m*p, each pair must have 2 numeric (or `NA`/`NULL`) sides, and low =
#'   `Inf` and high = `-Inf` are invalid. A complex side (also in a list or a
#'   data frame) signaled one of the other messages, e.g. a length mismatch
#'   for `list(0, 2+7i)`.
#' - ***tmpinvError*: zero_diagonal must be TRUE, FALSE or "exact".
#'   / zero_diagonal = "exact" requires bounds that admit 0 on the diagonal.**
#'   Invalid `zero_diagonal` (also a data frame, which signaled a coercion
#'   error), or bounds of a diagonal cell that exclude 0.
#' - ***simpleError*: argument 1 matches multiple formal arguments.**
#'   An abbreviated argument name that matches several arguments, e.g.
#'   `tmpinv(b = ...)` for `b_row`, `b_col` and `b_val`. R
#'   matches the names before `tmpinv()` runs, so this error is R's own, not a
#'   `tmpinvError`; use the full names.
#' - ***tmpinvError*: S must have ... rows. / S must be a
#'   zero-padded subset of +-I.** `S` must have one row per total
#'   (`length(b_row)` + `length(b_col)`) and entries in (0, +-1), at most
#'   one nonzero per row and column. An `S` without columns (e.g.
#'   `matrix(numeric(), 4, 0)`, which warned in `max()`) is
#'   `S = NULL`.
#' - ***tmpinvError*: Both M and b_val must be defined. / M must
#'   have exactly ... columns. / b_val must not contain inf or NaN. / M and
#'   b_val must have the same number of rows: ... vs ....** Inconsistent known
#'   values.
#' - ***tmpinvError*: reduced must be a pair of whole numbers (rows,
#'   columns), each >= 3. / Each reduced block must be at least (3, 3) .... /
#'   Grouped totals (i, j > 1) are not supported in the reduced model. / r > 1
#'   (the residual-sign refinement) is not supported in the reduced model with
#'   more than one block; .... / M must consist of rows of the identity matrix
#'   in the reduced model. / sweep_limit must be a positive whole number.**
#'   Unsupported reduced-model inputs. `reduced` and `sweep_limit` were
#'   converted with `as.integer()`, which truncated `c(3.9, 3)` and 1.9 and
#'   converted complex values, strings, dates and `TRUE`, while a function as
#'   `sweep_limit` signaled "cannot coerce type 'closure'". `sweep_limit`
#'   is checked in the reduced model only (it is ignored in the full model);
#'   values above `.Machine$integer.max` are used as
#'   `.Machine$integer.max`.
#' - ***tmpinvError*: symmetric = TRUE requires a square matrix (m
#'   == p).** `symmetric = TRUE` for a non-square table.
#' - ***tmpinvError*: Reduced model: please supply the block index
#'   using i=#. / i must be in 1..n for reduced model.** `summary()` of a
#'   reduced model without or with an invalid block index (not a single whole
#'   number in range, e.g. `TRUE`, `"1"`, `list(1)` or a function).
#' - ***clspError*: alpha must be a single value in \[0, 1\] ....**
#'   A vector or list of alpha, or an invalid alpha.
#' - ***clspError*: solver must be NULL or the name of a CVXR solver
#'   (a string). / tolerance must be a finite positive number.** A `solver` that
#'   is not one string (`c("OSQP", "CLARABEL")` signaled "the condition has
#'   length > 1"), or an invalid `tolerance`, also in the reduced model
#'   (`tolerance = "a"` warned in `as.numeric()` there).
#'   `tolerance = NULL` is the default (it gave an `NA` replacement mask,
#'   and `print()` signaled "missing value where TRUE/FALSE needed").
#' - **Warning: User-provided S is ignored in the reduced model.**
#'   `S` together with `reduced`.
#' - **Warning: Reduced model: the block sweeps did not converge in ...
#'   sweeps (largest change of a cell ... times its tolerance...); increase
#'   sweep_limit.** The last table is returned (`converged` `FALSE`); it may
#'   not reproduce the totals. Increase `sweep_limit` or use larger blocks.
#' - **Warning: Reduced model: after ... sweeps, a total or known value of
#'   the table is unmet by ... times its tolerance, although the row and
#'   column totals agree (...); compare with the full model.** Known values
#'   or bounds that conflict with the totals, or sweeps that stopped far from
#'   the fit (`check`). Compare with the full model (`reduced = NULL`), whose
#'   least-squares fit shows whether the data conflict.
#' - **Warning: Bounded least-squares active set did not converge (...);
#'   using CVXR BVLS.** The result is a verified bounded least-squares solution
#'   (`status$step1` = *"bvls fallback"*); usually nothing to do.
#' - **Warning: Bounded least-squares active set did not converge (...);
#'   the last feasible estimate is kept.** Not a verified least-squares
#'   solution: the cells of this (block) model are set to `replace_value`. Try
#'   `scale = TRUE`, a larger `iteration_limit` or a larger `rcond`.
#' - **Warning: Step 2 failed (...); falling back to zhat.** The Step 1
#'   estimate (a bounded least-squares solution) is returned; try `scale = TRUE`
#'   or another solver (`solver = "CLARABEL"`).
#'
#' @examples
#' e <- tryCatch(tmpinv(b_row = c(1, 2), b_col = 3),
#'               tmpinvError = function(e) e)
#' class(e)
#' conditionMessage(e)
#'
#' @name tmpinvError
#' @aliases tmpinvError
NULL
.error <- function(message="An error occurred in TMPinv", code=NULL) {
  full <- if (is.null(code)) message else sprintf("%s [Code: %s]", message,
                                                  as.character(code))
  structure(class=c("tmpinvError", "error", "condition"),
            list(message=full, call=NULL, code=code))
}
