#' Solve a tabular matrix estimation problem via Convex Least Squares
#' Programming (CLSP)
#'
#' @description
#' The Tabular Matrix Problems via Pseudoinverse Estimation (TMPinv)
#' estimator reconstructs the cells of a table
#' \eqn{X \in \mathbb{R}^{m \times p}} from its row and column totals and,
#' optionally, known cells. It writes the table as an allocation problem
#' (AP (TM)) of \code{\link[rclsp]{clsp}}. Bounds on the cells (e.g.
#' non-negativity, upper limits, fixed cells or an exact zero diagonal) are
#' enforced exactly by CLSP; the totals and the known values are fitted in
#' least squares.
#'
#' @details
#' The totals, the known values in \code{M} and the rows of
#' \code{zero_diagonal = TRUE} are least-squares rows. If they are
#' consistent and compatible with the bounds, they are reproduced up to
#' rounding, unless a cutoff \code{rcond} discards a direction needed to
#' reproduce them; otherwise, they are traded off against each other. Only
#' \code{bounds} (and the signs of the slacks of \code{S}) are enforced
#' exactly: in Step 1 of CLSP by bounded-variable least squares, in Step 2
#' as constraints of the convex program. See \code{\link[rclsp]{clsp}} for
#' the two steps.
#'
#' \strong{Reduced model.} With \code{reduced = c(r, c)}, the table is split
#' into contiguous blocks of at most \eqn{(r - 1) \times (c - 1)} cells, and
#' the full problem is solved by block-coordinate (Gauss–Seidel) sweeps.
#' Each block is fitted by CLSP with the other blocks fixed at their
#' current values: its totals are the row and column totals minus the
#' current sums of the other blocks, together with the known values of the
#' block and its bounds, without slacks. The details are:
#' \itemize{
#'   \item \emph{Start and stop.} The sweeps start from the minimum-norm
#'     table of the totals, with the known values inserted and clipped to
#'     the bounds. They stop when the largest change of a cell between two
#'     sweeps is below \code{tolerance} \eqn{\cdot \max |x|}
#'     (\code{tolerance} for a zero table), or after \code{sweep_limit}
#'     sweeps with a warning. The threshold is relative, but the number of
#'     sweeps can still change with the units of the table.
#'   \item \emph{Limit.} If every block keeps the nonzero singular
#'     directions needed for its least-squares update (the default cutoff
#'     removes only numerically negligible singular values), the sweeps
#'     converge toward a least-squares fit of the full problem, not
#'     necessarily the minimum-norm one of the full model.
#'   \item \emph{Cutoff per block.} \code{rcond} is applied to each block
#'     separately, so that a cutoff makes the result depend on the
#'     partition.
#'   \item \emph{Restrictions.} \code{S} and \code{slack_sign} are ignored
#'     (with a warning if \code{S} is supplied), \code{M} must consist of
#'     rows of the identity matrix, and grouped totals (\code{i}, \code{j}
#'     > 1) are not supported. Repeated cells (e.g. a known diagonal cell
#'     with \code{zero_diagonal = TRUE}) are kept as separate rows of their
#'     block; their mean is used only for the start.
#'   \item \emph{One block.} A reduced model with one block equals the full
#'     model (without \code{S}) for every \code{r}.
#' }
#'
#' \strong{replace_value.} Since the bounds are enforced by CLSP,
#' \code{replace_value} applies only to two kinds of cells: 1) the cells of
#' a (full or block) model whose bounded Step 1 did not converge
#' (\code{status$step1} starting with \code{"not converged"}; in the reduced
#' model, a block fit of the last sweep); 2) the cells that violate their
#' bounds by more than \code{tolerance} after the symmetrization
#' (\code{symmetric = TRUE} with asymmetric bounds). With
#' \code{symmetric = TRUE}, the replaced cells are mirrored. The replaced
#' cells are marked in \code{replaced}.
#'
#' Version 3.0.0 of \pkg{rtmpinv} implements the methodology of version
#' 5.0.0 of the Python package \pkg{pytmpinv} (and of \pkg{pyclsp} 5.0.0
#' through \pkg{rclsp} 3.0.0).
#'
#' @param S numeric matrix with \code{length(b_row) + length(b_col)} rows,
#'   optional.
#'   A diagonal sign slack (surplus) matrix with entries in
#'   \eqn{\{0, \pm 1\}} (a zero-padded subset of \eqn{\pm I}; zero columns
#'   may be omitted):
#'   * \code{0} enforces equality (== \code{b_row} or \code{b_col}),
#'   * \code{1} enforces a lower-than-or-equal (\eqn{\le}) condition,
#'   * \code{-1} enforces a greater-than-or-equal (\eqn{\ge}) condition.
#'
#'   The first \code{length(b_row)} rows correspond to the row totals, the
#'   remaining \code{length(b_col)} rows to the column totals. The conditions
#'   are imposed through slacks \eqn{\ge 0} (\code{slack_sign}): a total with
#'   \eqn{S_{kk} = \pm 1} is free on its feasible side and remains a
#'   least-squares row on its infeasible side. Ignored in the reduced model.
#'   An \code{S} without columns (e.g. \code{matrix(numeric(), m + p, 0)})
#'   is \code{S = NULL}.
#'
#' @param M numeric matrix of size \eqn{k \times (m p)}, optional.
#'   A model matrix, typically with entries in \eqn{\{0,1\}}. Each row
#'   defines a linear restriction on the solution matrix stored row by row
#'   (row-major). The corresponding right-hand-side values must be supplied
#'   in \code{b_val}. This block encodes known cell values (least-squares
#'   rows, like the totals). In the reduced model, \code{M} must consist of
#'   rows of an identity matrix (known cells; a cell may repeat).
#'
#' @param b_row numeric vector.
#'   Right-hand-side vector of row totals (of row groups if \code{i} > 1).
#'   Both \code{b_row} and \code{b_col} are required, with at least 2 finite
#'   entries each.
#'
#' @param b_col numeric vector.
#'   Right-hand-side vector of column totals (of column groups if
#'   \code{j} > 1). \code{b_row} and \code{b_col} are vectors (also
#'   matrices of one row or column); arrays of more dimensions and factors
#'   signal a \code{tmpinvError}, as do dates and times (\code{Date},
#'   \code{POSIXct}, \code{POSIXlt}, \code{difftime}) in \code{b_row},
#'   \code{b_col}, \code{S}, \code{M} and \code{b_val}.
#'
#' @param b_val numeric vector of length \code{k}.
#'   Right-hand-side vector of known cell values (finite).
#'
#' @param i integer, default = \code{1}.
#'   Number of rows in a row group: each entry of \code{b_row} is the sum of
#'   \code{i} consecutive rows, and the table has
#'   \code{m = length(b_row) * i} rows. Not supported in the reduced model.
#'
#' @param j integer, default = \code{1}.
#'   Number of columns in a column group: the table has
#'   \code{p = length(b_col) * j} columns. Not supported in the reduced
#'   model.
#'
#' @param zero_diagonal logical scalar or \code{"exact"},
#'   default = \code{FALSE}.
#'   If \code{TRUE}, adds the soft model rows \eqn{x_{kk} = 0} for the
#'   diagonal cells (least-squares rows, traded off against the totals in an
#'   inconsistent system; a known diagonal cell in \code{M} and its row
#'   \eqn{x_{kk} = 0} are both fitted). If \code{"exact"}, sets the bounds of
#'   the diagonal cells to \code{c(0, 0)}, which makes them exactly zero;
#'   their bounds in \code{bounds} must admit 0.
#'
#' @param reduced integer vector of length \code{2}, optional.
#'   Dimensions of the reduced problem. If supplied, the problem is estimated
#'   by block-coordinate sweeps over contiguous submatrices of the table. For
#'   example, \code{reduced = c(6, 6)} implies \eqn{5 \times 5} data blocks
#'   (edge blocks may be smaller). Each dimension must be a whole number of
#'   at least 3 (otherwise, also for complex values, strings or dates, a
#'   \code{tmpinvError}).
#'
#' @param symmetric logical scalar, default = \code{FALSE}.
#'   If \code{TRUE}, enforces symmetry of the estimated matrix via
#'   \code{x <- 0.5 * (x + t(x))}, which requires \eqn{m = p}. This applies
#'   to the element \code{x} of the result only (after the sweeps in the
#'   reduced model). For symmetry in the model, add explicit symmetry rows to
#'   \code{M} in a full-model solve instead of using this flag.
#'
#' @param bounds \code{NULL}, a pair \code{c(low, high)}, a list of pairs or
#'   an \eqn{(m p) \times 2} matrix, default = \code{NULL}.
#'   Bounds on cell values. If a single pair \code{c(low, high)} is given, it
#'   is applied to all \eqn{m p} cells (example: \code{c(0, NA)}); a list of
#'   one pair or of \eqn{m p} pairs (row-major) and a matrix with one row per
#'   cell are also accepted. \code{NA}, \code{NaN}, \code{NULL} (inside a
#'   list pair) and \eqn{\pm}\code{Inf} denote an unbounded side,
#'   low = high fixes a cell, and low \eqn{\le} high is required. The bounds
#'   are enforced exactly by CLSP (block-wise in the reduced model).
#'
#' @param replace_value numeric scalar or \code{NULL},
#'   default = \code{NA_real_}.
#'   Replacement value for the cells of a full or block model whose bounded
#'   first step did not converge and for the cells that violate their bounds
#'   by more than \code{tolerance} after the symmetrization. If \code{NULL},
#'   no cell is replaced.
#'
#' @param tolerance numeric scalar,
#'   default = \code{sqrt(.Machine$double.eps)}.
#'   Tolerance of CLSP, of the bound check of \code{replace_value} and of the
#'   sweeps of the reduced model. \code{NULL} is the default.
#'
#' @param iteration_limit integer, default = \code{50}.
#'   Maximum number of iterations of the refinement loop and of the passes of
#'   the bounded first step in CLSP.
#'
#' @param r integer scalar, default = \code{1}.
#'   Number of refinement iterations for the first step of the CLSP estimator
#'   (used only with model rows \code{M}). In the reduced model with more
#'   than one block, only \code{r = 1} is supported (an error otherwise).
#'
#' @param final logical scalar or \code{NULL}, default = \code{NULL}.
#'   If \code{FALSE}, only the first step of the CLSP estimator is performed;
#'   \code{NULL} means \code{TRUE}.
#'
#' @param alpha numeric scalar or \code{NULL}, default = \code{NULL}.
#'   Regularization parameter of the second step of the CLSP estimator, a
#'   single value in \eqn{[0, 1]} (0 = Lasso, 1 = Ridge, in between = Elastic
#'   Net); \code{NULL} means \eqn{\alpha = 1}. A vector of candidates and
#'   invalid values signal a \code{clspError} (see
#'   \code{\link[rclsp]{cv_alpha}} for the selection of \eqn{\alpha}).
#'
#' @param cond_tolerance numeric scalar or \code{NULL}, default = \code{NULL}.
#'   Singular-value cutoff for the custom condition number function.
#'   If \code{NULL}, the implementation uses an internal relative cutoff of
#'   1e-14.
#'
#' @param slack_sign logical scalar or \code{NULL}, default = \code{NULL}.
#'   If \code{TRUE}, the slack variables of \code{S} must be \eqn{\ge 0}. If
#'   \code{NULL}, \code{TRUE} if \code{S} is supplied and \code{FALSE}
#'   otherwise. Ignored in the reduced model.
#'
#' @param sweep_limit integer, default = \code{100}.
#'   Maximum number of block sweeps in the reduced model (ignored in the full
#'   model). If the sweeps do not converge within it, a warning is issued and
#'   the last table is returned. In the reduced model, it must be a positive
#'   whole number (otherwise a \code{tmpinvError}); values above
#'   \code{.Machine$integer.max} are used as \code{.Machine$integer.max}.
#'
#' @param ... Additional arguments passed to \code{\link[rclsp]{clsp}} (of
#'   every block fit in the reduced model), e.g. \code{Z}, \code{rcond},
#'   \code{scale} and \pkg{CVXR} solver arguments such as
#'   \code{solver = "CLARABEL"}. \code{m} and \code{p} are accepted and
#'   ignored (the dimensions are derived from \code{b_row}, \code{b_col},
#'   \code{i} and \code{j}).
#'
#' @return
#' An object of class \code{"tmpinv"}, a list with the elements
#' \describe{
#'   \item{\code{full}}{\code{TRUE} for the full model, \code{FALSE} for the
#'     reduced model.}
#'   \item{\code{model}}{A fitted object of class \code{"clsp"} (full model)
#'     or a list of them, one per block, row-block by row-block (the fits of
#'     the last sweep; reduced model).}
#'   \item{\code{x}}{The estimated \eqn{m \times p} matrix (symmetrized if
#'     \code{symmetric = TRUE}, with \code{replace_value} in the replaced
#'     cells).}
#'   \item{\code{replaced}}{Logical \eqn{m \times p} matrix of the cells set
#'     to \code{replace_value} (all \code{FALSE} if none).}
#'   \item{\code{sweeps}}{Number of block sweeps in the reduced model
#'     (\code{NULL} in the full model).}
#'   \item{\code{call}}{The matched call.}
#' }
#' A condition of class \code{"tmpinvError"} (see \code{\link{tmpinvError}})
#' is signaled for malformed inputs.
#'
#' @section Limitations:
#' - **Soft totals and known values.** The totals, the known values and
#'   the rows of `zero_diagonal = TRUE` are least-squares rows: in an
#'   inconsistent system, they are traded off against each other, although an
#'   individual row may still be met exactly. Exact restrictions are available
#'   only as `bounds` (non-negativity, upper limits, fixed cells,
#'   `zero_diagonal = "exact"`); `S` with signed slacks makes a total an
#'   inequality only on its feasible side.
#' - **Reduced model.** With `r` = 1, and if every block keeps the
#'   nonzero singular directions needed for its least-squares update (the
#'   default cutoff removes only numerically negligible singular values), the
#'   sweeps converge toward a least-squares fit of the full problem. This fit is
#'   not necessarily the minimum-norm (Step 2) solution of the full model, so
#'   that the estimate differs from the full-model estimate when the
#'   least-squares solution is not unique. The convergence is linear and can be
#'   slow (several dozen sweeps of one CLSP fit per block); a sweep limit
#'   reached issues a warning. `M` must select cells, `r` > 1 (with more
#'   than one block), `S` and grouped totals are not supported, and
#'   `result$model` holds the block fits of the last sweep only.
#' - **Blockwise rank cutoffs.** A cutoff `rcond` is applied to the
#'   singular values of each block, not of the full design, so that the sweeps
#'   then fit another objective than the full model with the same cutoff, and
#'   the result depends on the partition.
#' - **Units.** The stopping threshold of the sweeps, `tolerance` *
#'   max |x|, scales with the magnitude of the table, but the number of sweeps
#'   can still change with its units. For 0 < alpha < 1, the Elastic Net
#'   estimate of Step 2 depends on the units (in the full model as well).
#' - **Symmetrization after the fit.** `symmetric = TRUE` averages
#'   the estimate with its transpose after the fit: asymmetric bounds can then
#'   be violated (the cells are set to `replace_value`), and known cells are
#'   preserved only if their mirror cells are known with the same values.
#' - **Step 2 needs active bounds.** Without bounds (and signed slacks),
#'   Step 2 returns the Step 1 estimate for every alpha.
#' - **Heuristic diagnostics.** The t-tests, the sensitivity bands and the
#'   correlogram of rclsp are heuristic diagnostics without statistical coverage
#'   (see the rclsp documentation).
#' - **Dense matrices.** All matrices are dense, and the number of
#'   unknowns is m*p: the canonical matrix of a full model has (m + p + k) x m*p
#'   entries, and rclsp computes its SVD and stores a (m*p) x (m*p) projector
#'   `Z`. A 40 x 40 table takes about 2 s in the full model; much larger tables
#'   require the reduced model or another method. In an external stress test
#'   (peak process memory, one run each), the full model exceeded 1 GB from a 64
#'   x 64 table on, while the reduced model completed 128 x 128 in about 200 MB.
#'
#' @references
#' Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular
#' Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems.
#' \emph{Mathematics}, \emph{13}(21), 3476. \doi{10.3390/math13213476}
#'
#' @seealso \link[rclsp]{clsp}, \code{\link{tmpinvError}}
#' @seealso \link[CVXR]{CVXR-package}
#'
#' @examples
#' # AP (TM), based on a symmetric input-output-type table with known cell
#' # pairs and x >= 0
#'
#' set.seed(1)
#'
#' # sample (dataset)
#' m      <- 8; p <- 8                            # matrix dimensions (m x p)
#' X_true <- abs(matrix(rnorm(m * p), m, p))      # non-negative X_true
#' X_true[matrix(runif(m * p), m, p) < 0.4] <- 0  # empty cells
#' X_true <- (X_true + t(X_true)) / 2             # symmetric X_true
#' # 15% of the cells (row-major), with their mirror cells
#' idx    <- sample.int(m * p, floor(0.15 * m * p))
#' idx    <- sort(unique(c(idx, ((idx - 1) %% p) * p +
#'                              (idx - 1) %/% p + 1)))
#'
#' # model
#' M      <- diag(m * p)[idx, ]                   # rows of the identity matrix
#' b_row  <- rowSums(X_true)                      # row sums (length m)
#' b_col  <- colSums(X_true)                      # column sums (length p)
#' b_val  <- as.vector(t(X_true))[idx]            # known values (row-major)
#' result <- tmpinv(
#'               M = M, b_row = b_row, b_col = b_col, b_val = b_val,
#'               bounds = c(0, NA),               # x >= 0, enforced exactly
#'               symmetric = TRUE,
#'               alpha = 1                        # unique, minimum-norm
#'           )
#'
#' # the same model without bounds
#' x_free <- tmpinv(M = M, b_row = b_row, b_col = b_col,
#'                  b_val = b_val, symmetric = TRUE)$x
#'
#' # results
#' cat("true X:\n");  print(round(X_true, 4))
#' cat("X_hat:\n");   print(round(result$x, 4))
#' cat("min(X_hat)             :", min(result$x), "\n")
#' cat("min(X_hat), unbounded  :", round(min(x_free), 4), "\n")
#' cat("max |row sums - b_row| :",
#'     sprintf("%.2e", max(abs(rowSums(result$x) - b_row))), "\n")
#' cat("max |col sums - b_col| :",
#'     sprintf("%.2e", max(abs(colSums(result$x) - b_col))), "\n")
#' cat("max |known - b_val|    :", sprintf("%.2e",
#'     max(abs(as.vector(t(result$x))[idx] - b_val))), "\n")
#' cat("status:", result$model$status$step1, "/", result$model$status$final,
#'     "/", result$model$status$solver, "\n")
#' cat(sprintf("rho = %.2e, residual = %.2e, replaced = %d\n",
#'             result$model$rho, result$model$residual, sum(result$replaced)))
#'
#' ss_res <- sum((X_true - result$x)^2)
#' ss_tot <- sum((X_true - mean(X_true))^2)
#' cat(sprintf("R2_user_defined: %.4f\n", 1 - ss_res / ss_tot))
#'
#' # AP (TM) 3 x 3 with known row and column sums: lower, upper and
#' # cell-specific bounds
#'
#' b_row     <- c(1, 10, 10)                      # row sums
#' b_col     <- c(1, 10, 10)                      # column sums
#' lohi      <- rep(list(c(0, NA)), 9)            # x >= 0 for all cells,
#' lohi[[5]] <- c(0, 4.5)                         # x_22 <= 4.5,
#' lohi[[9]] <- c(5, 5)                           # x_33 = 5 (a fixed cell)
#' cases     <- list("unbounded       " = NULL,
#'                   "bounds = c(0, NA)" = c(0, NA),
#'                   "cell-specific   " = lohi,
#'                   # infeasible with the totals
#'                   "bounds = c(0, 4.6)" = c(0, 4.6))
#' for (label in names(cases)) {
#'   result <- tmpinv(b_row = b_row, b_col = b_col, bounds = cases[[label]])
#'   model  <- result$model
#'   cat(sprintf("%s: step1 = %s, rho = %.4f, residual = %.4f\n", label,
#'               model$status$step1, model$rho, model$residual))
#'   print(round(result$x, 4))
#'   cat("  row sums:", round(rowSums(result$x), 4),
#'       " column sums:", round(colSums(result$x), 4), "\n")
#' }
#'
#' # AP (TM) 3 x 3 with x >= 0: a zero diagonal as soft model rows vs. exact
#' # zeros via bounds
#'
#' b_row <- c(10, 1, 1)                           # row sums
#' b_col <- c(10, 1, 1)                           # column sums
#' for (zero_diagonal in list(TRUE, "exact")) {
#'   result <- tmpinv(b_row = b_row, b_col = b_col, bounds = c(0, NA),
#'                    zero_diagonal = zero_diagonal)
#'   cat(sprintf("zero_diagonal = %s: rho = %.4f\n", deparse(zero_diagonal),
#'               result$model$rho))
#'   print(round(result$x, 4))
#'   cat("  row sums:", round(rowSums(result$x), 4),
#'       " column sums:", round(colSums(result$x), 4), "\n")
#' }
#'
#' # AP (TM) 5 x 5 trade matrix with a zero diagonal and feasible totals
#'
#' set.seed(42)
#' X_true <- matrix(runif(25, 0, 2), 5, 5) * (1 - diag(5))  # zero diagonal
#' result <- tmpinv(b_row = rowSums(X_true), b_col = colSums(X_true),
#'                  bounds = c(0, NA), zero_diagonal = "exact")
#' cat("5 x 5, zero_diagonal = \"exact\": diagonal =", diag(result$x),
#'     sprintf(" residual = %.1e\n", result$model$residual))
#'
#' # AP (TM) 3 x 3 with inconsistent totals (row sums: 21, column sums: 22)
#'
#' b_row <- c(1, 10, 10)                          # row sums
#' b_col <- c(1, 10, 11)                          # column sums
#' for (case in list(list(NULL, 1), list(c(0, NA), 0), list(c(0, NA), 0.5),
#'                   list(c(0, NA), 1))) {
#'   result <- tmpinv(b_row = b_row, b_col = b_col, bounds = case[[1]],
#'                    alpha = case[[2]])
#'   model  <- result$model
#'   cat(sprintf(
#'     "bounds = %s, alpha = %s: step1 = %s, final = %s, solver = %s\n",
#'     deparse(case[[1]]), case[[2]], model$status$step1,
#'     model$status$final, model$status$solver))
#'   cat(sprintf("  rho = %.4f, residual = %.4f, nrmse = %.4f\n", model$rho,
#'               model$residual, model$nrmse))
#'   print(round(result$x, 4))
#'   cat("  row sums:", round(rowSums(result$x), 4),
#'       " column sums:", round(colSums(result$x), 4), "\n")
#' }
#'
#' \donttest{
#'   # AP (TM), based on a 40 x 40 trade matrix with a zero diagonal and 20%
#'   # of known values, estimated as reduced models of (20, 20), i.e. 3 x 3
#'   # blocks of at most 19 x 19 cells
#'
#'   set.seed(123456789)
#'
#'   # sample (dataset)
#'   m      <- 40; p <- 40                          # matrix dimensions (m x p)
#'   X_true <- abs(matrix(rnorm(m * p), m, p))      # non-negative X_true
#'   X_true <- X_true * (1 - diag(m))               # zero diagonal
#'   # 20% of the cells (row-major)
#'   idx    <- sample.int(m * p, floor(0.2 * m * p))
#'
#'   # model
#'   M      <- diag(m * p)[idx, ]                   # rows of the identity
#'   b_row  <- rowSums(X_true)                      # row sums (length m)
#'   b_col  <- colSums(X_true)                      # column sums (length p)
#'   b_val  <- as.vector(t(X_true))[idx]            # known values (row-major)
#'   result <- tmpinv(
#'                 M = M, b_row = b_row, b_col = b_col, b_val = b_val,
#'                 bounds = c(0, NA),               # x >= 0
#'                 zero_diagonal = "exact",         # x_kk = 0 via bounds
#'                 reduced = c(20, 20)              # reduced models of (20, 20)
#'             )
#'
#'   # results
#'   shapes <- unique(t(vapply(result$model, function(v) dim(v$x),
#'                             integer(2))))
#'   cat("blocks:", length(result$model), " shapes:",
#'       paste0("(", shapes[, 1], ", ", shapes[, 2], ")"), "\n")
#'   cat("sweeps:", result$sweeps, "\n")
#'   cat("step1 :", unique(vapply(result$model, function(v) v$status$step1,
#'                                "")),
#'       " final:", unique(vapply(result$model, function(v) v$status$final,
#'                                "")), "\n")
#'   cat("min(X_hat) =", min(result$x), " max |diag(X_hat)| =",
#'       max(abs(diag(result$x))), "\n")
#'   cat("max |known - b_val|:",
#'       sprintf("%.1e", max(abs(as.vector(t(result$x))[idx] - b_val))), "\n")
#'   cat("max relative error of the totals:",
#'       sprintf("%.1e", max(abs(rowSums(result$x) / b_row - 1),
#'                           abs(colSums(result$x) / b_col - 1))), "\n")
#'
#'   ss_tot <- sum((X_true - mean(X_true))^2)
#'   cat(sprintf("R2_user_defined: %.4f\n",
#'               1 - sum((X_true - result$x)^2) / ss_tot))
#'
#'   # the full model, for comparison
#'   full   <- tmpinv(M = M, b_row = b_row, b_col = b_col, b_val = b_val,
#'                    bounds = c(0, NA), zero_diagonal = "exact")
#'   cat(sprintf(paste0(
#'     "full model: R2_user_defined = %.4f, max |X_hat - X_full| = %.4f, ",
#'     "||X_hat|| / ||X_full|| = %.4f\n"),
#'     1 - sum((X_true - full$x)^2) / ss_tot, max(abs(result$x - full$x)),
#'     sqrt(sum(result$x^2)) / sqrt(sum(full$x^2))))
#' }
#'
#' # AP (TM) 5 x 5 with x >= 0 and 6 noisy known values (an inconsistent
#' # system), followed by the results
#'
#' set.seed(4)
#'
#' # sample (dataset)
#' m      <- 5; p <- 5                            # matrix dimensions (m x p)
#' X_true <- matrix(runif(m * p, 0, 3), m, p)
#' X_true[matrix(runif(m * p), m, p) < 0.3] <- 0  # empty cells
#' idx    <- sample.int(m * p, 6)                 # known cells (row-major)
#'
#' # model
#' result <- tmpinv(
#'               M = diag(m * p)[idx, ],
#'               b_val = as.vector(t(X_true))[idx] + 0.3 * rnorm(6),
#'               b_row = rowSums(X_true), b_col = colSums(X_true),
#'               bounds = c(0, NA)
#'           )
#' model  <- result$model                         # the "clsp" object
#'
#' # results
#' cat("X_hat:\n"); print(round(result$x, 4))
#' cat(sprintf("rho = %.4f, residual = %.4f, rank = %d of %d\n", model$rho,
#'             model$residual, model$rank, ncol(model$A)))
#' for (key in c("step1", "rho", "final", "solver", "retry", "kkt_error",
#'               "bound_error", "eq_error")) {
#'   val <- model$status[[key]]
#'   cat(sprintf("  %-12s %s\n", key, if (is.null(val)) "NULL" else
#'               if (is.numeric(val)) sprintf("%.1e", val) else val))
#' }
#' print(summary(result))
#' cat("  Bootstrap t-test (NRMSE_partial):\n")
#' tt <- rclsp::ttest(model, sample_size = 30, seed = 4, partial = TRUE)
#' for (key in names(tt))
#'   cat(sprintf("    %s: %.6f\n", key, as.numeric(tt[[key]])))
#'
#' # AP (TM) 3 x 3 symmetric table with an asymmetric cell-specific bound:
#' # replace_value
#'
#' X_true    <- matrix(c(0, 2, 1,
#'                       2, 0, 3,
#'                       1, 3, 0), 3, byrow = TRUE)
#' lohi      <- rep(list(c(0, NA)), 9)            # x >= 0
#' lohi[[2]] <- c(0, 0.1)                         # x_12 <= 0.1, but not x_21
#' for (replace_value in list(NA_real_, NULL)) {
#'   result <- tmpinv(b_row = rowSums(X_true), b_col = colSums(X_true),
#'                    bounds = lohi, symmetric = TRUE,
#'                    replace_value = replace_value)
#'   rc     <- which(result$replaced, arr.ind = TRUE)  # replaced cells
#'   rc     <- rc[order(rc[, 1], rc[, 2]), , drop = FALSE]
#'   cat("replace_value =", deparse(replace_value), ": replaced cells =",
#'       if (nrow(rc)) sprintf("(%d, %d)", rc[, 1], rc[, 2]) else "none", "\n")
#'   print(round(result$x, 4))
#' }
#' cat("CLSP estimate before the symmetrization (x_12 <= 0.1 holds):\n")
#' print(round(result$model$x, 4))
#'
#' @export
tmpinv <- function(S=NULL, M=NULL, b_row=NULL, b_col=NULL, b_val=NULL,
                   i=1L, j=1L, zero_diagonal=FALSE, reduced=NULL,
                   symmetric=FALSE, bounds=NULL, replace_value=NA_real_,
                   tolerance=sqrt(.Machine$double.eps), iteration_limit=50L,
                   r=1L, final=NULL, alpha=NULL, cond_tolerance=NULL,
                   slack_sign=NULL, sweep_limit=100L, ...) {
  call     <- match.call()
  dots     <- list(...)
  # data, not code: do.call() would evaluate it
  lang     <- Filter(is.language,
                     c(mget(setdiff(names(formals()), "..."), environment()),
                       dots))
  if (length(lang))
    stop(.error(sprintf("%s must be data, not an unevaluated expression.",
                        names(lang)[1L])))
  # NULL: the default, also for the bound check of x
  if (is.null(tolerance))
    tolerance <- sqrt(.Machine$double.eps)
  # as.numeric() would drop the imaginary part, turn a factor into its level
  # codes and a date into days or seconds since 1970
  for (nm in c("S", "M", "b_row", "b_col", "b_val")) {
    v <- get(nm)
    if (is.complex(v))
      stop(.error(sprintf("%s must be real, not complex.", nm)))
    if (is.factor(v) || (is.list(v) && any(vapply(v, is.factor, NA))))
      stop(.error(sprintf("%s must be numeric, not a factor.", nm)))
    if (inherits(v, c("Date", "POSIXt", "difftime")) ||
        (is.list(v) && any(vapply(v, inherits, NA,
                                  c("Date", "POSIXt", "difftime")))))
      stop(.error(sprintf(paste0("%s must be numeric, not a date or time ",
                                 "(convert it to numbers explicitly)."),
                          nm)))
  }
  # a vector, or a matrix of one row or column (a 2 x 2 x 2 array gave 8 totals)
  for (nm in c("b_row", "b_col")) {
    d <- dim(get(nm))
    if (length(d) > 2L || (length(d) == 2L && min(d) > 1L))
      stop(.error(sprintf(paste0("%s must be a vector (or a matrix of one ",
                                 "row or column), got shape (%s)."),
                          nm, paste(d, collapse=", "))))
  }
  # a list of single numbers only (a ragged list cannot be coerced, nor a
  # function)
  for (nm in c("b_row", "b_col", "b_val", "reduced")) {
    v <- get(nm)
    if (is.function(v) || is.environment(v) ||
        (is.list(v) && !all(vapply(v, function(e)
          is.numeric(e) && length(e) == 1L, NA))))
      stop(.error(sprintf("%s must be a numeric vector.", nm)))
  }
  if (!((is.logical(symmetric) && length(symmetric) == 1L &&
         !is.na(symmetric)) ||
        (is.numeric(symmetric) && length(symmetric) == 1L &&
         symmetric %in% c(0, 1))))                     # "no" is not FALSE
    stop(.error("symmetric must be TRUE or FALSE."))
  if (!is.null(replace_value) &&
      !((is.numeric(replace_value) || identical(replace_value, NA)) &&
        length(replace_value) == 1L))
    stop(.error("replace_value must be NULL, NA or a number."))

  # (n_cells) Number of cells from the totals and the group sizes
  if (is.null(b_row) || is.null(b_col))
    stop(.error("Both b_row and b_col must be provided."))
  if (length(b_row) < 2L || length(b_col) < 2L)
    stop(.error("Minimum length for b_row and b_col is 2."))
  # as.numeric(): no integer overflow
  m       <- as.numeric(length(b_row)) * .whole(i, "i")
  p       <- as.numeric(length(b_col)) * .whole(j, "j")
  n_cells <- .cells(m, p)
  bounds  <- .bounds(bounds, n_cells)                  # (n_cells x 2) matrix

  # (zero_diagonal) Set the bounds of the diagonal cells to c(0, 0)
  exact <- is.character(zero_diagonal)
  if (exact) {
    if (!identical(zero_diagonal, "exact"))
      stop(.error("zero_diagonal must be TRUE, FALSE or \"exact\"."))
    for (k in seq_len(min(m, p))) {
      idx <- (k - 1L) * p + k
      if (bounds[idx, 1L] > 0 || bounds[idx, 2L] < 0)
        stop(.error(paste0("zero_diagonal = \"exact\" requires bounds that ",
                           "admit 0 on the diagonal.")))
      bounds[idx, ] <- c(0, 0)
    }
  } else if (!((is.logical(zero_diagonal) || is.numeric(zero_diagonal)) &&
               length(zero_diagonal) == 1L && !is.na(zero_diagonal))) {
    # type first: is.na() of a data frame is a matrix
    stop(.error("zero_diagonal must be TRUE, FALSE or \"exact\"."))
  }

  # (result) Estimate the table, with the bounds enforced by CLSP
  result <- do.call(.tmpinv.instance,
                    c(list(S=S, M=M, b_row=b_row, b_col=b_col, b_val=b_val,
                           i=i, j=j,
                           zero_diagonal=!exact && isTRUE(as.logical(
                                                    zero_diagonal)),
                           reduced=reduced, symmetric=symmetric,
                           bounds=if (any(is.finite(bounds))) bounds
                                  else NULL,
                           slack_sign=slack_sign,
                           cond_tolerance=cond_tolerance,
                           sweep_limit=sweep_limit, tolerance=tolerance,
                           iteration_limit=iteration_limit, r=r,
                           final=final, alpha=alpha),
                      dots))

  # (result) Replace non-converged and out-of-bound values
  x        <- as.vector(t(result$x))                   # row-major
  replaced <- as.vector(t(result$replaced)) |
              (x < bounds[, 1L] - tolerance) |
              (x > bounds[, 2L] + tolerance)
  replaced <- matrix(replaced, nrow=m, ncol=p, byrow=TRUE)
  if (isTRUE(symmetric))
    replaced <- replaced | t(replaced)                 # mirrored cells
  if (is.null(replace_value)) {
    replaced[, ] <- FALSE
  } else {
    result$x[replaced] <- as.numeric(replace_value)
  }
  result$replaced <- replaced
  result$call     <- call

  result
}
#' @export
print.tmpinv <- function(x, ...) {
  if (!is.null(x$call)) {                              # at most 4 lines
    txt <- deparse(x$call, width.cutoff=70L, nlines=4L)
    cat("Call:\n", paste(txt, collapse="\n"),
        if (length(txt) == 4L) " ...", "\n", sep="")
  }
  cat(sprintf("<TMPinv: %s model, %d x %d table%s>\n",
              if (isTRUE(x$full)) "full" else "reduced",
              nrow(x$x), ncol(x$x),
              if (isTRUE(x$full)) "" else
              sprintf(", %d blocks, %d sweeps", length(x$model),
                      as.integer(x$sweeps))))
  cat("x:\n")
  print(x$x, ...)
  if (any(x$replaced))
    cat(sprintf("replaced: %d cells\n", sum(x$replaced)))
  models <- if (inherits(x$model, "clsp")) list(x$model) else x$model
  step1  <- unique(vapply(models, function(v) v$status$step1, character(1L)))
  fin    <- unique(vapply(models, function(v) as.character(v$status$final),
                          character(1L)))
  cat(sprintf("status: step1 = %s, final = %s\n",
              paste(step1, collapse=" | "), paste(fin, collapse=" | ")))
  invisible(x)
}
#' Summary of a fitted TMPinv object
#'
#' Returns the summary of the underlying CLSP fit
#' (\code{\link[rclsp]{clsp}}): of the full model, or of block \code{i} of a
#' reduced model.
#'
#' @param object An object of class \code{"tmpinv"}.
#' @param i integer or \code{NULL}, default = \code{NULL}.
#'   Index (1-based) of a reduced-block model in \code{object$model};
#'   required in the reduced model. A single whole number in
#'   \code{1..length(object$model)}; logical values, strings, lists,
#'   complex numbers and functions signal a \code{tmpinvError}.
#' @param ... Unused.
#'
#' @return An object of class \code{"summary.clsp"}.
#'
#' @examples
#' ## full model: the summary of the single CLSP fit
#' result <- tmpinv(b_row = c(4, 5, 6), b_col = c(3, 6, 6), bounds = c(0, NA))
#' class(summary(result))
#'
#' ## reduced model: 4 blocks of at most 2 x 2 cells, summary of block 1
#' result <- tmpinv(b_row = c(4, 5, 6, 5), b_col = c(5, 5, 5, 5),
#'                  bounds = c(0, NA), reduced = c(3, 3))
#' length(result$model)
#' summary(result, i = 1)
#' @export
summary.tmpinv <- function(object, i=NULL, ...) {
  if (inherits(object$model, "clsp"))
    return(summary(object$model))
  if (is.null(i))
    stop(.error("Reduced model: please supply the block index using i=#."))
  # no logical, string, list, complex, closure
  if (!is.numeric(i) || length(i) != 1L || !is.finite(i) ||
      i != round(i) || i < 1 || i > length(object$model))
    stop(.error(sprintf("i must be in 1..%d for reduced model.",
                        length(object$model))))
  summary(object$model[[as.integer(i)]])
}
################################################################################
# Ancillary functions
################################################################################
.tmpinv.instance <- function(S=NULL, M=NULL, b_row=NULL, b_col=NULL,
                             b_val=NULL, i=1L, j=1L, zero_diagonal=FALSE,
                             reduced=NULL, symmetric=FALSE, bounds=NULL,
                             slack_sign=NULL, cond_tolerance=NULL,
                             sweep_limit=100L, ...) {
  # bounds: NULL or an (m * p) x 2 matrix of (low, high), row-major cells,
  # with -Inf/Inf for an unbounded side (as normalized by tmpinv())
  dots <- list(...)
  # (m), (p) Check the inputs for conformity and get the dimensions
  if (is.null(b_row) || is.null(b_col))
    stop(.error("Both b_row and b_col must be provided."))
  if (length(b_row) < 2L || length(b_col) < 2L)
    stop(.error("Minimum length for b_row and b_col is 2."))
  # a tmpinvError also if the as.double() method of a class fails
  num   <- function(v, nm) tryCatch(as.numeric(v), error=function(e)
    stop(.error(sprintf("%s must be a numeric vector.", nm))))
  b_row <- num(b_row, "b_row")
  b_col <- num(b_col, "b_col")
  if (!all(is.finite(b_row)) || !all(is.finite(b_col)))
    stop(.error("b_row and b_col must not contain inf or NaN."))
  i     <- .whole(i, "i")
  j     <- .whole(j, "j")
  m     <- length(b_row) * i
  p     <- length(b_col) * j
  if (!is.null(S)) {
    n_rows <- length(b_row) + length(b_col)
    # e.g. a function
    S      <- tryCatch(as.matrix(S), error=function(e)
      stop(.error("S must be a numeric matrix.")))
    if (nrow(S) != n_rows)
      stop(.error(sprintf("S must have %d rows.", n_rows)))
    # max(0, ...): no warning of max() for an S without columns
    if (!all(S == -1 | S == 0 | S == 1) ||
        max(0, colSums(abs(S))) > 1     ||
        max(0, rowSums(abs(S))) > 1)
      stop(.error("S must be a zero-padded subset of \u00b1I."))
    # no slack columns: the same as S = NULL
    if (ncol(S) == 0L) S <- NULL
  }
  if (!is.null(M)) {
    if (is.null(b_val))
      stop(.error("Both M and b_val must be defined."))
    # a vector is one row; an array (which as.matrix() would turn into a
    # column) and a failing conversion method signal a tmpinvError
    M <- tryCatch({
      if (is.null(dim(M)) || length(dim(M)) == 1L) M <- matrix(M, nrow=1L)
      if (length(dim(M)) > 2L) stop("an array")
      as.matrix(M)
    }, error=function(e) stop(.error("M must be a numeric matrix.")))
    if (ncol(M) != m * p)
      stop(.error(sprintf("M must have exactly %d columns.", m * p)))
  }
  if (!is.null(b_val)) {
    if (is.null(M))
      stop(.error("Both M and b_val must be defined."))
    b_val <- num(b_val, "b_val")
    if (!all(is.finite(b_val)))
      stop(.error("b_val must not contain inf or NaN."))
  }
  if (!is.null(M) && !is.null(b_val)) {
    if (nrow(M) != length(b_val))
      stop(.error(sprintf(paste0("M and b_val must have the same number of ",
                                 "rows: %d vs %d."), nrow(M), length(b_val))))
  }
  if (!is.null(bounds) && nrow(bounds) != m * p)
    stop(.error(sprintf("bounds must have exactly %d pairs.", m * p)))
  # the arguments of clsp() that TMPinv does not set itself
  kw     <- dots[setdiff(names(dots), c("b", "S", "M", "m", "p", "i", "j",
                                        "zero_diagonal", "symmetric",
                                        "bounds", "slack_sign"))]
  fit    <- function(...) do.call(rclsp::clsp, c(list(problem="ap", ...,
                                                      cond_tolerance=
                                                        cond_tolerance), kw))
  # a fit whose bounded Step 1 kept the last feasible point
  failed <- function(model) startsWith(model$status$step1, "not converged")

  # (result) Full model: one CLSP fit
  if (is.null(reduced)) {
    result       <- list(full=TRUE, model=NULL,
                         x=matrix(NA_real_, nrow=m, ncol=p),
                         replaced=matrix(FALSE, nrow=m, ncol=p),
                         sweeps=NULL)
    result$model <- fit(b=c(b_row, b_col, b_val), S=S, M=M, m=m, p=p,
                        i=i, j=j, zero_diagonal=isTRUE(zero_diagonal),
                        bounds=bounds,
                        slack_sign=if (is.null(slack_sign)) !is.null(S)
                                   else slack_sign)
    result$x     <- result$model$x
    result$replaced[, ] <- failed(result$model)

  # (result) Reduced model: block-coordinate sweeps
  } else {
    if (is.list(reduced)) reduced <- unlist(reduced)   # of single numbers
    # whole numbers (as.integer() gave 3 for 3.9, 3+2i, "3" and a Date)
    if (!is.numeric(reduced) || length(reduced) != 2L ||
        !all(is.finite(reduced)) || any(reduced < 1) ||
        any(reduced != round(reduced)))
      stop(.error(paste0("reduced must be a pair of whole numbers (rows, ",
                         "columns), each \u2265 3.")))
    if (any(reduced < 3))
      stop(.error(paste0("Each reduced block must be at least (3, 3), i.e. ",
                         "2\u00d72 data blocks.")))
    reduced <- as.integer(pmin(reduced, .Machine$integer.max))
    if (i != 1L || j != 1L)
      stop(.error(paste0("Grouped totals (i, j > 1) are not supported in ",
                         "the reduced model.")))
    # r > 1 only with one block (the full model): the residual-sign
    # refinement builds the slacks of a block from the residuals of that
    # block, which change between the block updates, so that the sweeps do
    # not minimize a common objective (a 4 x 4 table with unit totals, a
    # known unit diagonal and x >= 0, whose only solution is the identity,
    # gave 0.625 on the diagonal with reduced = c(3, 3), r = 2 and every
    # block "optimal"); an invalid r is left to CLSP (clspError)
    r_ <- dots$r
    if (is.numeric(r_) && length(r_) == 1L && is.finite(r_) && r_ > 1 &&
        (m > reduced[1L] - 1L || p > reduced[2L] - 1L))
      stop(.error(paste0("r > 1 (the residual-sign refinement) is not ",
                         "supported in the reduced model with more than ",
                         "one block; use r = 1 or the full model.")))
    # a whole number (as.integer() gave 1 for 1.9, "1" and TRUE); 1e300 is
    # capped, not NA
    sweep_limit <- .whole(sweep_limit, "sweep_limit")
    sweep_limit <- as.integer(min(sweep_limit,
                                  .Machine$integer.max))
    result      <- list(full=FALSE, model=list(),
                        x=matrix(NA_real_, nrow=m, ncol=p),
                        replaced=matrix(FALSE, nrow=m, ncol=p),
                        sweeps=NULL)
    m_subset    <- reduced[1L] - 1L
    p_subset    <- reduced[2L] - 1L
    # an invalid value is left to CLSP (clspError), not as.numeric("a")
    tol         <- dots$tolerance
    tol         <- if (is.numeric(tol) && length(tol) == 1L)
                     as.numeric(tol)
                   else sqrt(.Machine$double.eps)

    # the soft zero diagonal as known zeros (the block fits do not add it)
    if (isTRUE(zero_diagonal)) {
      M_diag <- matrix(0, nrow=min(m, p), ncol=m * p)
      for (k in seq_len(min(m, p))) M_diag[k, (k - 1L) * p + k] <- 1
      M      <- if (is.null(M) || length(M) == 0L) M_diag else
                rbind(M, M_diag)
      b_val  <- c(b_val, rep(0, min(m, p)))
    }
    # (cells), (vals) Cell and value of every model row, repeated cells
    # kept as separate rows; (X_true) their mean, used only as a start
    cells  <- integer(0L)
    vals   <- numeric(0L)
    if (!is.null(M)) {
      near0 <- abs(M)     <= 1e-8                      # numpy's isclose()
      near1 <- abs(M - 1) <= 1e-8 + 1e-5
      if (!(all(near0 | near1) && all(rowSums(near1) == 1L)))
        stop(.error(paste0("M must consist of rows of the identity matrix ",
                           "in the reduced model.")))
      cells <- max.col(1 * near1, ties.method="first") # M has m * p columns
      vals  <- as.numeric(b_val)
    }
    n_obs  <- tabulate(cells, nbins=m * p)
    s_obs  <- vapply(seq_len(m * p), function(k) sum(vals[cells == k]),
                     numeric(1L))
    X_true <- matrix(ifelse(n_obs > 0L, s_obs / pmax(n_obs, 1L), NA_real_),
                     nrow=m, ncol=p, byrow=TRUE)
    r_obs  <- (cells - 1L) %/% p + 1L
    c_obs  <- (cells - 1L) %%  p + 1L

    if (!is.null(S) && length(S) > 0L)
      warning("User-provided S is ignored in the reduced model.",
              call.=FALSE)

    # (x_lb), (x_ub) Bounds on the cells
    x_lb   <- matrix(-Inf, nrow=m, ncol=p)
    x_ub   <- matrix( Inf, nrow=m, ncol=p)
    if (!is.null(bounds)) {
      x_lb <- matrix(bounds[, 1L], nrow=m, ncol=p, byrow=TRUE)
      x_ub <- matrix(bounds[, 2L], nrow=m, ncol=p, byrow=TRUE)
    }

    # (x) Start: the minimum-norm table of the totals, with the known values
    # inserted and clipped to the bounds
    shift  <- (sum(b_col) - sum(b_row)) / (m + p)      # LS shift of totals
    x      <- outer((b_row + shift) / p, (b_col - shift) / m, "+") -
              (sum(b_row) + m * shift) / (m * p)
    x      <- ifelse(is.na(X_true), x, X_true)
    x      <- pmin(pmax(x, x_lb), x_ub)
    blocks <- list()
    for (m_start in seq(1L, m, by=m_subset))
      for (p_start in seq(1L, p, by=p_subset))
        blocks[[length(blocks) + 1L]] <-
          c(m_start, min(m_start + m_subset - 1L, m),
            p_start, min(p_start + p_subset - 1L, p))

    # (x) Block-coordinate (Gauss-Seidel) sweeps on the full problem
    converged <- FALSE
    for (n_sweep in seq_len(sweep_limit)) {
      x_prev       <- x
      result$model <- list()
      for (blk in blocks) {
        rs       <- blk[1L]:blk[2L]
        cs       <- blk[3L]:blk[4L]
        x_rest   <- x                                  # other blocks
        x_rest[rs, cs] <- 0
        b_subset <- c((b_row - rowSums(x_rest))[rs],
                      (b_col - colSums(x_rest))[cs])
        B_subset <- NULL
        M_subset <- NULL
        if (!is.null(bounds))
          B_subset <- bounds[as.vector(outer(cs, (rs - 1L) * p, "+")), ,
                             drop=FALSE]
        if (!is.null(M)) {
          in_block <- (r_obs %in% rs) & (c_obs %in% cs)
          if (any(in_block)) {                         # the original rows
            local    <- ((r_obs - blk[1L]) * length(cs) +
                         (c_obs - blk[3L]) + 1L)[in_block]
            b_subset <- c(b_subset, vals[in_block])
            M_subset <- diag(length(rs) * length(cs))[local, , drop=FALSE]
          }
        }
        tmp <- fit(b=b_subset, M=M_subset, m=length(rs), p=length(cs),
                   i=i, j=j, zero_diagonal=FALSE, bounds=B_subset)
        result$model[[length(result$model) + 1L]] <- tmp
        x[rs, cs]               <- tmp$x
        result$replaced[rs, cs] <- failed(tmp)
      }
      change <- max(abs(x - x_prev))
      # relative to the table (1 if it is 0): with max(1, max|x|), a table
      # in units of 1e-9 stopped after one sweep
      x_max  <- max(abs(x))
      if (change < tol * (if (x_max > 0) x_max else 1)) {
        converged <- TRUE
        break
      }
    }
    if (!converged)
      warning(sprintf(paste0("Reduced model: the block sweeps did not ",
                             "converge in %d sweeps (max change %.3e); ",
                             "increase sweep_limit."), n_sweep, change),
              call.=FALSE)
    result$x      <- x
    result$sweeps <- n_sweep
  }

  # (x) Symmetrize the table after the fit
  if (isTRUE(symmetric)) {
    if (nrow(result$x) != ncol(result$x))
      stop(.error(paste0("symmetric = TRUE requires a square matrix ",
                         "(m == p).")))
    result$x <- 0.5 * (result$x + t(result$x))
  }

  class(result) <- "tmpinv"
  result
}
.whole <- function(x, name) {
  # a scalar, finite, positive whole number as an integer, else a tmpinvError
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 1 ||
      x != round(x))
    stop(.error(sprintf("%s must be a positive whole number.", name)))
  # 1e300: no NA (as.integer)
  if (x <= .Machine$integer.max) as.integer(x) else as.numeric(x)
}
.cells <- function(m, p) {
  # the number of cells m·p if m·p columns fit in a matrix (an integer
  # dimension), else a tmpinvError (i = 1e300 gave an invalid length.out)
  if (as.numeric(m) * as.numeric(p) > .Machine$integer.max)
    stop(.error(sprintf(paste0("i and j are too large: the table would ",
                               "have more than %d cells."),
                        .Machine$integer.max)))
  as.integer(m) * as.integer(p)
}
.bounds <- function(bounds, n_cells) {
  # normalize bounds to an (n_cells x 2) matrix of (low, high), row-major
  # cells, with -Inf/Inf for an unbounded side (NULL, NA, NaN or +-Inf)
  msg  <- paste0("bounds must be NULL, a (low, high) pair, or a sequence ",
                 "of (low, high) pairs.")
  num  <- function(v) (is.numeric(v) || is.logical(v)) && is.null(dim(v))
  one  <- function(v) is.null(v) || (num(v) && length(v) == 1L)
  side <- function(v, s) if (is.null(v) || is.na(v) || v == s) s else
                         as.numeric(v)
  pair <- function(v) {
    if (is.list(v) && length(v) == 2L && all(vapply(v, one, logical(1L))))
      return(c(side(v[[1L]], -Inf), side(v[[2L]], Inf)))
    if (num(v) && length(v) == 2L)
      return(c(side(v[1L], -Inf), side(v[2L], Inf)))
    stop(.error(msg))
  }
  pairs <- if (is.null(bounds))                     list(c(NA, NA)) else
           if (is.data.frame(bounds) || is.matrix(bounds)) {
             bounds <- as.matrix(bounds)
             lapply(seq_len(nrow(bounds)), function(k) bounds[k, ])
           } else
           if ((is.list(bounds) && length(bounds) == 2L &&
                all(vapply(bounds, one, logical(1L)))) ||
               (num(bounds) && length(bounds) == 2L))  list(bounds) else
           if (is.list(bounds))                        bounds else
           if (num(bounds))                            as.list(bounds) else
           stop(.error(msg))
  if (length(pairs) != 1L && length(pairs) != n_cells)
    stop(.error(sprintf(paste0("Bounds length %d does not match number of ",
                               "variables %d."), length(pairs), n_cells)))
  lohi  <- do.call(rbind, lapply(pairs, pair))
  lohi  <- lohi[rep_len(seq_len(nrow(lohi)), n_cells), , drop=FALSE]
  if (any(lohi[, 1L] > lohi[, 2L]) || any(lohi[, 1L] == Inf) ||
      any(lohi[, 2L] == -Inf))
    stop(.error("bounds must satisfy low \u2264 high."))
  dimnames(lohi) <- NULL
  lohi
}
