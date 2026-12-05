# Ancillary functions of the test suite (independent references computed
# with base R and rclsp's clsp() only, ported from tests/test_tmpinv.py of
# pytmpinv 5.1.0)
TOL     <- 1e-8                                        # numerical tolerance
X_AP    <- matrix(c(.50, .25,  .25,                    # known AP case
                    .25, 4.75, 5.0,
                    .25, 5.0,  4.75), 3L, byrow=TRUE)
B_ROW   <- rowSums(X_AP)                               # [1, 10, 10]
B_COL   <- colSums(X_AP)                               # [1, 10, 10]
X_AP_NN <- matrix(c(0.0, .50,  .50,                    # min-norm, x >= 0
                    .50, 4.75, 4.75,
                    .50, 4.75, 4.75), 3L, byrow=TRUE)

.ap_matrix <- function(m, p)                           # row, then column sums
  rbind(kronecker(diag(m), matrix(1, 1, p)),
        kronecker(matrix(1, 1, m), diag(p)))

.vec <- function(X) as.vector(t(X))                    # row-major vec

.min_norm <- function(A, b) {                          # Moore-Penrose solution
  s <- svd(A)
  k <- s$d > max(dim(A)) * .Machine$double.eps * s$d[1]
  as.numeric(s$v[, k, drop=FALSE] %*% (crossprod(s$u[, k, drop=FALSE], b) /
                                       s$d[k]))
}

.bounded_ls <- function(A, b, lb, ub) {
  # bounded least squares: cyclic coordinate descent, then an exact
  # least-squares solve on the free set (z and ||b - Az||)
  n  <- ncol(A)
  z  <- pmin(pmax(0, lb), ub)
  d  <- colSums(A^2)
  rr <- as.numeric(b - A %*% z)
  for (it in seq_len(200000L)) {
    dmax <- 0
    for (k in which(d > 0 & lb < ub)) {
      zk <- min(max(z[k] + sum(A[, k] * rr) / d[k], lb[k]), ub[k])
      dz <- zk - z[k]
      if (dz != 0) {
        rr   <- rr - A[, k] * dz
        z[k] <- zk
        dmax <- max(dmax, abs(dz))
      }
    }
    if (dmax < 1e-14) break
  }
  free <- (z > lb + 1e-9) & (z < ub - 1e-9)            # free set
  zp   <- z
  zp[!free] <- pmin(pmax(z[!free], lb[!free]), ub[!free])
  zp[!free & abs(z - lb) <= 1e-9] <- lb[!free & abs(z - lb) <= 1e-9]
  zp[!free & abs(z - ub) <= 1e-9] <- ub[!free & abs(z - ub) <= 1e-9]
  if (any(free)) {
    s        <- svd(A[, free, drop=FALSE])
    k        <- s$d > 1e-12 * s$d[1]
    zp[free] <- s$v[, k, drop=FALSE] %*%
                (crossprod(s$u[, k, drop=FALSE],
                           b - A[, !free, drop=FALSE] %*% zp[!free]) / s$d[k])
  }
  r_cd <- sqrt(sum((b - A %*% z)^2))
  r_p  <- sqrt(sum((b - A %*% zp)^2))
  if (all(zp >= lb - 1e-12) && all(zp <= ub + 1e-12) && r_p <= r_cd + 1e-12)
    z  <- pmin(pmax(zp, lb), ub)
  list(z=z, res=sqrt(sum((b - A %*% z)^2)))
}

.table <- function(seed, m, p, empty=0.3) {            # random table
  set.seed(seed)
  X <- matrix(runif(m * p, 0, 3), m, p, byrow=TRUE)
  X[matrix(runif(m * p), m, p, byrow=TRUE) < empty] <- 0
  X
}

.close <- function(a, b, tol=TOL)
  isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <= tol))

.converged <- function(model)
  model$status$step1 %in% c("converged", "bvls fallback") &&
    !startsWith(as.character(model$status$final), "fallback")

.ls_residual <- function(x, b_row, b_col, M=NULL, b_val=NULL, ...) {
  # ||b - Ax|| of the full problem (totals and known values)
  A <- .ap_matrix(nrow(x), ncol(x))
  if (!is.null(M)) A <- rbind(A, M)
  sqrt(sum((c(b_row, b_col, b_val) - A %*% .vec(x))^2))
}

.tmp <- function(...) suppressWarnings(tmpinv(...))    # quiet fit

.no_fallback_warning <- function(expr)                 # CVXR BVLS fallback
  withCallingHandlers(expr, warning=function(w)
    if (grepl("Bounded least-squares .*; using CVXR BVLS$",
              conditionMessage(w)))
      invokeRestart("muffleWarning"))

BVLS <- get(".bvls", envir=asNamespace("rclsp"))       # the original .bvls()

.step1_fails <- function(fail) {
  # a wrapper of rclsp's internal .bvls() reporting non-convergence if fail()
  function(...) {
    out <- BVLS(...)
    if (fail()) out$status <- "not converged: test"
    out
  }
}

.rclose <- function(a, b, rtol)                        # relative, per entry
  isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <= rtol * abs(as.numeric(b))))

.reduced <- function(...) {
  # tmpinv(...) and the messages of its "Reduced model" warnings (the other
  # warnings are muffled)
  w   <- character(0L)
  res <- withCallingHandlers(tmpinv(...), warning=function(v) {
    if (startsWith(conditionMessage(v), "Reduced model"))
      w <<- c(w, conditionMessage(v))
    invokeRestart("muffleWarning")
  })
  list(res=res, w=w)
}

M4 <- diag(16)[c(1, 6, 11, 16), ]                      # the 4 x 4 diagonal
D8 <- diag(c(1e8, 1, 1, 1))                            # mixed scales

.d8 <- function(u=1, ...) {
  # .reduced() of diag(1e8, 1, 1, 1) in units of u, every diagonal cell
  # known, x >= 0 and reduced = c(3, 3) (the arguments in ... replace them)
  X <- D8 * u
  do.call(.reduced, utils::modifyList(list(b_row=rowSums(X),
                                           b_col=colSums(X), M=M4,
                                           b_val=diag(X), bounds=c(0, NA),
                                           reduced=c(3, 3)), list(...)))
}
