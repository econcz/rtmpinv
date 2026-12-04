# Regression and acceptance tests for rtmpinv 3.1.0 (42 tests), ported from
# tests/test_tmpinv.py of pytmpinv 5.1.0 and extended by R-specific input
# checks and the fixes of 3.0.1. The references are computed with base R
# and rclsp's clsp() only (see helper-tmpinv.R).

# 0. Package under test
test_that("the package under test has version 3.1.0", {
  expect_identical(as.character(utils::packageVersion("rtmpinv")), "3.1.0")
  expect_identical(utils::packageVersion("rclsp")$major, 3L)
})

# 1. Full model with known totals
test_that("full model without bounds gives the minimum-norm table", {
  res <- tmpinv(b_row=B_ROW, b_col=B_COL)
  A   <- .ap_matrix(3, 3)
  expect_true(res$full && inherits(res$model, "clsp"))
  expect_identical(dim(res$x), c(3L, 3L))
  expect_false(any(res$replaced))
  expect_true(.close(.vec(res$x), .min_norm(A, c(B_ROW, B_COL))))
  expect_lt(abs(res$x[1, 1] + 5 / 3), TOL)             # negative cell
  expect_true(.close(rowSums(res$x), B_ROW) && .close(colSums(res$x), B_COL))
  expect_identical(res$model$status$step1, "converged")
  expect_identical(res$model$status$rho,   "pinv")
})

test_that("bounds = c(0, NA) give the exact non-negative table", {
  res <- tmpinv(b_row=B_ROW, b_col=B_COL, bounds=c(0, NA))
  expect_true(.close(res$x, X_AP_NN))
  expect_gte(min(res$x), 0)                            # exact, no tolerance
  expect_true(.close(rowSums(res$x), B_ROW) && .close(colSums(res$x), B_COL))
  expect_true(.converged(res$model))
  expect_identical(res$model$status$rho, "bvls")
  expect_identical(which(res$model$fixed), 1L)
  expect_lt(res$model$residual, TOL)
  expect_false(any(res$replaced))
})

test_that("zero totals with x >= 0 are not replaced", {
  # totals (0, 5.5) by row and by column, x >= 0: in pytmpinv, the noise of
  # the truncated A_k (a gradient of 1.1e-15 at the cells of the zero
  # totals) failed Step 1's tolerance of 0 there, and every cell was
  # replaced by NaN; rtmpinv 3.0.1 left up to 4e-10 in the cells of the zero
  # totals for alpha < 1; the exact table is returned
  for (alpha in c(0, 0.35, 1)) {
    res <- tmpinv(b_row=c(0, 5.5), b_col=c(0, 5.5), bounds=c(0, NA),
                  alpha=alpha)
    expect_false(any(res$replaced))
    expect_identical(res$model$status$step1, "converged")
    expect_true(.close(res$x, matrix(c(0, 0, 0, 5.5), 2L, byrow=TRUE),
                       1e-12))
  }
})

test_that("random non-negative tables reproduce their totals", {
  for (seed in 0:4) {
    X   <- .table(seed, 6, 7)
    res <- tmpinv(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA))
    expect_gte(min(res$x), 0)
    expect_true(.converged(res$model))
    # feasible
    expect_true(.close(rowSums(res$x), rowSums(X), 1e-7))
    expect_true(.close(colSums(res$x), colSums(X), 1e-7))
    expect_lt(res$model$residual, 1e-7)
  }
})

test_that("upper bounds hold for feasible and infeasible totals", {
  X   <- .table(11, 5, 5)
  hi  <- max(X)
  res <- tmpinv(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, hi))
  expect_true(min(res$x) >= 0 && max(res$x) <= hi)
  expect_true(.close(rowSums(res$x), rowSums(X), 1e-7))
  # infeasible
  res <- tmpinv(b_row=B_ROW, b_col=B_COL, bounds=c(0, 4.6))
  ref <- .bounded_ls(.ap_matrix(3, 3), c(B_ROW, B_COL), rep(0, 9),
                     rep(4.6, 9))
  expect_true(min(res$x) >= 0 && max(res$x) <= 4.6)
  expect_gt(ref$res, 0.1)
  expect_lt(abs(res$model$rho - ref$res), 1e-8)
  expect_lt(abs(res$model$residual - ref$res), 1e-7)
  expect_true(.converged(res$model))
})

test_that("per-cell bounds and a fixed cell hold exactly", {
  X       <- .table(12, 4, 5)
  v       <- .vec(X)
  lohi    <- lapply(v, function(x) c(0, x + 0.1))      # active upper bounds
  lohi[[4]] <- c(v[4], v[4])                           # a fixed cell
  res     <- tmpinv(b_row=rowSums(X), b_col=colSums(X), bounds=lohi)
  lb      <- vapply(lohi, `[`, numeric(1L), 1L)
  ub      <- vapply(lohi, `[`, numeric(1L), 2L)
  expect_true(all(.vec(res$x) >= lb) && all(.vec(res$x) <= ub))
  expect_identical(.vec(res$x)[4], v[4])
  expect_true(.close(rowSums(res$x), rowSums(X), 1e-7))
  expect_true(.converged(res$model))
})

test_that("the bounded first step solves the canonical system", {
  for (seed in 0:5) {
    set.seed(100 + seed)
    m     <- 4L
    p     <- 5L
    idx   <- sample.int(m * p, 3L)
    M     <- diag(m * p)[idx, ]
    b_row <- runif(m, 1, 4)
    b_col <- runif(p, 1, 4)                            # inconsistent totals
    b_val <- rnorm(3)
    lb    <- ifelse(runif(m * p) < 0.8, runif(m * p, -1, 0), -Inf)
    ub    <- ifelse(runif(m * p) < 0.5, runif(m * p, 0.2, 1),  Inf)
    A     <- rbind(.ap_matrix(m, p), M)
    b     <- c(b_row, b_col, b_val)
    ref   <- .bounded_ls(A, b, lb, ub)
    for (final in c(FALSE, TRUE)) {
      res <- tmpinv(b_row=b_row, b_col=b_col, M=M, b_val=b_val,
                    bounds=cbind(lb, ub), final=final)
      x   <- .vec(res$x)
      expect_true(all(x >= lb) && all(x <= ub))
      expect_true(.close(res$model$A, A, 0))           # canonical system
      expect_lt(abs(sqrt(sum((b - A %*% x)^2)) - ref$res), 1e-8)
      expect_true(.close(A %*% x, A %*% ref$z, 1e-6))  # unique fitted vector
      if (final) {
        expect_lt(abs(res$model$rho - ref$res), 1e-8)
        expect_true(.converged(res$model))
      }
    }
  }
})

# 2. Known values, symmetry, zero diagonal and grouped totals
test_that("known values are fitted with and without bounds", {
  X     <- .table(21, 5, 6)
  set.seed(21)
  idx   <- sample.int(30L, 8L)
  M     <- diag(30)[idx, ]
  b_val <- .vec(X)[idx]
  for (bounds in list(NULL, c(0, NA))) {
    res <- tmpinv(b_row=rowSums(X), b_col=colSums(X), M=M, b_val=b_val,
                  bounds=bounds)
    expect_true(.close(.vec(res$x)[idx], b_val, 1e-7))
    expect_true(.close(rowSums(res$x), rowSums(X), 1e-7))
    expect_identical(dim(res$model$A), c(11L + 8L, 30L))
  }
  expect_gte(min(res$x), 0)
  expect_error(tmpinv(b_row=rowSums(X), b_col=colSums(X), M=M),
               "b_val", class="tmpinvError")
  expect_error(tmpinv(b_row=rowSums(X), b_col=colSums(X), M=M[, 1:29],
                      b_val=b_val), "columns", class="tmpinvError")
})

test_that("symmetric = TRUE returns a symmetric table", {
  X   <- .table(31, 5, 5)
  X   <- (X + t(X)) / 2
  res <- tmpinv(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA),
                symmetric=TRUE)
  expect_true(.close(res$x, t(res$x), 0) && min(res$x) >= 0)
  expect_true(.close(rowSums(res$x), rowSums(X), 1e-7))
  expect_false(any(res$replaced))
  expect_error(tmpinv(b_row=c(1, 2), b_col=c(1, 1, 1), symmetric=TRUE),
               "square", class="tmpinvError")
})

test_that("zero_diagonal = TRUE (soft) and \"exact\" (bounds)", {
  kw    <- list(b_row=c(10, 1, 1), b_col=c(10, 1, 1), bounds=c(0, NA))
  soft  <- do.call(tmpinv, c(kw, zero_diagonal=TRUE))  # soft rows
  # lo = hi = 0
  exact <- do.call(tmpinv, c(kw, zero_diagonal="exact"))
  expect_lt(abs(soft$x[1, 1] - 3.2), 1e-7)             # traded off
  expect_identical(nrow(soft$model$A), 6L + 3L)
  expect_true(all(diag(exact$x) == 0) && min(exact$x) >= 0)
  expect_identical(nrow(exact$model$A), 6L)            # no model rows
  expect_true(.close(exact$x, matrix(c(0, 11 / 3, 11 / 3, 11 / 3, 0, 0,
                                       11 / 3, 0, 0), 3L, byrow=TRUE),
                     1e-7))
  X     <- .table(32, 4, 4) * (1 - diag(4))
  res   <- tmpinv(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA),
                  zero_diagonal="exact")
  expect_true(all(diag(res$x) == 0))
  # feasible
  expect_true(.close(rowSums(res$x), rowSums(X), 1e-7))
  kw$bounds <- c(1, 2)
  expect_error(do.call(tmpinv, c(kw, zero_diagonal="exact")), "admit 0",
               class="tmpinvError")
  kw$bounds <- c(0, NA)
  expect_error(do.call(tmpinv, c(kw, zero_diagonal="hard")),
               "zero_diagonal", class="tmpinvError")
})

test_that("a known diagonal cell and its soft zero row are both fitted", {
  # x11 = 3 (M) and x11 = 0 (zero diagonal) are both least-squares rows:
  # the least-squares fit of all 7 rows, ||r||^2 = 5.4
  kw  <- list(b_row=c(2, 2), b_col=c(2, 2), M=diag(4)[1, , drop=FALSE],
              b_val=3, zero_diagonal=TRUE)
  ref <- matrix(c(1.2, 1.1, 1.1, 0.6), 2L, byrow=TRUE)
  expect_true(.close(do.call(tmpinv, kw)$x, ref, 1e-8))
  # the totals agree, but x11 = 3 and x11 = 0 cannot both be met: the check
  # of the reduced model warns (as in pytmpinv 5.1.0)
  expect_warning(res <- do.call(tmpinv, c(kw, list(reduced=c(3, 3)))),
                 "unmet")
  expect_true(.close(res$x, ref, 1e-8))
  # repeated cells in the reduced model: rows kept, not averaged
  X   <- .table(33, 6, 5)
  set.seed(33)
  idx <- c(sample.int(30L, 8L, replace=TRUE), 1L, 1L, 8L)
  kw  <- list(b_row=rowSums(X) + 0.1, b_col=colSums(X), M=diag(30)[idx, ],
              b_val=.vec(X)[idx] + 0.2 * (idx == 1L))
  rho <- do.call(.ls_residual, c(list(do.call(tmpinv, kw)$x), kw))
  # some blocks have rows that differ in scale by more than 1e12 (rclsp
  # warns, as pyclsp 5.1.0 does on this table; muffled by .reduced()); the
  # totals disagree, so the check does not warn
  out <- do.call(.reduced, c(kw, list(reduced=c(4, 4), sweep_limit=1000L)))
  res <- out$res
  expect_length(out$w, 0L)
  expect_gt(rho, 0.1)
  expect_lt(abs(do.call(.ls_residual, c(list(res$x), kw)) - rho), 1e-7)
})

test_that("a one-block reduced model equals the full model, any r", {
  kw <- list(b_row=c(2, 2), b_col=c(2, 2), M=diag(4)[c(1, 1), ],
             b_val=c(3, 0))
  for (case in list(list(r=1L, x=c(1.5, 0.5, 0.5, 1.5)),
                    list(r=3L, x=c(7 / 6, 5 / 6, 5 / 6, 7 / 6)))) {
    full <- do.call(tmpinv, c(kw, r=case$r))
    # x11 = 3 and x11 = 0: the check warns (the totals agree)
    expect_warning(res <- do.call(tmpinv, c(kw, r=case$r,
                                            list(reduced=c(3, 3)))),
                   "unmet")
    expect_true(.close(.vec(full$x), case$x, 1e-8))
    expect_true(.close(.vec(res$x),  case$x, 1e-8))
    expect_lt(abs(res$model[[1]]$rho - full$model$rho), 1e-10)
  }
  expect_lt(abs(do.call(tmpinv, kw)$model$rho - sqrt(4.5)), 1e-10)
})

test_that("grouped totals (i, j > 1) and S with grouped totals", {
  X     <- .table(41, 4, 6)
  b_row <- c(sum(X[1:2, ]), sum(X[3:4, ]))             # i = 2
  # j = 2
  b_col <- colSums(X)[c(1, 3, 5)] + colSums(X)[c(2, 4, 6)]
  res   <- tmpinv(b_row=b_row, b_col=b_col, i=2, j=2, bounds=c(0, NA))
  expect_identical(dim(res$x), c(4L, 6L))
  expect_gte(min(res$x), 0)
  expect_true(.close(c(sum(res$x[1:2, ]), sum(res$x[3:4, ])), b_row, 1e-7))
  S     <- matrix(0, 5L, 1L)
  S[1, 1] <- 1                                         # rows m/i + p/j = 5
  res   <- tmpinv(b_row=b_row, b_col=b_col, i=2, j=2, S=S)
  expect_true(res$model$slack_sign)
  expect_identical(dim(res$model$A), c(5L, 25L))
})

test_that("S makes a total an inequality with signed slacks", {
  S   <- matrix(0, 6L, 1L)
  S[1, 1] <- 1                                         # row 1 <= 2
  kw  <- list(b_row=c(2, 10, 10), b_col=c(1, 10, 10), bounds=c(0, NA), S=S)
  res <- do.call(tmpinv, kw)
  expect_true(res$model$slack_sign && min(res$model$y) >= 0)
  expect_lte(sum(res$x[1, ]), 2 + 1e-8)
  expect_lt(res$model$residual, 1e-7)
  expect_false(do.call(tmpinv, c(kw, slack_sign=FALSE))$model$slack_sign)
  expect_false(tmpinv(b_row=B_ROW, b_col=B_COL)$model$slack_sign)
  kw$S <- matrix(0, 5L, 1L)
  expect_error(do.call(tmpinv, kw), "rows", class="tmpinvError")
  kw$S <- 2 * S
  expect_error(do.call(tmpinv, kw), "±I", fixed=TRUE,
               class="tmpinvError")
})

# 3. Reduced (block-wise) models
test_that("reduced model: block shapes, sweeps and remaining totals", {
  X      <- .table(51, 14, 11)
  res    <- tmpinv(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA),
                   reduced=c(7, 7))
  shapes <- lapply(res$model, function(v) dim(v$x))
  expect_false(res$full)
  expect_identical(dim(res$x), c(14L, 11L))
  expect_identical(shapes, list(c(6L, 6L), c(6L, 5L), c(6L, 6L), c(6L, 5L),
                                c(2L, 6L), c(2L, 5L)))
  expect_gte(min(res$x), 0)
  expect_true(all(vapply(res$model, .converged, logical(1L))))
  expect_true(res$sweeps >= 1L && res$sweeps < 100L)
  expect_null(tmpinv(b_row=B_ROW, b_col=B_COL)$sweeps)
  k      <- 1L
  for (r0 in seq(1L, 14L, by=6L)) {
    for (c0 in seq(1L, 11L, by=6L)) {
      rs   <- r0:min(r0 + 5L, 14L)
      cs   <- c0:min(c0 + 5L, 11L)
      blk  <- res$x[rs, cs, drop=FALSE]
      rest <- res$x
      rest[rs, cs] <- 0                                # other blocks
      n    <- length(rs)
      b_k  <- as.numeric(res$model[[k]]$b)
      expect_true(.close(blk, res$model[[k]]$x, 0))    # last sweep
      expect_true(.close(b_k[seq_len(n)],              # remaining totals
                         (rowSums(X) - rowSums(rest))[rs], 1e-6))
      expect_true(.close(b_k[-seq_len(n)],
                         (colSums(X) - colSums(rest))[cs], 1e-6))
      # no slacks
      expect_identical(ncol(res$model[[k]]$A), length(blk))
      k    <- k + 1L
    }
  }
  expect_s3_class(summary(res, i=1), "summary.clsp")
  expect_error(summary(res), "block", class="tmpinvError")
  expect_error(summary(res, i=7), "1..6", fixed=TRUE, class="tmpinvError")
  expect_error(summary(res, i=1.5), "1..6", fixed=TRUE, class="tmpinvError")
  # coerced or simpleError
  for (i in list(function() 0, new.env(), list(function() 0), quote(x),
                 TRUE, "1", list(1), 1+0i, factor(1), NA, Inf))
    expect_error(summary(res, i=i), "1..6", fixed=TRUE,
                 class="tmpinvError")
  expect_s3_class(summary(res, i=6L), "summary.clsp")
})

test_that("reduced model converges to a least-squares fit of the full one", {
  X    <- .table(52, 12, 12) * (1 - diag(12))
  set.seed(52)
  idx  <- sample.int(144L, 30L)
  kw   <- list(b_row=rowSums(X), b_col=colSums(X), M=diag(144)[idx, ],
               b_val=.vec(X)[idx], bounds=c(0, NA), zero_diagonal="exact")
  full <- .no_fallback_warning(do.call(tmpinv, kw))
  res  <- .no_fallback_warning(do.call(tmpinv, c(kw, list(reduced=c(13,
                                                                    13)))))
  expect_identical(length(res$model), 1L)              # one block = full
  expect_lte(res$sweeps, 2L)
  expect_true(.close(res$x, full$x, 1e-10))
  for (reduced in list(c(7, 7), c(4, 5))) {            # 2 x 2, 4 x 3 blocks
    res <- .no_fallback_warning(do.call(tmpinv, c(kw, list(reduced=
                                                             reduced))))
    expect_true(min(res$x) >= 0 && all(diag(res$x) == 0))
    expect_true(res$sweeps > 1L && res$sweeps < 100L)
    # totals
    expect_true(.close(rowSums(res$x) / rowSums(X), 1, 1e-7))
    expect_true(.close(colSums(res$x) / colSums(X), 1, 1e-7))
    # full: 0
    expect_lt(do.call(.ls_residual, c(list(res$x), kw)), 1e-6)
  }
  set.seed(52)
  X    <- matrix(rnorm(72), 9L, 8L, byrow=TRUE)
  # inconsistent
  kw   <- list(b_row=rowSums(X), b_col=colSums(X) + 0.1)
  # min-norm start
  res  <- do.call(tmpinv, c(kw, list(reduced=c(4, 4))))
  expect_identical(res$sweeps, 1L)
  expect_true(.close(res$x, do.call(tmpinv, kw)$x, 1e-10))
  idx  <- c(3, 17, 40, 41, 66) + 1
  kw   <- c(kw, list(M=diag(72)[idx, ], b_val=.vec(X)[idx] + 0.2))
  rho  <- do.call(.ls_residual, c(list(do.call(tmpinv, kw)$x), kw))
  res  <- do.call(tmpinv, c(kw, list(reduced=c(4, 4))))
  expect_gt(rho, 0.1)
  expect_lt(abs(do.call(.ls_residual, c(list(res$x), kw)) - rho), 1e-7)
})

test_that("reduced model warns if the sweeps do not converge", {
  X   <- .table(55, 10, 10, empty=0.5)                 # min-norm x < 0
  kw  <- list(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA),
              reduced=c(6, 6))
  expect_warning(res <- do.call(tmpinv, c(kw, sweep_limit=1L)),
                 "sweep_limit")
  expect_identical(res$sweeps, 1L)
  expect_identical(length(res$model), 4L)
  expect_no_warning(res <- do.call(tmpinv, kw))
  expect_gt(res$sweeps, 1L)
  expect_error(do.call(tmpinv, c(kw, sweep_limit=0L)), "sweep_limit",
               class="tmpinvError")
})

test_that("reduced model: known values and per-cell bounds", {
  X     <- .table(53, 10, 10)
  set.seed(53)
  idx   <- sort(sample.int(100L, 20L))
  kw    <- list(b_row=rowSums(X), b_col=colSums(X), M=diag(100)[idx, ],
                b_val=pmin(.vec(X)[idx], 1.5))
  lohi  <- rep(list(c(0, 1.5)), 100L)
  full  <- .no_fallback_warning(do.call(tmpinv, c(kw, list(bounds=lohi))))
  res   <- .no_fallback_warning(do.call(tmpinv, c(kw, list(bounds=lohi,
                                                           reduced=c(6,
                                                                     6)))))
  expect_true(min(res$x) >= 0 && max(res$x) <= 1.5)
  # traded off
  expect_lt(abs(do.call(.ls_residual, c(list(res$x), kw)) -
                do.call(.ls_residual, c(list(full$x), kw))), 1e-6)
  rows  <- (idx - 1L) %/% 10L
  cols  <- (idx - 1L) %%  10L
  expect_identical(vapply(res$model, function(v) nrow(v$A) - 10L,
                          integer(1L)),
                   c(sum(rows < 5 & cols < 5), sum(rows < 5 & cols >= 5),
                     sum(rows >= 5 & cols < 5), sum(rows >= 5 & cols >= 5)))
  kw    <- list(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA),
                reduced=c(6, 6))
  res   <- do.call(tmpinv, c(kw, zero_diagonal="exact"))
  expect_true(all(diag(res$x) == 0))
  res   <- do.call(tmpinv, c(kw, zero_diagonal=TRUE))  # soft, as M rows
  expect_identical(vapply(res$model, function(v) nrow(v$A), integer(1L)),
                   c(15L, 10L, 10L, 15L))
})

test_that("reduced model: symmetric = TRUE after the sweeps", {
  X   <- .table(56, 9, 9) * (1 - diag(9))
  X   <- (X + t(X)) / 2
  res <- tmpinv(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA),
                zero_diagonal="exact", symmetric=TRUE, reduced=c(5, 5))
  expect_true(.close(res$x, t(res$x), 0) && min(res$x) >= 0)
  expect_true(.close(rowSums(res$x), rowSums(X), 1e-7))
  expect_gt(res$sweeps, 1L)
  expect_true(all(diag(res$x) == 0))
  expect_false(any(res$replaced))
})

test_that("reduced model: input errors and the S warning", {
  X  <- .table(54, 6, 6)
  kw <- list(b_row=rowSums(X), b_col=colSums(X))
  expect_error(do.call(tmpinv, c(kw, list(reduced=c(2, 4)))), "(3, 3)",
               fixed=TRUE, class="tmpinvError")
  expect_error(tmpinv(b_row=c(sum(X[1:2, ]), sum(X[3:4, ]), sum(X[5:6, ])),
                      b_col=colSums(X), i=2, reduced=c(4, 4)), "Grouped",
               class="tmpinvError")
  expect_error(do.call(tmpinv, c(kw, list(M=matrix(1, 1L, 36L), b_val=1,
                                          reduced=c(4, 4)))),
               "identity", class="tmpinvError")
  expect_warning(do.call(tmpinv, c(kw, list(S=diag(12), reduced=c(4, 4)))),
                 "ignored")
})

# 4. Inconsistent totals, Step 2 and the passed options
test_that("inconsistent totals: rho, residual and status", {
  b_row <- c(1, 10, 10)
  b_col <- c(1, 10, 11)                                # 21 vs 22
  A     <- .ap_matrix(3, 3)
  b     <- c(b_row, b_col)
  res   <- tmpinv(b_row=b_row, b_col=b_col)
  r     <- sqrt(sum((b - A %*% .min_norm(A, b))^2))
  expect_lt(abs(res$model$rho - r), 1e-8)
  expect_lt(abs(res$model$residual - r), 1e-8)
  res   <- tmpinv(b_row=b_row, b_col=b_col, bounds=c(0, NA))
  r     <- .bounded_ls(A, b, rep(0, 9), rep(Inf, 9))$res
  expect_lt(abs(res$model$rho - r), 1e-8)
  expect_lt(abs(r - 0.408248), 1e-6)
  expect_lt(abs(res$model$residual - res$model$rho), 1e-7)
  expect_identical(res$model$status$step1, "converged")
  expect_identical(res$model$status$final, "optimal")
  expect_gte(min(res$x), 0)
  expect_false(.close(colSums(res$x), b_col, 1e-3))    # soft totals
  for (alpha in c(0, 0.5)) {                           # equal residual
    fit <- tmpinv(b_row=b_row, b_col=b_col, bounds=c(0, NA), alpha=alpha)
    expect_lt(abs(fit$model$residual - r), 1e-6)
    expect_true(.converged(fit$model))
  }
})

test_that("alpha is a single value in [0, 1]", {
  kw  <- list(b_row=B_ROW, b_col=B_COL, bounds=c(0, NA))
  expect_error(do.call(tmpinv, c(kw, list(alpha=c(0, 1)))), "single value",
               class="clspError")
  expect_error(do.call(tmpinv, c(kw, list(alpha=c(0, 1), reduced=c(3, 3)))),
               class="clspError")
  expect_error(do.call(tmpinv, c(kw, alpha=1.5)), "single value",
               class="clspError")
  # NULL means 1
  expect_identical(do.call(tmpinv, kw)$model$alpha, 1)
  res <- do.call(tmpinv, c(kw, alpha=0))
  expect_identical(res$model$alpha, 0)
  # CLARABEL for the Lasso, as in pyclsp 5.0.0
  expect_identical(res$model$status$solver, "CLARABEL")
  res <- do.call(tmpinv, c(kw, list(alpha=0.5, reduced=c(3, 3))))
  expect_true(all(vapply(res$model, function(v) v$alpha == 0.5,
                         logical(1L))))
})

test_that("options are passed to CLSP", {
  X   <- .table(61, 4, 4)
  idx <- c(2, 7, 12)
  kw  <- list(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA),
              M=diag(16)[idx, ], b_val=.vec(X)[idx] + 0.1)
  res <- do.call(tmpinv, c(kw, list(tolerance=1e-10, iteration_limit=20L,
                                    rcond=1e-6, scale=TRUE, r=3L,
                                    cond_tolerance=1e-12)))
  mod <- res$model
  expect_identical(mod$tolerance, 1e-10)
  expect_identical(mod$iteration_limit, 20L)
  expect_identical(mod$rcond, 1e-6)
  expect_true(mod$status$scale)
  expect_identical(mod$r_max, 3L)
  res <- do.call(tmpinv, c(kw, final=FALSE))
  expect_identical(res$model$status$final, "skipped")
  expect_null(res$model$rho)
  expect_true(.close(.vec(res$x), res$model$zhat[1:16], 0))
  res <- do.call(tmpinv, c(kw, solver="CLARABEL"))
  expect_identical(res$model$status$solver, "CLARABEL")
  expect_true(.converged(res$model))
})

# 5. Bounds input and replace_value
test_that("bounds input forms", {
  kw  <- list(b_row=B_ROW, b_col=B_COL)
  ref <- do.call(tmpinv, c(kw, list(bounds=c(0, NA))))$x
  for (bounds in list(list(c(0, NA)), rep(list(c(0, NA)), 9L),
                      rep(list(list(0, NULL)), 9L), list(0, NULL),
                      rep(list(c(0, Inf)), 9L), cbind(rep(0, 9), NaN),
                      matrix(c(0, NA), 9L, 2L, byrow=TRUE), c(0, NaN),
                      data.frame(lo=rep(0, 9), hi=Inf)))
    expect_true(.close(do.call(tmpinv, c(kw, list(bounds=bounds)))$x, ref,
                       1e-10))
  for (bounds in list(c(NA, NA), c(NaN, NaN), c(-Inf, Inf), list(NULL,
                                                                 NULL))) {
    res <- do.call(tmpinv, c(kw, list(bounds=bounds)))
    expect_null(res$model$bounds)
    expect_lt(res$x[1, 1], 0)
  }
  bad <- function(bounds, text)
    expect_error(do.call(tmpinv, c(kw, list(bounds=bounds))), text,
                 fixed=TRUE, class="tmpinvError")
  bad(rep(list(c(0, NA)), 8L), "length")
  bad(c(2, 1), "low ≤ high")
  bad(c(Inf, NA), "low ≤ high")
  bad(c(NA, -Inf), "low ≤ high")
  bad(rep(list(c(0, 1, 2)), 9L), "pair")
  bad(matrix(0, 9L, 3L), "pair")
  bad("x", "pair")
  bad(rep(0, 9), "pair")
  # a complex side signaled one of the messages above (list(0, 2+7i) a
  # length mismatch); pytmpinv: a NumPy complex scalar was made real
  for (bounds in list(c(0, 2+7i), list(c(0, 2+7i)), list(0, 2+7i),
                      list(list(0, 2+7i)), data.frame(lo=0, hi=2+7i),
                      cbind(rep(0, 9), 2+7i)))
    bad(bounds, "bounds must be real, not complex.")
  expect_error(tmpinv(b_row=1, b_col=c(1, 2)), "Minimum",
               class="tmpinvError")
  expect_error(tmpinv(b_row=c(1, 2)), "Both", class="tmpinvError")
})

test_that("replace_value replaces the cells of non-converged fits", {
  kw   <- list(b_row=B_ROW, b_col=B_COL, bounds=c(0, NA))
  local_mocked_bindings(.bvls=.step1_fails(function() TRUE),
                        .package="rclsp")
  res  <- do.call(tmpinv, kw)
  expect_identical(res$model$status$step1, "not converged: test")
  expect_true(all(is.na(res$x)) && all(res$replaced))
  expect_true(all(is.finite(res$model$x)))             # model kept intact
  res  <- do.call(tmpinv, c(kw, list(replace_value=NULL)))
  expect_false(any(res$replaced))
  expect_gte(min(res$x), 0)
  res  <- do.call(tmpinv, c(kw, replace_value=-1))
  expect_true(all(res$x == -1))
  env  <- new.env()
  env$calls <- 0L
  local_mocked_bindings(.bvls=.step1_fails(function() {
                          env$calls <- env$calls + 1L
                          env$calls %% 4L == 2L
                        }), .package="rclsp")
  X    <- .table(71, 8, 8)
  res  <- suppressWarnings(tmpinv(b_row=rowSums(X), b_col=colSums(X),
                                  bounds=c(0, NA), reduced=c(5, 5)))
  mask <- matrix(FALSE, 8L, 8L)
  # second block only one Step 1 per block
  mask[1:4, 5:8] <- TRUE
  expect_identical(env$calls, 4L * res$sweeps)
  expect_identical(res$replaced, mask)
  expect_true(all(is.na(res$x[mask])) && all(res$x[!mask] >= 0))
})

test_that("replace_value after symmetrization with asymmetric bounds", {
  X       <- matrix(c(0, 2, 1, 2, 0, 3, 1, 3, 0), 3L, byrow=TRUE)
  lohi    <- rep(list(c(0, NA)), 9L)
  lohi[[2]] <- c(0, 0.1)                               # x_12 <= 0.1 only
  res     <- tmpinv(b_row=rowSums(X), b_col=colSums(X), bounds=lohi,
                    symmetric=TRUE)
  mask    <- matrix(FALSE, 3L, 3L)
  mask[1, 2] <- mask[2, 1] <- TRUE
  expect_identical(res$replaced, mask)
  expect_true(all(is.na(res$x[mask])) && all(res$x[!mask] >= 0))
  expect_lte(res$model$x[1, 2], 0.1)                   # the CLSP fit
  res     <- tmpinv(b_row=rowSums(X), b_col=colSums(X), bounds=lohi,
                    symmetric=TRUE, replace_value=NULL)
  expect_false(any(res$replaced))
  expect_gt(res$x[1, 2], 0.1)
  expect_true(.close(res$x, t(res$x), 0))
})

test_that("i and j must be positive whole numbers", {
  for (v in list(1.9, 0, -1, NA_real_, Inf, c(1, 2), "1")) {
    expect_error(tmpinv(b_row=c(2, 2), b_col=c(2, 2), i=v),
                 "i must be a positive whole number", class="tmpinvError")
    expect_error(tmpinv(b_row=c(2, 2), b_col=c(2, 2), j=v),
                 "j must be a positive whole number", class="tmpinvError")
  }
  expect_identical(dim(tmpinv(b_row=c(2, 2), b_col=c(2, 2), i=1)$x),
                   c(2L, 2L))
})

test_that("empty bounds are rejected", {
  for (bd in list(list(), numeric(0), matrix(numeric(0), 0L, 2L))) {
    expect_error(tmpinv(b_row=c(2, 2), b_col=c(2, 2), bounds=bd),
                 "Bounds length 0", class="tmpinvError")
    expect_error(tmpinv(b_row=c(2, 2), b_col=c(2, 2), bounds=bd,
                        zero_diagonal="exact"),
                 "Bounds length 0", class="tmpinvError")
  }
})

test_that("a malformed replace_value signals a tmpinvError", {
  # as.numeric("x") turned it into NA with a coercion warning
  for (v in list("x", c(1, 2), list(1)))
    expect_error(tmpinv(b_row=c(1, 1), b_col=c(1, 1), replace_value=v),
                 "replace_value must be NULL, NA or a number",
                 class="tmpinvError")
  # symmetric = "no" was FALSE for isTRUE() (pytmpinv: truthy), and complex
  # totals were made real (found in an external review)
  expect_error(tmpinv(b_row=c(1, 3), b_col=c(3, 1), symmetric="no"),
               "symmetric must be TRUE or FALSE", class="tmpinvError")
  expect_error(tmpinv(b_row=c(1i, 3), b_col=c(3, 1)),
               "b_row must be real, not complex", class="tmpinvError")
  # ragged lists for the totals or reduced signaled internal R errors
  expect_error(tmpinv(b_row=list(1, c(2, 3)), b_col=c(1, 2)),
               "b_row must be a numeric vector", class="tmpinvError")
  expect_error(tmpinv(b_row=c(1, 2), b_col=c(1, 2), reduced=list(1, c(2, 3))),
               "reduced must be a numeric vector", class="tmpinvError")
  # do.call() evaluated unevaluated expressions ("object not found")
  for (nm in c("S", "reduced")) {
    kw       <- list(b_row=c(1, 2), b_col=c(1, 2))
    kw[[nm]] <- quote(unknown_symbol)
    expect_error(do.call(tmpinv, kw, quote=TRUE),
                 paste(nm, "must be data, not an unevaluated expression"),
                 class="tmpinvError")
  }
  # functions, environments and pairlists signaled internal R errors
  for (v in list(function(...) 0, new.env(), pairlist(a=1, b=2)))
    expect_error(tmpinv(b_row=c(1, 2), b_col=c(1, 2), S=v),
                 "S must be a numeric matrix", class="tmpinvError")
  for (v in list(function(...) 0, new.env()))
    expect_error(tmpinv(b_row=c(1, 2), b_col=c(1, 2), reduced=v),
                 "reduced must be a numeric vector", class="tmpinvError")
})

test_that("totals shape, factors, huge groups and zero_diagonal", {
  # a 2 x 2 x 2 array of totals gave an 8 x 2 table, factors became their
  # level codes (row totals 2, 1), i = 1e300 signaled an invalid
  # 'length.out' and a data frame as zero_diagonal a coercion error (found
  # in an external review)
  for (kw in list(list(b_row=array(0, c(2, 2, 2)), b_col=c(0, 0)),
                  list(b_row=c(0, 0), b_col=array(0, c(2, 2, 2))),
                  list(b_row=matrix(0, 2, 2), b_col=c(0, 0))))
    expect_error(do.call(tmpinv, kw),
                 "must be a vector \\(or a matrix of one row or column\\)",
                 class="tmpinvError")
  expect_identical(dim(tmpinv(b_row=matrix(0, 2, 1), b_col=c(0, 0))$x),
                   c(2L, 2L))                          # one row or column
  for (kw in list(list(b_row=factor(c("red", "blue")), b_col=c(1, 2)),
                  list(b_row=c(1, 2), b_col=factor(c(1, 2))),
                  list(b_row=c(1, 2), b_col=c(1, 2), M=diag(4)[1, , drop=FALSE],
                       b_val=factor(1))))
    expect_error(do.call(tmpinv, kw), "must be numeric, not a factor",
                 class="tmpinvError")
  for (kw in list(list(i=1e300), list(j=1e300), list(i=2^20, j=2^20)))
    expect_error(do.call(tmpinv, c(list(b_row=c(1, 2), b_col=c(1, 2)), kw)),
                 "i and j are too large", class="tmpinvError")
  for (zd in list(data.frame(a=1:2), NA, c(TRUE, FALSE), "yes", list(TRUE)))
    expect_error(tmpinv(b_row=c(1, 2), b_col=c(1, 2), zero_diagonal=zd),
                 "zero_diagonal must be TRUE, FALSE or \"exact\"",
                 class="tmpinvError")
  fit <- tmpinv(b_row=c(1, 2), b_col=c(1, 2), iteration_limit=1e300)
  expect_identical(fit$model$iteration_limit, .Machine$integer.max)
})

test_that("NULL tolerance, no slack columns, dates and solver", {
  # tolerance = NULL gave an NA replacement mask, and print() signaled
  # "missing value where TRUE/FALSE needed" (in the reduced model, "a" a
  # coercion warning); an S with 0 columns warned in max(); dates were used
  # as days since 1970; a vector of solvers signaled "the condition has
  # length > 1" (found in an external review)
  ref <- tmpinv(b_row=c(1, 2), b_col=c(1, 2))
  for (kw in list(list(tolerance=NULL), list(S=matrix(numeric(), 4L, 0L)))) {
    fit <- expect_silent(do.call(tmpinv, c(list(b_row=c(1, 2),
                                                b_col=c(1, 2)), kw)))
    expect_identical(fit$x, ref$x)
    expect_false(anyNA(fit$replaced))
    expect_output(print(fit), "full model")
  }
  kw <- list(b_row=1:6, b_col=1:6, reduced=c(3, 3))
  expect_identical(do.call(tmpinv, c(kw, list(tolerance=NULL)))$x,
                   do.call(tmpinv, kw)$x)
  for (tol in list("a", c(1e-8, 1e-8), -1))
    expect_error(do.call(tmpinv, c(kw, list(tolerance=tol))),
                 "tolerance must be a finite positive number",
                 class="clspError")
  d <- as.Date(c("2026-01-01", "2026-01-02"))
  for (kw in list(list(b_row=d, b_col=d),
                  list(b_row=c(1, 2), b_col=as.POSIXct(d, tz="UTC")),
                  list(b_row=c(1, 2), b_col=d - d[1L])))
    expect_error(do.call(tmpinv, kw), "must be numeric, not a date or time",
                 class="tmpinvError")
  expect_error(tmpinv(b_row=c(1, 2), b_col=c(1, 2),
                      solver=c("OSQP", "CLARABEL")),
               "solver must be NULL or the name of a CVXR solver",
               class="clspError")
})

test_that("a failing conversion method signals a tmpinvError", {
  # an S3 as.double() method that fails signaled its own simpleError in
  # as.numeric() (found in an external review)
  as.double.broken_vector <- function(x, ...) stop("conversion failed")
  registerS3method("as.double", "broken_vector", as.double.broken_vector)
  bad <- structure(c(1, 2), class="broken_vector")
  for (kw in list(list(b_row=bad, b_col=c(1, 2)),
                  list(b_row=c(1, 2), b_col=bad)))
    expect_error(do.call(tmpinv, kw), "must be a numeric vector",
                 class="tmpinvError")
  expect_error(tmpinv(b_row=c(1, 2), b_col=c(1, 2), M=diag(4)[1L, ],
                      b_val=structure(1, class="broken_vector")),
               "b_val must be a numeric vector", class="tmpinvError")
})

test_that("reduced and sweep_limit must be whole numbers", {
  # as.integer() truncated reduced = c(3.9, 3) and sweep_limit = 1.9 and
  # converted complex values, strings, dates and TRUE; a function as
  # sweep_limit signaled R's "cannot coerce type 'closure'" (found in an
  # external review)
  kw <- list(b_row=c(1, 2, 3, 4), b_col=c(1, 2, 3, 4))
  for (v in list(c(3.9, 3), c(3 + 2i, 3), c("3", "3"), as.Date(c(3, 3)),
                 c(TRUE, TRUE), c(3, 3, 99), c(3, NA), c(Inf, 3), c(0, 3),
                 factor(c(3, 3))))
    expect_error(do.call(tmpinv, c(kw, list(reduced=v))),
                 "reduced must be a pair of whole numbers",
                 class="tmpinvError")
  expect_error(do.call(tmpinv, c(kw, list(reduced=c(2, 3)))), "(3, 3)",
               class="tmpinvError", fixed=TRUE)
  ref <- do.call(tmpinv, c(kw, list(reduced=c(3, 3))))
  for (v in list(list(3, 3), c(3L, 3L), c(3, 3)))      # whole numbers
    expect_identical(do.call(tmpinv, c(kw, list(reduced=v)))$x, ref$x)
  expect_identical(do.call(tmpinv, c(kw, list(reduced=c(1e10, 1e10))))$x,
                   do.call(tmpinv, c(kw, list(reduced=c(5, 5))))$x)
  kw  <- c(kw, list(reduced=c(3, 3)))
  for (s in list(function() 3, "3", "a", NaN, Inf, 1.9, 0, -1, c(3, 3),
                 3 + 0i, TRUE, list(3), as.Date(3)))
    expect_error(do.call(tmpinv, c(kw, list(sweep_limit=s))),
                 "sweep_limit must be a positive whole number",
                 class="tmpinvError")
  for (s in list(5L, 5, 1e300))
    expect_identical(do.call(tmpinv, c(kw, list(sweep_limit=s)))$x, ref$x)
  expect_true(tmpinv(b_row=c(1, 2), b_col=c(1, 2),
                     sweep_limit="ignored")$full)      # full model
})

test_that("bounded Ridge works with the supported CVXR stack", {
  # CVXR 1.8.2 with S7 1.0.0 failed in CVXR::Variable() and every Step 2 fell
  # back to zhat; the projection on the active set is analytic
  m <- tmpinv(b_row=c(1, 2), b_col=c(1, 2),
              bounds=list(c(0, .1), c(0, Inf), c(0, Inf), c(0, Inf)), alpha=1)
  expect_identical(m$model$status$final, "optimal")
  expect_equal(as.numeric(m$x), c(.1, .9, .9, 1.1), tolerance=1e-8)
})

# 3.0.1: r > 1 in the reduced model, units in the reduced model, M as an array
test_that("the reduced model rejects r > 1 with more than one block", {
  M4 <- diag(16)[c(1, 6, 11, 16), ]
  kw <- list(b_row=rep(1, 4), b_col=rep(1, 4), M=M4, b_val=rep(1, 4),
             bounds=c(0, NA))
  expect_error(do.call(tmpinv, c(kw, list(r=2L, reduced=c(3, 3)))),
               "r > 1", class="tmpinvError")
  expect_equal(do.call(tmpinv, c(kw, list(r=1L, reduced=c(3, 3))))$x,
               diag(4), tolerance=1e-6)
  expect_equal(do.call(tmpinv, c(kw, list(r=2L)))$x, diag(4),
               tolerance=1e-8)
})

test_that("the reduced model does not depend on the units", {
  T4  <- matrix(c(7, 1, 4, 0, 1, 8, 2, 4, 0, 2, 9, 3, 3, 5, 1, 6), 4L,
                byrow=TRUE)
  M4  <- diag(16)[c(1, 6, 11, 16), ]
  ref <- NULL
  for (s in c(1, 1e-4, 1e-9, 1e6)) {
    res <- tmpinv(b_row=rowSums(T4) * s, b_col=colSums(T4) * s, M=M4,
                  b_val=diag(T4) * s, bounds=c(0, NA), reduced=c(3, 3))
    expect_true(all(is.finite(res$x)))
    if (is.null(ref)) ref <- res
    expect_identical(res$sweeps, ref$sweeps)
    expect_equal(res$x / s, ref$x, tolerance=1e-6)
  }
})

test_that("M must be a matrix", {
  expect_error(tmpinv(b_row=c(1, 2), b_col=c(1, 2), M=array(0, c(1, 2, 2)),
                      b_val=1), "M must be a numeric matrix",
               class="tmpinvError")
})

# 3.1.0: stopping rule and check of the reduced model (external review)
test_that("reduced model: every cell meets the stopping rule", {
  # the sweeps stopped when max|dx| < tol * max|x| (1.49 here): after 22
  # sweeps at 0 to 0.22 on the unit diagonal (pytmpinv: 0.398), without a
  # warning
  for (bounds in list(c(0, NA), c(0, 2e8))) {
    out <- .d8(bounds=bounds)
    res <- out$res
    expect_true(.rclose(diag(res$x), diag(D8), 1e-6))
    expect_length(out$w, 0L)
    expect_true(res$converged)
    expect_true(res$check$change <= 1 && res$check$residual <= 1)
  }
  for (u in c(1e-9, 1e6)) {                            # the same sweeps
    out <- .d8(u)
    expect_identical(out$res$sweeps, res$sweeps)
    expect_length(out$w, 0L)
    expect_true(out$res$converged)
    expect_true(.rclose(diag(out$res$x), diag(D8) * u, 1e-6))
  }
  # totals above 1.3e154: ||b||_2 overflowed (pytmpinv), the floor was Inf,
  # and the sweeps stopped after one sweep, converged, 25 % off
  out <- .d8(1e160)                                    # CLSP: overflow too
  expect_gt(out$res$sweeps, 1L)
  expect_length(out$w, 0L)
  expect_true(out$res$converged)
  expect_true(.rclose(diag(out$res$x), diag(D8) * 1e160, 1e-6))
  # the limit warning includes q/(1 - q) of a slow contraction
  out <- .d8(sweep_limit=res$sweeps - 1L)
  expect_false(out$res$converged)
  expect_gt(out$res$check$change, 1)
  expect_length(out$w, 1L)
  expect_match(out$w, "sweep_limit", fixed=TRUE)
  expect_match(out$w, sprintf("%.3e", out$res$check$change), fixed=TRUE)
  expect_match(out$w, "q/(1 - q)", fixed=TRUE)
})

test_that("reduced model: a zero table and zero rows", {
  out <- .reduced(b_row=rep(0, 4), b_col=rep(0, 4), bounds=c(0, NA),
                  reduced=c(3, 3))
  expect_identical(out$res$sweeps, 1L)
  expect_true(out$res$converged)
  expect_length(out$w, 0L)
  expect_identical(out$res$check, list(change=0, residual=0))
  expect_true(all(out$res$x == 0))
  # a zero row and column (cells >= 0): each cell may keep a floor of
  # rounding (a false warning), and a sweep from an extrapolation is not a
  # stop (stopped with the zero row at 35 times its tolerance)
  set.seed(5015)
  m   <- sample(7:9, 1L)
  p   <- sample(7:9, 1L)
  X   <- matrix(runif(m * p, 0, 10), m, p)
  X[1:3, 1:3] <- 0
  X[sample(4:m, 1L), ] <- 0
  X[, sample(4:p, 1L)] <- 0
  idx <- sort(sample.int(m * p, round(0.1 * m * p)))
  out <- .reduced(b_row=rowSums(X), b_col=colSums(X),
                  M=diag(m * p)[idx, , drop=FALSE], b_val=.vec(X)[idx],
                  bounds=c(0, NA), reduced=c(4, 4))
  expect_length(out$w, 0L)
  expect_true(out$res$converged)
  expect_lte(out$res$check$residual, 1)
  expect_lt(sum(out$res$x[rowSums(X) == 0, ]), 1e-11)
  expect_true(.close(rowSums(out$res$x), rowSums(X), 1e-8))
})

test_that("reduced model: the check warns only if the totals agree", {
  # totals that disagree: no warning, settled at the least-squares fit
  # (warned with converged FALSE at the optimum of the full model)
  set.seed(13012)
  m   <- sample(6:9, 1L)
  p   <- sample(6:9, 1L)
  X   <- matrix(runif(m * p, 0, 10), m, p)
  idx <- sort(sample.int(m * p, 8L))
  kw  <- list(b_row=rowSums(X), b_val=.vec(X)[idx], M=diag(m * p)[idx, ],
              b_col=colSums(X) * (1 + 1e-2 * rnorm(p)), bounds=c(0, NA))
  out <- do.call(.reduced, c(kw, list(reduced=c(4, 4))))
  expect_length(out$w, 0L)
  expect_true(out$res$converged)
  expect_gt(out$res$check$residual, 1)
  expect_lt(abs(do.call(.ls_residual, c(list(out$res$x), kw)) -
                do.call(.ls_residual, c(list(do.call(.tmp, kw)$x), kw))), 1e-7)
  # a known value that conflicts with totals that agree: warned
  out <- .reduced(b_row=rep(2, 3), b_col=rep(2, 3),
                  M=diag(9)[1, , drop=FALSE], b_val=3, bounds=c(0, NA),
                  reduced=c(3, 3))
  expect_true(out$res$converged)
  expect_length(out$w, 1L)
  expect_match(out$w, "unmet", fixed=TRUE)
  expect_gt(out$res$check$residual, 1)
  # the full model has no sweeps
  full <- tmpinv(b_row=rep(2, 3), b_col=rep(2, 3))
  expect_null(full$converged)
  expect_null(full$check)
  expect_true(all(c("converged", "check") %in% names(full)))
})

test_that("reduced model: converged is FALSE after a replacement", {
  # converged was TRUE with the cells of a block replaced by NA (its fit
  # did not converge in the last sweep)
  X  <- .table(71, 8, 8)
  kw <- list(b_row=rowSums(X), b_col=colSums(X), bounds=c(0, NA),
             reduced=c(5, 5))
  for (rv in list(NA_real_, NULL)) {
    env       <- new.env()
    env$calls <- 0L
    out <- with_mocked_bindings(
             do.call(.reduced, c(kw, list(replace_value=rv))),
             .bvls=.step1_fails(function() {
               env$calls <- env$calls + 1L
               env$calls %% 4L == 2L
             }), .package="rclsp")
    expect_false(any(grepl("sweep_limit", out$w, fixed=TRUE)))
    expect_lte(out$res$check$change, 1)
    expect_false(out$res$converged)
    if (is.null(rv)) {                                 # kept, not replaced
      expect_false(any(out$res$replaced))
      expect_true(is.finite(out$res$check$residual))
    } else {
      expect_true(any(out$res$replaced))
      expect_true(is.nan(out$res$check$residual))
    }
  }
  res <- do.call(tmpinv, kw)
  expect_true(res$converged)
  expect_false(any(res$replaced))
})
