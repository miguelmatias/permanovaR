# Permutation of residuals under a reduced model (Freedman & Lane) in
# unbalanced designs. Before 0.1.3 the reduced model was built by binding
# the terms' partial projections, which in unbalanced designs neither span
# the reduced model nor are orthogonal, so null terms got P near 1.

sim_ab <- function(seed, sizes, p = 10, muA_sd = 2, muB_sd = 2) {
  set.seed(seed)
  cells <- expand.grid(A = factor(1:3), B = factor(1:2))
  env <- cells[rep(seq_len(nrow(cells)), sizes), ]
  rownames(env) <- NULL
  n <- nrow(env)
  muA <- matrix(rnorm(3 * p, sd = muA_sd), 3)
  muB <- matrix(rnorm(2 * p, sd = muB_sd), 2)
  Y <- muA[as.integer(env$A), ] + muB[as.integer(env$B), ] +
    matrix(rnorm(n * p), n)
  list(Y = Y, env = env, d = stats::dist(Y))
}
unb_sizes <- c(2, 6, 3, 5, 4, 2)

# Hand-coded Freedman-Lane on the raw responses: the statistic's numerator
# projection is H_num, the reduced model is the full model minus the
# tested direction, H_red = H_full - H_num.
hat <- function(X) X %*% solve(crossprod(X), t(X))
fl_reference <- function(Y, env, H_num, df_num) {
  op <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(op))
  n <- nrow(Y)
  Xf <- stats::model.matrix(~ A * B, env)
  Hf <- hat(Xf)
  H_red <- Hf - H_num
  Fstat <- function(Z) {
    (sum(diag(t(Z) %*% H_num %*% Z)) / df_num) /
      (sum(diag(t(Z) %*% (diag(n) - Hf) %*% Z)) / (n - ncol(Xf)))
  }
  fit <- H_red %*% Y
  list(F0 = Fstat(Y), Fperm = function(perm) Fstat(fit + (Y - fit)[perm, ]))
}
num_hat <- function(env, type, term) {
  op <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(op))
  mm <- function(f) stats::model.matrix(f, env)
  switch(paste(type, term),
         "3 AxB" = hat(mm(~ A * B)) - hat(mm(~ A + B)),
         "3 A"   = hat(mm(~ A * B)) - hat(mm(~ A * B)[, -(2:3)]),
         "2 A"   = hat(mm(~ A + B)) - hat(mm(~ B)),
         "1 B"   = hat(mm(~ A + B)) - hat(mm(~ A)))
}

test_that("permuted pseudo-F equals hand-coded Freedman-Lane, Types I-III", {
  s <- sim_ab(1, unb_sizes)
  cases <- list(c(3, "AxB", 2), c(3, "A", 2), c(2, "A", 2), c(1, "B", 1))
  set.seed(42)
  perms <- replicate(25, sample.int(nrow(s$Y)), simplify = FALSE)
  for (cs in cases) {
    type <- as.integer(cs[1]); term <- cs[2]; df <- as.integer(cs[3])
    fit <- permanova(s$d, s$env, ~ A * B, ss_type = type, permutations = 0)
    ref <- fl_reference(s$Y, s$env, num_hat(s$env, type, term), df)
    expect_equal(fit$f_info[[term]]$F, ref$F0, tolerance = 1e-8)
    setup <- term_null_setup(term, fit$G, fit$part, fit$f_info, fit$design,
                             fit$mat, method = "reduced")
    pkg <- vapply(perms, function(pm)
      permuted_f(setup, pm, fit$part, fit$f_info, term), numeric(1))
    hand <- vapply(perms, ref$Fperm, numeric(1))
    expect_equal(pkg, hand, tolerance = 1e-8,
                 label = paste("Type", type, term))
  }
})

test_that("single unbalanced case agrees with the hand-coded P", {
  s <- sim_ab(1, unb_sizes)
  fit <- permanova(s$d, s$env, ~ A * B, ss_type = 3, permutations = 4999,
                   seed = 1)
  p_pkg <- fit$aov$P[fit$aov$Source == "AxB"]
  ref <- fl_reference(s$Y, s$env, num_hat(s$env, 3, "AxB"), 2)
  set.seed(2)
  Fp <- vapply(seq_len(4999), function(i) ref$Fperm(sample.int(nrow(s$Y))),
               numeric(1))
  p_hand <- (sum(Fp >= ref$F0 - 1e-12) + 1) / 5000
  expect_lt(abs(p_pkg - p_hand), 0.02)
  expect_lt(p_pkg, 0.99)
})

test_that("null interaction is calibrated in an unbalanced design", {
  skip_on_cran()
  pv <- vapply(seq_len(100), function(i) {
    s <- sim_ab(i, unb_sizes)
    f <- permanova(s$d, s$env, ~ A * B, ss_type = 3, permutations = 199,
                   seed = i)
    f$aov$P[f$aov$Source == "AxB"]
  }, numeric(1))
  expect_gte(mean(pv), 0.40)
  expect_lte(mean(pv), 0.60)
  expect_gte(mean(pv < 0.05), 0.01)
  expect_lte(mean(pv < 0.05), 0.10)
})

# The reduced-model fit must have no component in any projection the
# pseudo-F uses; otherwise dropping the fit x residual cross terms in G
# space would change the statistic.
reduced_is_orthogonal <- function(fit) {
  for (tm in names(fit$f_info)) {
    info <- fit$f_info[[tm]]
    if (is.na(info$F)) next
    setup <- term_null_setup(tm, fit$G, fit$part, fit$f_info, fit$design,
                             fit$mat, method = "reduced")
    Qr <- setup$Q_reduced
    if (!ncol(Qr)) next
    used <- c(list(fit$part$Q[[tm]], fit$part$Q_res),
              fit$part$Q[setdiff(names(info$den_terms), "Residual")])
    for (Q in used) {
      if (is.null(Q) || !ncol(Q)) next
      expect_lt(max(abs(crossprod(Qr, Q))), 1e-8, label = tm)
    }
  }
}

test_that("reduced model is orthogonal to the statistic in many designs", {
  set.seed(7)
  y <- matrix(rnorm(3 * 60), ncol = 3)
  crossed <- expand.grid(A = factor(1:3), B = factor(1:4), rep = 1:5)
  keep <- -c(1, 4, 9, 22, 30, 31, 47)
  nested <- expand.grid(rep = 1:4, Site = factor(1:3), Loc = factor(1:5))
  keep_n <- -c(1, 2, 7, 20, 33)
  for (ss in 1:3) {
    D <- resemblance(y[keep, ], method = "euclidean")
    reduced_is_orthogonal(permanova(D, crossed[keep, ], ~ A * B,
                                    ss_type = ss, permutations = 0))
    # mixed: unbalanced, so quasi-F denominators
    reduced_is_orthogonal(permanova(D, crossed[keep, ], ~ A * B, random = "B",
                                    ss_type = ss, permutations = 0))
    Dn <- resemblance(y[keep_n, ], method = "euclidean")
    des <- permanova_design(Loc = factor_spec("random"),
                            Site = factor_spec("random", nested_in = "Loc"))
    reduced_is_orthogonal(permanova(Dn, nested[keep_n, ], des, ss_type = ss,
                                    permutations = 0))
  }
})
