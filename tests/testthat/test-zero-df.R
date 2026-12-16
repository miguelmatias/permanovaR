test_that("a 0-df term gets no test instead of a spurious denominator", {
  set.seed(14)
  dat <- expand.grid(A = factor(1:4), rep = 1:4)
  # B is a coarsening of A, so under Type III it and AxB have no df left
  dat$B <- factor(ifelse(as.integer(dat$A) <= 2, "lo", "hi"))
  y <- matrix(rnorm(nrow(dat) * 3), ncol = 3)
  D <- resemblance(y, method = "euclidean")
  fit <- permanova(D, dat, ~ A * B, ss_type = 3, permutations = 49, seed = 1)
  zero <- fit$aov$Source[fit$aov$df == 0 & fit$aov$Source %in% names(fit$f_info)]
  expect_true(length(zero) >= 1L)
  for (tm in zero) {
    expect_true(is.na(fit$f_info[[tm]]$F))
    expect_true(is.na(fit$f_info[[tm]]$denominator))
    expect_identical(fit$f_text[[tm]], "no test (0 df)")
    expect_true(is.na(fit$aov$P[fit$aov$Source == tm]))
  }
  # terms with df > 0 never use a 0-df term as denominator
  for (tm in setdiff(names(fit$f_info), zero)) {
    expect_false(any(names(fit$f_info[[tm]]$den_terms) %in% zero))
  }
})
