test_that("method = 'full' gives small P for a strong effect and valid P under H0", {
  set.seed(31)
  d <- data.frame(A = gl(3, 8))
  Y <- matrix(rnorm(24 * 4), ncol = 4)
  Y[, 1] <- Y[, 1] + 3 * as.numeric(d$A)
  D <- resemblance(Y, method = "euclidean")
  fit <- permanova(D, d, ~ A, permutations = 199, method = "full", seed = 1)
  expect_lt(fit$aov$P[1], 0.05)
  ps <- replicate(40, {
    Y0 <- matrix(rnorm(24 * 4), ncol = 4)
    permanova(resemblance(Y0, method = "euclidean"), d, ~ A,
              permutations = 99, method = "full")$aov$P[1]
  })
  expect_lt(mean(ps == 1), 0.2)
  expect_gt(mean(ps), 0.3)
  expect_lt(mean(ps), 0.7)
})

test_that("Monte Carlo P agrees with the permutation P", {
  set.seed(32)
  d <- data.frame(A = gl(3, 8))
  Y <- matrix(rnorm(24 * 4), ncol = 4)
  Y[, 1] <- Y[, 1] + 1.5 * as.numeric(d$A)
  D <- resemblance(Y, method = "euclidean")
  fit <- permanova(D, d, ~ A, permutations = 999, mc = TRUE, mc_n = 999,
                   seed = 1)
  expect_lt(fit$aov$P_MC[1], 0.05)
  ps <- t(replicate(40, {
    Y0 <- matrix(rnorm(24 * 4), ncol = 4)
    f0 <- permanova(resemblance(Y0, method = "euclidean"), d, ~ A,
                    permutations = 199, mc = TRUE, mc_n = 199)
    c(f0$aov$P[1], f0$aov$P_MC[1])
  }))
  expect_gt(cor(ps[, 1], ps[, 2]), 0.9)
})

test_that("Monte Carlo P uses the EMS denominator in a nested design", {
  data(dummy_nested)
  D <- resemblance(dummy_nested$counts, method = "jaccard", percent = TRUE)
  des <- permanova_design(
    Location = factor_spec("random"),
    Site     = factor_spec("random", nested_in = "Location"),
    Area     = factor_spec("random", nested_in = "Site")
  )
  fit <- permanova(D, dummy_nested$meta, des, permutations = 0, mc = TRUE,
                   mc_n = 999, seed = 1)
  expect_true(all(is.finite(fit$aov$P_MC[1:3])))
  expect_gt(fit$aov$P_MC[1], fit$aov$P_MC[3])
})

test_that("unequal block sizes give true permutations", {
  site <- factor(rep(c("a1", "a2", "b1", "b2", "c1", "c2"), c(2, 4, 3, 3, 2, 4)))
  set.seed(33)
  for (i in 1:50) {
    p <- permanovaR:::shuffle_units(site)
    expect_setequal(p, seq_along(site))
    expect_equal(as.integer(table(site[p])), as.integer(table(site)))
  }
})

test_that("unequal numbers of nested levels count as unbalanced", {
  d <- data.frame(Location = factor(rep(c("A", "B", "C"), c(2, 3, 4) * 3)))
  d$Site <- factor(paste0(d$Location, c(rep(1:2, each = 3), rep(1:3, each = 3),
                                         rep(1:4, each = 3))))
  des <- permanova_design(Location = factor_spec("random"),
                          Site = factor_spec("random", nested_in = "Location"))
  mat <- permanovaR:::materialize_design(des, d)
  expect_false(mat$balanced)
  Y <- matrix(rnorm(nrow(d) * 2), ncol = 2)
  fit <- permanova(resemblance(Y, method = "euclidean"), d, des,
                   permutations = 0)
  expect_equal(unname(fit$ems["Location", "Location"]), 26 / 3, tolerance = 1e-8)
})
