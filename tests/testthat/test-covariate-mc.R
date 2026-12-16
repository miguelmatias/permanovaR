test_that("a covariate is a 1-df term in the ANOVA table", {
  set.seed(20)
  g <- gl(2, 10)
  z <- rnorm(20)
  y <- as.numeric(g) + 0.8 * z + rnorm(20)
  D <- resemblance(cbind(y), "euclidean")
  des <- permanova_design(
    z = covariate_spec(),
    g = factor_spec("fixed")
  )
  fit <- permanova(D, data.frame(g, z), des, permutations = 0, ss_type = 1)
  expect_true("z" %in% fit$aov$Source)
  expect_equal(unname(fit$part$df["z"]), 1)
})

test_that("monte carlo p-values are returned when mc = TRUE", {
  set.seed(21)
  g <- gl(2, 8)
  y <- as.numeric(g) + rnorm(16)
  D <- resemblance(cbind(y), "euclidean")
  fit <- permanova(D, data.frame(g = g), ~ g, permutations = 19,
                   mc = TRUE, mc_n = 19, seed = 21)
  expect_true("P_MC" %in% names(fit$aov))
  expect_true(is.finite(fit$aov$P_MC[1]))
})

test_that("unbalanced two-way still estimates EMS and F", {
  set.seed(22)
  A <- factor(rep(c("a", "b"), c(12, 6)))
  B <- factor(c(rep(c("x", "y"), 6), rep(c("x", "y"), 3)))
  y <- rnorm(18)
  D <- resemblance(cbind(y), "euclidean")
  des <- permanova_design(A = factor_spec("fixed"), B = factor_spec("random"))
  fit <- permanova(D, data.frame(A, B), des, permutations = 0)
  expect_false(fit$mat$balanced)
  expect_true(all(is.finite(fit$aov$SS)))
  expect_true(is.finite(fit$aov$PseudoF[1]))
})
