# CAP trace statistic = sum of squared canonical correlations between the
# first m PCO axes and the groups (Anderson & Willis 2003).

hand_trace <- function(fit, groups) {
  X <- stats::model.matrix(~ groups)[, -1, drop = FALSE]
  sum(stats::cancor(fit$pco_scores, X)$cor^2)
}

test_that("discriminant CAP trace equals hand-coded sum of squared cancors", {
  data(sim_nested)
  D <- resemblance(sqrt(sim_nested$counts), method = "bray", percent = TRUE)
  g <- sim_nested$meta$Location
  for (m in c(1, 3, 6)) {
    fit <- cap(D, groups = g, m = m, permutations = 0)
    expect_equal(fit$trace, hand_trace(fit, g), tolerance = 1e-8)
    expect_equal(sum(fit$canonical_cor^2), fit$trace, tolerance = 1e-8)
    expect_lte(fit$trace, min(m, nlevels(g) - 1) + 1e-8)
  }
})

test_that("CAP trace is bounded when groups separate perfectly", {
  data(dummy_mixed)
  D <- resemblance(dummy_mixed$counts, method = "jaccard", percent = TRUE)
  fit <- cap(D, groups = dummy_mixed$meta$Treatment, permutations = 99,
             seed = 1)
  expect_equal(fit$trace, 1, tolerance = 1e-8)
  expect_equal(fit$p, 0.01)
})

test_that("CAP trace permutation P is calibrated under the null", {
  skip_on_cran()
  pv <- vapply(1:60, function(i) {
    set.seed(i)
    y <- matrix(rnorm(30 * 5), 30)
    g <- gl(3, 10)
    cap(resemblance(y, method = "euclidean"), groups = g, m = 3,
        permutations = 99, seed = i)$p
  }, numeric(1))
  expect_gt(mean(pv), 0.35)
  expect_lt(mean(pv), 0.65)
})
