test_that("dbRDA biplot has one row per predictor after distlm()", {
  set.seed(1)
  y <- matrix(rpois(30 * 6, 5), 30)
  env <- data.frame(depth = rnorm(30), temp = rnorm(30))
  D <- resemblance(y, method = "euclidean")
  r <- dbrda_fit(distlm(D, env, permutations = 0))
  expect_equal(rownames(r$biplot), c("depth", "temp"))
  expect_false(anyNA(r$biplot))
  # same result when the predictors are given directly
  r2 <- dbrda_fit(D, data = env, formula = ~ depth + temp)
  expect_equal(abs(r$biplot), abs(r2$biplot), tolerance = 1e-8)
})
