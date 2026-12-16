test_that("Gower matrix of Euclidean univariate data recovers SS", {
  set.seed(1)
  y <- rnorm(12)
  D <- resemblance(cbind(y), method = "euclidean")
  G <- gower_matrix(D)
  expect_equal(sum(diag(G)), sum((y - mean(y))^2), tolerance = 1e-8)
})

test_that("resemblance bray is in [0, 1] and symmetric", {
  x <- matrix(c(1, 2, 0, 4, 0, 1, 3, 1), 4, 2)
  d <- as.matrix(resemblance(x, method = "bray"))
  expect_true(all(d >= 0 & d <= 1 + 1e-12))
  expect_equal(d, t(d))
  expect_equal(unname(diag(d)), rep(0, 4))
})

test_that("percent Jaccard scales distances by 100", {
  x <- matrix(c(1, 0, 1, 1, 1, 0), 3, 2)
  d1 <- resemblance(x, method = "jaccard")
  d2 <- resemblance(x, method = "jaccard", percent = TRUE)
  expect_equal(as.numeric(d2), 100 * as.numeric(d1))
})
