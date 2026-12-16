test_that("permdisp returns a group test and mean distances", {
  set.seed(6)
  x <- rbind(matrix(rnorm(30, 0), 10, 3), matrix(rnorm(30, 2, 2), 10, 3))
  g <- gl(2, 10)
  D <- resemblance(x, "euclidean")
  pd <- permdisp(D, g, permutations = 49, pairwise = TRUE)
  expect_s3_class(pd, "mspermdisp")
  expect_equal(nrow(pd$aov), 2)
  expect_equal(length(pd$mean_distance), 2)
  expect_true(nrow(pd$pairwise) >= 1)
})

test_that("pco of Euclidean data matches prcomp scores up to sign", {
  set.seed(7)
  x <- scale(matrix(rnorm(40), 10, 4), scale = FALSE)
  pc <- pco(x, method_dist = "euclidean")
  pr <- stats::prcomp(x, center = TRUE, scale. = FALSE)
  expect_equal(abs(pc$values_kept[1]), pr$sdev[1]^2 * (nrow(x) - 1),
               tolerance = 1e-4)
  cor1 <- abs(stats::cor(pc$scores[, 1], pr$x[, 1]))
  expect_gt(cor1, 0.999)
})

test_that("distlm and dbrda_fit run on a small community", {
  set.seed(8)
  y <- matrix(rpois(80, 3), 16, 5)
  env <- data.frame(depth = rnorm(16), temp = rnorm(16))
  D <- resemblance(y, "bray")
  dl <- distlm(D, env, ~ depth + temp, selection = "forward",
               permutations = 19)
  expect_s3_class(dl, "msdistlm")
  expect_true(dl$r2 >= 0 && dl$r2 <= 1)
  db <- dbrda_fit(dl)
  expect_s3_class(db, "msdbrda")
  expect_true(ncol(db$scores) >= 1)
})

test_that("cap discriminant allocates and returns a trace p-value", {
  set.seed(9)
  x <- rbind(matrix(rnorm(40, 0), 10, 4), matrix(rnorm(40, 2), 10, 4))
  g <- gl(2, 10)
  D <- resemblance(x, "euclidean")
  fit <- cap(D, groups = g, m = 2, permutations = 19)
  expect_s3_class(fit, "mscap")
  expect_true(fit$allocation$correct >= 0.5)
  expect_true(is.finite(fit$trace))
})

test_that("pairwise_permanova returns group pairs", {
  set.seed(10)
  g <- gl(3, 6)
  y <- as.numeric(g) + rnorm(18)
  D <- resemblance(cbind(y, y + rnorm(18, sd = 0.1)), "euclidean")
  fit <- permanova(D, data.frame(g = g), ~ g, permutations = 19)
  pw <- pairwise_permanova(fit, "g", permutations = 19)
  expect_s3_class(pw, "mspairwise")
  expect_equal(nrow(pw$table), 3)
})

test_that("pool_terms absorbs a term into Residual", {
  set.seed(11)
  A <- gl(2, 8)
  B <- gl(2, 4, 16)
  y <- rnorm(16)
  D <- resemblance(cbind(y), "euclidean")
  des <- permanova_design(A = factor_spec("fixed"), B = factor_spec("fixed"))
  f1 <- permanova(D, data.frame(A, B), des, permutations = 0)
  f2 <- permanova(D, data.frame(A, B), des, permutations = 0, pool = "AxB")
  expect_false("AxB" %in% f2$aov$Source)
  expect_gt(f2$aov$df[f2$aov$Source == "Residual"],
            f1$aov$df[f1$aov$Source == "Residual"])
})

test_that("Type II SS are defined for a two-way design", {
  set.seed(12)
  A <- factor(rep(c("a", "b"), c(10, 6)))
  B <- factor(c(rep(c("x", "y"), 5), rep(c("x", "y"), 3)))
  y <- rnorm(16)
  D <- resemblance(cbind(y), "euclidean")
  des <- permanova_design(A = factor_spec("fixed"), B = factor_spec("fixed"))
  fit <- permanova(D, data.frame(A, B), des, permutations = 0, ss_type = 2)
  expect_equal(fit$ss_type, 2)
  expect_true(all(is.finite(fit$part$ss)))
})
