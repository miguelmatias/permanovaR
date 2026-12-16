test_that("one-way community Bray-Curtis matches adonis2 SS and F", {
  skip_if_not_installed("vegan")
  data(dune, package = "vegan")
  data(dune.env, package = "vegan")
  D <- vegan::vegdist(dune, "bray")
  a2 <- vegan::adonis2(D ~ Management, data = dune.env, permutations = 0,
                       by = "terms")
  fit <- permanova(D, dune.env, ~ Management, permutations = 0, ss_type = 1)
  expect_equal(fit$aov$SS[1], a2$SumOfSqs[1], tolerance = 1e-6)
  expect_equal(fit$aov$SS[2], a2$SumOfSqs[2], tolerance = 1e-6)
  expect_equal(fit$aov$PseudoF[1], a2$F[1], tolerance = 1e-6)
})
