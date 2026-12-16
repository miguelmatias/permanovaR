# Benchmark from PRIMER 6 + PERMANOVA+ 1.0.1, run by the package author on
# the synthetic data in inst/extdata/dummy_nested*.txt (see ?dummy_nested).
# PRIMER prints SS and MS to 2 decimals and pseudo-F to 4.

design_nested <- function() {
  permanova_design(
    Location = factor_spec("random"),
    Site = factor_spec("random", nested_in = "Location"),
    Area = factor_spec("random", nested_in = "Site")
  )
}

test_that("dummy_nested Type I Jaccard table matches PRIMER", {
  data(dummy_nested, package = "permanovaR")
  expect_equal(nrow(dummy_nested$counts), 80)
  expect_equal(ncol(dummy_nested$counts), 33)
  expect_equal(as.numeric(unique(rowSums(dummy_nested$counts))), 4)
  D <- resemblance(dummy_nested$counts, method = "jaccard", percent = TRUE)
  fit <- permanova(D, dummy_nested$meta, design_nested(), permutations = 0,
                   ss_type = 1)
  expect_equal(fit$aov$df, c(3, 4, 8, 64, 79))
  expect_equal(round(fit$aov$SS, 2),
               c(143918.37, 83773.24, 51911.11, 51200.00, 330802.72))
  expect_equal(round(fit$aov$MS[1:4], 2),
               c(47972.79, 20943.31, 6488.89, 800.00))
  expect_equal(round(fit$aov$PseudoF[1:3], 4), c(2.2906, 3.2276, 8.1111))
  expect_equal(round(fit$components$Estimate, 2),
               c(1351.47, 1445.44, 1137.78, 800.00))
  expect_equal(round(fit$components$Percent, 2),
               c(28.54, 30.53, 24.03, 16.90))
  expect_equal(unname(fit$ems["Location", c("Location", "Site(Location)",
                                            "Area(Site(Location))",
                                            "Residual")]),
               c(20, 10, 5, 1))
})

test_that("dummy_nested Location P is the exact PRIMER value", {
  data(dummy_nested, package = "permanovaR")
  D <- resemblance(dummy_nested$counts, method = "jaccard", percent = TRUE)
  fit <- permanova(D, dummy_nested$meta, design_nested(), permutations = 99,
                   ss_type = 1, seed = 1)
  # 8 sites, 105 distinct allocations to 4 locations: P = 1/105.
  expect_equal(round(fit$aov$P[1], 5), 0.00952)
  expect_equal(fit$aov$UniquePerms[1], 4)
})
