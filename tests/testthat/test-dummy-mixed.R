# Benchmark from PRIMER 6 + PERMANOVA+ 1.0.1, run by the package author on
# the synthetic data in inst/extdata/dummy_mixed*.txt (see ?dummy_mixed).

design_mixed <- function() {
  permanova_design(
    Treatment = factor_spec("fixed"),
    Location = factor_spec("random")
  )
}

test_that("dummy_mixed restricted EMS pairs Treatment over the interaction", {
  data(dummy_mixed, package = "permanovaR")
  expect_equal(nrow(dummy_mixed$counts), 80)
  expect_equal(ncol(dummy_mixed$counts), 24)
  D <- resemblance(dummy_mixed$counts, method = "jaccard", percent = TRUE)
  fit <- permanova(D, dummy_mixed$meta, design_mixed(), permutations = 0,
                   ss_type = 1)
  expect_equal(fit$f_info$Treatment$denominator, "TreatmentxLocation")
  expect_equal(fit$f_info$Location$denominator, "Residual")
  expect_equal(unname(fit$ems["Location", "TreatmentxLocation"]), 0)
  expect_equal(unname(fit$ems["Treatment", "TreatmentxLocation"]), 10)
  expect_equal(fit$aov$df, c(1, 3, 3, 72, 79))
  # PRIMER printed 68253.52 for Treatment; the exact value is 68253.5147,
  # so SS are compared to within one part in a million, not by rounding.
  expect_equal(fit$aov$SS,
               c(68253.52, 124420.41, 44080.27, 57600.00, 294354.20),
               tolerance = 1e-6)
  expect_equal(round(fit$aov$PseudoF[1:3], 4), c(4.6452, 51.8418, 18.3668))
  expect_equal(round(fit$components$Estimate, 2),
               c(1339.00, 2033.67, 1389.34, 800.00))
})

test_that("dummy_mixed Treatment P is the exact PRIMER value", {
  data(dummy_mixed, package = "permanovaR")
  D <- resemblance(dummy_mixed$counts, method = "jaccard", percent = TRUE)
  fit <- permanova(D, dummy_mixed$meta, design_mixed(), permutations = 99,
                   ss_type = 1, seed = 1)
  # 8 treatment-by-location cells: P = 2/70.
  expect_equal(round(fit$aov$P[1], 5), 0.02857)
  expect_equal(fit$aov$UniquePerms[1], 27)
})
