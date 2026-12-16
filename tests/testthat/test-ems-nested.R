test_that("nested random EMS pairs Location over Site", {
  data(sim_nested, package = "permanovaR")
  D <- resemblance(sim_nested$counts, "jaccard", percent = TRUE)
  des <- permanova_design(
    Location = factor_spec("random"),
    Site = factor_spec("random", nested_in = "Location"),
    Area = factor_spec("random", nested_in = "Site")
  )
  fit <- permanova(D, sim_nested$meta, des, permutations = 0, ss_type = 3)
  labs <- names(fit$design$terms)
  expect_true(grepl("Location", labs[1]))
  expect_true(grepl("Site", labs[2]))
  expect_true(grepl("Area", labs[3]))
  expect_equal(fit$f_info[[labs[1]]]$denominator, labs[2])
  expect_equal(fit$f_info[[labs[2]]]$denominator, labs[3])
  expect_equal(fit$f_info[[labs[3]]]$denominator, "Residual")
  # Type III must keep the nested parents' df (they used to be 0, F = NA)
  expect_equal(unname(fit$aov$df[1:3]), c(3, 4, 8))
  expect_true(all(is.finite(fit$aov$PseudoF[1:3])))
  # coefficients: n=5, areas=2, sites=2 => 20, 10, 5
  ems <- fit$ems
  expect_equal(unname(ems[labs[1], labs[1]]), 20, tolerance = 1e-6)
  expect_equal(unname(ems[labs[1], labs[2]]), 10, tolerance = 1e-6)
  expect_equal(unname(ems[labs[1], labs[3]]), 5, tolerance = 1e-6)
  expect_equal(unname(ems[labs[2], labs[2]]), 10, tolerance = 1e-6)
  expect_equal(unname(ems[labs[3], labs[3]]), 5, tolerance = 1e-6)
  # F is not MS / MS_Res for Location
  ms_loc <- fit$aov$MS[fit$aov$Source == labs[1]]
  ms_site <- fit$aov$MS[fit$aov$Source == labs[2]]
  ms_res <- fit$aov$MS[fit$aov$Source == "Residual"]
  expect_equal(fit$aov$PseudoF[fit$aov$Source == labs[1]],
               ms_loc / ms_site, tolerance = 1e-8)
  expect_equal(fit$f_info[[labs[1]]]$denominator, labs[2])
})

test_that("mixed two-way restricted EMS has no AB in E(MS_B)", {
  set.seed(5)
  A <- gl(3, 8)
  B <- gl(4, 2, 24)
  y <- rnorm(24)
  D <- resemblance(cbind(y), "euclidean")
  des <- permanova_design(A = factor_spec("fixed"), B = factor_spec("random"))
  fit <- permanova(D, data.frame(A, B), des, permutations = 0)
  ems <- fit$ems
  ab <- "AxB"
  expect_true(ab %in% rownames(ems))
  expect_equal(unname(ems["B", ab]), 0, tolerance = 1e-8)
  expect_gt(unname(ems["A", ab]), 0)
  expect_equal(fit$f_info$A$denominator, ab)
  expect_equal(fit$f_info$B$denominator, "Residual")
})
