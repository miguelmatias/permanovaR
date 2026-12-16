test_that("one-way Euclidean PERMANOVA matches aov SS and F", {
  set.seed(2)
  g <- gl(3, 8)
  y <- as.numeric(g) + rnorm(24)
  a <- stats::aov(y ~ g)
  tab <- stats::anova(a)
  D <- resemblance(cbind(y), "euclidean")
  fit <- permanova(D, data.frame(g = g), ~ g, permutations = 0, ss_type = 1)
  expect_equal(fit$aov$SS[fit$aov$Source == "g"], tab$`Sum Sq`[1],
               tolerance = 1e-6)
  expect_equal(fit$aov$SS[fit$aov$Source == "Residual"], tab$`Sum Sq`[2],
               tolerance = 1e-6)
  expect_equal(fit$aov$PseudoF[fit$aov$Source == "g"], tab$`F value`[1],
               tolerance = 1e-6)
  expect_equal(fit$f_info$g$denominator, "Residual")
})

test_that("nested random Euclidean matches aov SS and EMS F pairing", {
  set.seed(3)
  loc <- gl(4, 8)
  site <- gl(8, 4)
  y <- as.numeric(loc) + rnorm(32, sd = 0.5)
  a <- stats::aov(y ~ loc / site)
  tab <- stats::anova(a)
  D <- resemblance(cbind(y), "euclidean")
  des <- permanova_design(
    loc = factor_spec("random"),
    site = factor_spec("random", nested_in = "loc")
  )
  fit <- permanova(D, data.frame(loc, site), des, permutations = 0, ss_type = 1)
  expect_equal(unname(fit$part$ss[1]), unname(tab$`Sum Sq`[1]), tolerance = 1e-5)
  expect_equal(unname(fit$part$ss[2]), unname(tab$`Sum Sq`[2]), tolerance = 1e-5)
  expect_equal(fit$f_info$loc$denominator, names(fit$design$terms)[2])
  expect_equal(fit$f_info[[2]]$denominator, "Residual")
})

test_that("two-way fixed balanced Type I = Type III SS", {
  set.seed(4)
  A <- gl(2, 10)
  B <- gl(2, 5, 20)
  y <- as.numeric(A) + as.numeric(B) + rnorm(20)
  D <- resemblance(cbind(y), "euclidean")
  des <- permanova_design(A = factor_spec("fixed"), B = factor_spec("fixed"))
  f1 <- permanova(D, data.frame(A, B), des, permutations = 0, ss_type = 1)
  f3 <- permanova(D, data.frame(A, B), des, permutations = 0, ss_type = 3)
  expect_equal(f1$part$ss, f3$part$ss, tolerance = 1e-6)
})
