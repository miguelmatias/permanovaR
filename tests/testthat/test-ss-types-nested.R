# Reference SS from lm.fit with sum-to-zero contrasts. `assign` indexes the
# columns of each formula term; SS(T | keep) = RSS(keep) - RSS(keep + T).
ref_ss <- function(formula, data, y, term, drop_also = character()) {
  op <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(op))
  X <- stats::model.matrix(formula, data = data)
  labs <- c("(Intercept)", attr(stats::terms(formula), "term.labels"))
  col_term <- labs[attr(X, "assign") + 1L]
  rss <- function(cols) sum(stats::lm.fit(X[, cols, drop = FALSE], y)$residuals^2)
  ref <- !col_term %in% drop_also
  rss(ref & col_term != term) - rss(ref)
}

test_that("Type II SS match the marginal (SAS/car) definition, unbalanced", {
  set.seed(3)
  dat <- expand.grid(A = factor(1:3), B = factor(1:2), C = factor(1:3), rep = 1:4)
  dat <- dat[-c(5, 17, 40, 41, 60), ]
  y <- rnorm(nrow(dat)) + 0.7 * as.integer(dat$B)
  D <- resemblance(cbind(y), method = "euclidean")
  fit <- permanova(D, dat, ~ A * B * C, ss_type = 2, permutations = 0)
  ss <- setNames(fit$aov$SS, fit$aov$Source)
  expect_equal(unname(fit$aov$df[1:7]), c(2, 1, 2, 2, 4, 2, 4))
  expect_equal(ss[["A"]], ref_ss(~ A * B * C, dat, y, "A",
                                 c("A:B", "A:C", "A:B:C")), tolerance = 1e-8)
  expect_equal(ss[["B"]], ref_ss(~ A * B * C, dat, y, "B",
                                 c("A:B", "B:C", "A:B:C")), tolerance = 1e-8)
  expect_equal(ss[["AxB"]], ref_ss(~ A * B * C, dat, y, "A:B", "A:B:C"),
               tolerance = 1e-8)
  expect_equal(ss[["AxBxC"]], ref_ss(~ A * B * C, dat, y, "A:B:C"),
               tolerance = 1e-8)
})

test_that("Type II = Type I = Type III in a balanced crossed design", {
  set.seed(5)
  dat <- expand.grid(A = factor(1:3), B = factor(1:4), rep = 1:3)
  y <- rnorm(nrow(dat))
  D <- resemblance(cbind(y), method = "euclidean")
  ss <- sapply(1:3, function(t)
    permanova(D, dat, ~ A * B, ss_type = t, permutations = 0)$aov$SS)
  expect_equal(ss[, 2], ss[, 1], tolerance = 1e-8)
  expect_equal(ss[, 3], ss[, 1], tolerance = 1e-8)
})

test_that("Type III keeps the parent's df in a balanced nested design", {
  data(dummy_nested, package = "permanovaR")
  D <- resemblance(dummy_nested$counts, method = "jaccard", percent = TRUE)
  des <- permanova_design(
    Location = factor_spec("random"),
    Site = factor_spec("random", nested_in = "Location"),
    Area = factor_spec("random", nested_in = "Site")
  )
  f1 <- permanova(D, dummy_nested$meta, des, permutations = 0, ss_type = 1)
  for (t in 2:3) {
    ft <- permanova(D, dummy_nested$meta, des, permutations = 0, ss_type = t)
    expect_equal(ft$aov$df, f1$aov$df)
    expect_equal(ft$aov$SS, f1$aov$SS, tolerance = 1e-8)
    expect_equal(unname(ft$aov$PseudoF[1:3]), c(2.2906, 3.2276, 8.1111),
                 tolerance = 1e-4)
  }
})

test_that("unbalanced nested Type II/III SS match lm with within-parent coding", {
  set.seed(9)
  dat <- expand.grid(rep = 1:4, Site = factor(1:3), Loc = factor(1:4))
  dat <- dat[-c(1, 2, 3, 7, 20, 30, 31), ]
  y <- rnorm(nrow(dat)) + as.integer(dat$Loc)
  D <- resemblance(cbind(y), method = "euclidean")
  des <- permanova_design(Loc = factor_spec("fixed"),
                          Site = factor_spec("fixed", nested_in = "Loc"))
  f3 <- permanova(D, dat, des, ss_type = 3, permutations = 0)
  f2 <- permanova(D, dat, des, ss_type = 2, permutations = 0)
  expect_equal(unname(f3$aov$df[1:3]), c(3, 8, nrow(dat) - 12))
  expect_equal(f3$aov$SS[1], ref_ss(~ Loc + Loc:Site, dat, y, "Loc"),
               tolerance = 1e-8)
  expect_equal(f2$aov$SS[1], ref_ss(~ Loc + Loc:Site, dat, y, "Loc", "Loc:Site"),
               tolerance = 1e-8)
  expect_equal(f3$aov$SS[2], ref_ss(~ Loc + Loc:Site, dat, y, "Loc:Site"),
               tolerance = 1e-8)
  # unique site labels give the same table as labels reused within Loc
  dat_u <- dat
  dat_u$Site <- factor(paste(dat$Loc, dat$Site))
  fu <- permanova(D, dat_u, des, ss_type = 3, permutations = 0)
  expect_equal(fu$aov$SS, f3$aov$SS, tolerance = 1e-8)
})

test_that("crossed x nested terms get their df under Type III, unbalanced", {
  set.seed(10)
  dat <- expand.grid(rep = 1:3, Trt = factor(1:2), Site = factor(1:2),
                     Loc = factor(1:4))
  dat <- dat[-c(2, 15, 40, 41), ]
  y <- rnorm(nrow(dat)) + as.integer(dat$Trt)
  D <- resemblance(cbind(y), method = "euclidean")
  des <- permanova_design(Trt = factor_spec("fixed"),
                          Loc = factor_spec("random"),
                          Site = factor_spec("random", nested_in = "Loc"))
  fit <- permanova(D, dat, des, ss_type = 3, permutations = 0)
  ss <- setNames(fit$aov$SS, fit$aov$Source)
  expect_equal(unname(fit$aov$df[1:5]), c(1, 3, 4, 3, 4))
  fml <- ~ Trt * Loc + Loc:Site + Trt:Loc:Site
  expect_equal(ss[["Trt"]], ref_ss(fml, dat, y, "Trt"), tolerance = 1e-8)
  expect_equal(ss[["Loc"]], ref_ss(fml, dat, y, "Loc"), tolerance = 1e-8)
  expect_equal(ss[["Site(Loc)"]], ref_ss(fml, dat, y, "Loc:Site"),
               tolerance = 1e-8)
  expect_equal(ss[["TrtxLoc"]], ref_ss(fml, dat, y, "Trt:Loc"),
               tolerance = 1e-8)
  expect_true(all(is.finite(fit$aov$PseudoF[1:5])))
})
