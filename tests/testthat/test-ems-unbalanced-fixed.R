test_that("unbalanced all-fixed crossed design tests every term against Residual", {
  set.seed(3)
  dat <- expand.grid(A = factor(1:3), B = factor(1:2), C = factor(1:3), rep = 1:4)
  dat <- dat[-c(5, 17, 40), ]          # make it unbalanced
  y <- matrix(rnorm(nrow(dat) * 4), ncol = 4)
  D <- resemblance(y, method = "euclidean")
  fit <- permanova(D, dat, ~ A * B * C, ss_type = 3, permutations = 0)
  dens <- vapply(fit$f_info, `[[`, character(1), "denominator")
  expect_true(all(dens == "Residual"))
  expect_false(any(vapply(fit$f_info, `[[`, logical(1), "quasi")))
  # matches the univariate Type III F from lm with sum-to-zero contrasts
  y1 <- y[, 1]
  D1 <- resemblance(cbind(y1), method = "euclidean")
  f1 <- permanova(D1, dat, ~ A * B * C, ss_type = 3, permutations = 0)
  op <- options(contrasts = c("contr.sum", "contr.poly")); on.exit(options(op))
  X <- stats::model.matrix(~ A * B * C, data = dat)
  a_cols <- attr(X, "assign") == 1L        # columns of main effect A
  rss_full <- sum(stats::lm.fit(X, y1)$residuals^2)
  rss_red <- sum(stats::lm.fit(X[, !a_cols, drop = FALSE], y1)$residuals^2)
  ms_res <- rss_full / (nrow(X) - ncol(X))
  ss_A <- rss_red - rss_full
  expect_equal(f1$aov$PseudoF[f1$aov$Source == "A"], (ss_A / 2) / ms_res, tolerance = 1e-6)
})

test_that("unbalanced mixed design still uses the random interaction as denominator", {
  set.seed(4)
  dat <- expand.grid(Trt = factor(1:2), Loc = factor(1:4), rep = 1:3)
  dat <- dat[-c(2, 9), ]
  y <- matrix(rnorm(nrow(dat) * 3), ncol = 3)
  D <- resemblance(y, method = "euclidean")
  fit <- permanova(D, dat, ~ Trt * Loc, random = "Loc", ss_type = 3, permutations = 0)
  den_trt <- fit$f_info[["Trt"]]
  expect_true(grepl("Loc", den_trt$denominator))
})

test_that("unbalanced EMS follow the unrestricted model whatever restricted_ems says", {
  set.seed(4)
  dat <- expand.grid(Trt = factor(1:2), Loc = factor(1:4), rep = 1:3)
  y <- matrix(rnorm(nrow(dat) * 3), ncol = 3)
  # balanced: restricted EMS, Loc over Residual
  D <- resemblance(y, method = "euclidean")
  fb <- permanova(D, dat, ~ Trt * Loc, random = "Loc", permutations = 0)
  expect_equal(fb$f_info$Loc$denominator, "Residual")
  # drop one observation: unrestricted EMS, Loc involves TrtxLoc
  keep <- -2
  Du <- resemblance(y[keep, ], method = "euclidean")
  fr <- permanova(Du, dat[keep, ], ~ Trt * Loc, random = "Loc", permutations = 0)
  fu <- permanova(Du, dat[keep, ], ~ Trt * Loc, random = "Loc", permutations = 0,
                  restricted_ems = FALSE)
  expect_equal(fr$ems, fu$ems)
  expect_gt(unname(fr$ems["Loc", "TrtxLoc"]), 0)
  expect_true("TrtxLoc" %in% names(fr$f_info$Loc$den_terms))
})
