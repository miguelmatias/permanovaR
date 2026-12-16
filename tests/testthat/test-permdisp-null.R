test_that("permdisp permutation P agrees with vegan::betadisper when dispersions differ", {
  skip_if_not_installed("vegan")
  set.seed(11)
  g <- gl(3, 15)
  sdv <- c(0.2, 1, 3)[as.integer(g)]
  y <- matrix(rnorm(45 * 4, sd = rep(sdv, 4)), ncol = 4)
  D <- vegan::vegdist(y, "euclidean")
  pd <- permdisp(D, g, type = "centroid", permutations = 499, seed = 1)
  bd <- vegan::betadisper(D, g, type = "centroid")
  vp <- vegan::permutest(bd, permutations = 499)
  expect_equal(pd$aov["Groups", "F"], vp$tab$F[1], tolerance = 1e-6)
  expect_lt(pd$aov["Groups", "P"], 0.01)
  expect_lt(vp$tab$`Pr(>F)`[1], 0.01)
})

test_that("permdisp P is roughly uniform-ish (not near 1) under H0", {
  set.seed(12)
  g <- gl(3, 12)
  y <- matrix(rnorm(36 * 3), ncol = 3)
  D <- resemblance(y, method = "euclidean")
  pd <- permdisp(D, g, permutations = 499, seed = 2)
  expect_gt(pd$aov["Groups", "P"], 0.01)
  expect_equal(pd$aov["Groups", "P"],
               stats::anova(stats::lm(pd$distances ~ g))$`Pr(>F)`[1], tolerance = 0.1)
})

test_that("permdisp permutes residuals: P equals vegan::permutest on the same permutations", {
  skip_if_not_installed("vegan")
  set.seed(13)
  g <- gl(3, 10)
  sdv <- c(0.5, 1, 1.5)[as.integer(g)]
  y <- matrix(rnorm(30 * 3, sd = rep(sdv, 3)), ncol = 3)
  D <- vegan::vegdist(y, "euclidean")
  pd <- permdisp(D, g, permutations = 0)
  perms <- t(replicate(199, sample.int(30)))
  Fp <- permdisp_fperm(pd$distances, g, perms)
  bd <- vegan::betadisper(D, g, type = "centroid")
  vp <- vegan::permutest(bd, permutations = perms)
  expect_equal(unname(Fp), unname(vp$perm), tolerance = 1e-8)
  expect_equal(permdisp_p(Fp, pd$aov["Groups", "F"]), vp$tab$`Pr(>F)`[1])
  # group means are not added back: permuted F does not carry the effect
  expect_lt(stats::median(Fp), pd$aov["Groups", "F"])
})
