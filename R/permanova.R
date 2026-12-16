#' Distance-based PERMANOVA with expected mean squares
#'
#' Partition a resemblance matrix according to a fixed, random, nested
#' or mixed ANOVA design, construct pseudo-F ratios from the
#' expectations of mean squares, and obtain p-values by design-aware
#' permutations.
#'
#' Each term is tested against the denominator implied by its expected
#' mean squares, and the same denominator names the exchangeable units,
#' following Anderson (2001a) and Anderson & ter Braak (2003). Where that
#' denominator is the residual for every term (one-way and fully fixed
#' designs), the results agree with [vegan::adonis2()], whose partitioning
#' of the resemblance matrix (McArdle & Anderson 2001) is the same.
#' Relative importance is reported as EMS-based components of variation,
#' as in PERMANOVA+.
#'
#' # Permutations
#'
#' *P*-values follow Anderson & ter Braak (2003) and the PERMANOVA+
#' manual (§1.17, §1.24). Two choices are kept separate:
#'
#' 1. **Exchangeable units** (not optional). The denominator of each
#'    pseudo-*F* names what is shuffled. Residual MS -> individual
#'    samples. A nested or interaction MS -> those blocks, with
#'    observations inside a block kept together and in order. On the
#'    [dummy_nested] geometry that means: Location shuffles the
#'    8 sites; Site shuffles the 16 areas; Area shuffles replicates.
#'    In a mixed model ([dummy_mixed]) the pairing changes: a fixed
#'    Treatment tested over Treatment × Location shuffles the 8
#'    treatment-by-location cells, and Location (random, restricted
#'    EMS) is tested against Residual.
#' 2. **How parents are removed**. The exact test (`method = "raw"`)
#'    restricts those shuffles inside parent levels (sites stay inside
#'    their location when testing Site, and so on). The default
#'    `method = "reduced"` residualises the reduced model instead of
#'    applying that extra restriction (Freedman & Lane 1983). Doing
#'    both at once collapses the null (for Site, 81 distinct *F*
#'    values instead of ~9999). `method = "full"` residualises the
#'    fitted model.
#'
#' `restricted = TRUE` (default) turns on the denominator-unit rule.
#' `restricted = FALSE` shuffles individual samples for every term.
#'
#' When the unit space is small (at most 8 blocks and no extra
#' restriction), the *P*-value is the exact fraction of unit
#' permutations with *F* >= *F*obs. For Location on this design that
#' is 105 distinct *F* values and a minimum *P* of 1/105 = 0.00952,
#' as PRIMER reports for this design. Otherwise *P* = (*n*(>=) + 1) /
#' (*n*perm + 1). The printed **Unique perms** column is the number
#' of distinct pseudo-*F* values, not distinct shuffle vectors.
#'
#' @param x A `dist` object, a square dissimilarity matrix, a Gower
#'   matrix, or a community/variable matrix (samples in rows).
#' @param data Data frame of predictors (factors and covariates) with
#'   one row per sample.
#' @param design A [permanova_design()] or a formula such as
#'   `~ Location / Site / Area` or `~ Treatment * Block`.
#' @param random When `design` is a formula, character vector of random
#'   factors, or `TRUE` to treat every factor as random.
#' @param ss_type Sums of squares: `1` sequential, `2` hierarchical,
#'   `3` partial (default).
#' @param permutations Number of permutations (default 999). Use `0`
#'   to skip permutation p-values.
#' @param method Permutation method. `"reduced"` (default) permutes
#'   residuals under the reduced model: fit every term except the
#'   tested term and its nested descendants, then shuffle the
#'   denominator units of those residuals. `"raw"` is the exact test
#'   (shuffle the same units inside parent levels, no residualisation).
#'   `"full"` permutes residuals under the fitted model. See
#'   *Permutations* below.
#' @param restricted Logical; use the denominator of each pseudo-*F*
#'   as the exchangeable units (`TRUE`, default). `FALSE` shuffles
#'   individual samples for every term.
#' @param restricted_ems Logical; use the restricted mixed-model EMS
#'   (fixed effects sum to zero). Matches PRIMER. Applies to balanced
#'   designs only: unbalanced designs always use quadratic-form EMS under
#'   the unrestricted model, so a random factor crossed with a fixed one
#'   is tested over their interaction (by quasi-*F*) rather than over
#'   the residual. See `vignette("methods", package = "permanovaR")`, section 5.2.
#' @param pool Character vector of term labels to absorb into the
#'   residual before testing.
#' @param method_dist,binary,percent Passed to [resemblance()] when
#'   `x` is a data matrix.
#' @param mc Logical; also compute Monte Carlo p-values from the
#'   asymptotic permutation distribution.
#' @param mc_n Number of Monte Carlo draws.
#' @param seed Optional random seed.
#' @param ... Ignored.
#' @return An object of class `permanovaR` with ANOVA table, EMS,
#'   pseudo-F construction and components of variation. The table
#'   (`$aov`) also holds `P_param`, the tabled-F probability of each
#'   pseudo-F. It is valid only for univariate data with normal errors
#'   (Euclidean distance on one variable), is not printed, and should not
#'   be used for multivariate data.
#' @references
#' Anderson, M. J. (2001a) A new method for non-parametric multivariate
#' analysis of variance. *Austral Ecology* **26**, 32–46.
#'
#' McArdle, B. H. and Anderson, M. J. (2001) Fitting multivariate
#' models to community data. *Ecology* **82**, 290–297.
#'
#' Anderson, M. J. and ter Braak, C. J. F. (2003) Permutation tests for
#' multi-factorial analysis of variance. *Journal of Statistical
#' Computation and Simulation* **73**, 85–113.
#' @export
#' @examples
#' set.seed(1)
#' n <- 24
#' loc <- gl(3, 8)
#' site <- gl(6, 4)
#' y <- as.numeric(loc) + rnorm(n)
#' D <- resemblance(cbind(y), method = "euclidean")
#' des <- permanova_design(
#'   Location = factor_spec("random"),
#'   Site = factor_spec("random", nested_in = "Location")
#' )
#' fit <- permanova(D, data.frame(Location = loc, Site = site), des,
#'                  permutations = 0)
#' fit
permanova <- function(x, data, design, random = NULL, ss_type = 3,
                      permutations = 999,
                      method = c("reduced", "raw", "full"),
                      restricted = TRUE,
                      restricted_ems = TRUE,
                      pool = NULL,
                      method_dist = "bray",
                      binary = FALSE,
                      percent = FALSE,
                      mc = FALSE,
                      mc_n = 999,
                      seed = NULL,
                      ...) {
  method <- match.arg(method)
  data <- as.data.frame(data)
  G <- prepare_gower(x, method = method_dist, binary = binary,
                     percent = percent)
  n <- nrow(G)
  check_square_n(n, data)
  if (inherits(design, "formula")) {
    design <- permanova_design(design, data = data, random = random)
  } else if (!inherits(design, "permanova_design")) {
    stop("'design' must be a permanova_design() or a formula.", call. = FALSE)
  }
  if (!is.null(pool)) {
    design <- pool_terms(design, pool)
  }
  mat <- materialize_design(design, data)
  part <- partition_ss(G, design, mat, ss_type = ss_type)
  ems <- expected_mean_squares(design, mat, part,
                               restricted = restricted_ems)
  ms <- ms_vector(part)
  dfv <- df_vector(part)
  f_info <- construct_pseudo_f(ems, ms, dfv)
  perm <- permute_terms(G, part, f_info, design, mat,
                        permutations = permutations,
                        method = method,
                        restricted = restricted,
                        seed = seed)
  comp <- variance_components(ems, ms)
  kinds <- component_kind(design)
  p_param <- parametric_p(f_info)
  p_mc <- if (isTRUE(mc)) {
    monte_carlo_p(G, part, f_info, nsim = mc_n, seed = seed)$p
  } else {
    NULL
  }

  term_names <- names(design$terms)
  aov <- data.frame(
    Source = c(term_names, "Residual", "Total"),
    df = c(unname(part$df), part$df_res, part$df_total),
    SS = c(unname(part$ss), part$ss_res, part$ss_total),
    MS = c(unname(ms[term_names]), unname(ms[["Residual"]]), NA_real_),
    PseudoF = c(unname(vapply(f_info, `[[`, numeric(1), "F")), NA, NA),
    P = c(unname(perm$p[term_names]), NA, NA),
    UniquePerms = c(unname(perm$unique[term_names]), NA, NA),
    stringsAsFactors = FALSE
  )
  if (!is.null(p_mc)) {
    aov$P_MC <- c(unname(p_mc[term_names]), NA, NA)
  }
  aov$P_param <- c(unname(p_param[term_names]), NA, NA)

  ems_text <- vapply(rownames(ems), function(rn) {
    coefs <- ems[rn, ]
    attr(coefs, "kinds") <- kinds
    format_ems_row(coefs)
  }, character(1))

  f_text <- lapply(f_info, function(info) {
    if (!isTRUE(info$quasi) && is.na(info$denominator)) {
      "no test (0 df)"
    } else if (isTRUE(info$quasi)) {
      paste0("MS(", info$numerator, ") / [", info$denominator, "]  (quasi-F)")
    } else {
      paste0("MS(", info$numerator, ") / MS(", info$denominator, ")")
    }
  })

  structure(
    list(
      aov = aov,
      ems = ems,
      ems_text = ems_text,
      f_info = f_info,
      f_text = f_text,
      components = comp,
      part = part,
      design = design,
      mat = mat,
      G = G,
      permutations = as.integer(permutations),
      perm_method = method,
      restricted = restricted,
      restricted_ems = restricted_ems,
      ss_type = as.integer(ss_type),
      Fperm = perm$Fperm,
      call = match.call()
    ),
    class = "permanovaR"
  )
}

#' @param object A fitted `permanovaR` object.
#' @export
#' @rdname permanova
anova.permanovaR <- function(object, ...) {
  object$aov
}
