#' Pairwise PERMANOVA comparisons
#'
#' Compare levels of a factor, optionally within each cell of one or
#' more other factors (the usual follow-up when an interaction is
#' significant).
#'
#' @param object A fitted [permanova()] object, or the same arguments
#'   as `permanova()` plus `factor`.
#' @param factor Name of the factor to compare.
#' @param within Optional character vector of factors that define cells.
#' @param permutations,method,ss_type,mc Passed to [permanova()].
#' @param ... Further arguments passed to [permanova()] when `object`
#'   is not already a fit.
#' @return An object of class `mspairwise`.
#' @examples
#' data(dummy_mixed)
#' D <- resemblance(dummy_mixed$counts, method = "jaccard", percent = TRUE)
#' fit <- permanova(D, dummy_mixed$meta, ~ Treatment * Location,
#'                  random = "Location", permutations = 199, seed = 1)
#' pairwise_permanova(fit, "Treatment", within = "Location",
#'                    permutations = 199)
#' @export
pairwise_permanova <- function(object, factor, within = NULL,
                               permutations = NULL,
                               method = NULL,
                               ss_type = NULL,
                               mc = FALSE,
                               ...) {
  if (!inherits(object, "permanovaR")) {
    stop("pairwise_permanova() expects a fitted permanova() object.",
         call. = FALSE)
  }
  data <- object$mat$data
  if (!factor %in% names(data)) {
    stop("Factor '", factor, "' not found in the design data.", call. = FALSE)
  }
  fac <- droplevels(as.factor(data[[factor]]))
  levs <- levels(fac)
  if (length(levs) < 2L) {
    stop("Need at least two levels for pairwise tests.", call. = FALSE)
  }
  nperm <- permutations %||% object$permutations
  meth <- method %||% object$perm_method
  sst <- ss_type %||% object$ss_type

  cells <- if (is.null(within)) {
    factor(rep("all", nrow(data)))
  } else {
    interaction_id(data, within)
  }

  rows <- list()
  G <- object$G
  for (cl in levels(cells)) {
    in_cell <- cells == cl
    cell_levs <- droplevels(fac[in_cell])
    avail <- levels(cell_levs)
    if (length(avail) < 2L) next
    pairs <- utils::combn(avail, 2, simplify = FALSE)
    for (pr in pairs) {
      keep <- in_cell & fac %in% pr
      if (sum(keep) < 3L) next
      data_sub <- droplevels(data[keep, , drop = FALSE])
      # drop factors that become single-level
      des_sub <- subset_design(object$design, data_sub)
      G_sub <- G[keep, keep, drop = FALSE]
      class(G_sub) <- class(G)
      attr(G_sub, "ss_total") <- sum(diag(G_sub))
      fit <- try(permanova(G_sub, data_sub, des_sub,
                           permutations = nperm,
                           method = meth,
                           ss_type = sst,
                           restricted = object$restricted,
                           restricted_ems = object$restricted_ems,
                           mc = mc,
                           ...),
                 silent = TRUE)
      if (inherits(fit, "try-error")) next
      row_aov <- fit$aov
      hit <- which(row_aov$Source == factor | row_aov$Source ==
                     object$design$terms[[factor]]$label)
      if (!length(hit)) {
        # the term may have a nested label
        hit <- which(vapply(row_aov$Source, function(s) {
          grepl(factor, s, fixed = TRUE)
        }, logical(1)))
      }
      if (!length(hit)) next
      hit <- hit[1]
      rows[[length(rows) + 1L]] <- data.frame(
        Within = if (is.null(within)) NA_character_ else as.character(cl),
        Groups = paste(pr, collapse = " vs "),
        df = row_aov$df[hit],
        SS = row_aov$SS[hit],
        MS = row_aov$MS[hit],
        t = safe_sqrt(row_aov$PseudoF[hit]),
        PseudoF = row_aov$PseudoF[hit],
        P = row_aov$P[hit],
        UniquePerms = row_aov$UniquePerms[hit],
        P_MC = if (!is.null(row_aov$P_MC)) row_aov$P_MC[hit] else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
  tab <- if (length(rows)) {
    do.call(rbind, rows)
  } else {
    data.frame()
  }
  structure(list(table = tab, factor = factor, within = within,
                 call = match.call()),
            class = "mspairwise")
}

#' @keywords internal
subset_design <- function(design, data) {
  keep_specs <- list()
  for (nm in names(design$specs)) {
    if (!nm %in% names(data)) next
    col <- data[[nm]]
    if (identical(design$specs[[nm]]$kind, "covariate")) {
      keep_specs[[nm]] <- design$specs[[nm]]
    } else if (nlevels(droplevels(as.factor(col))) >= 2L) {
      keep_specs[[nm]] <- design$specs[[nm]]
    }
  }
  if (!length(keep_specs)) {
    stop("No factors with >= 2 levels remain in the pairwise subset.",
         call. = FALSE)
  }
  # drop nesting parents that were removed
  for (nm in names(keep_specs)) {
    par <- keep_specs[[nm]]$nested_in
    if (!is.null(par)) {
      keep_specs[[nm]]$nested_in <- intersect(par, names(keep_specs))
      if (!length(keep_specs[[nm]]$nested_in)) {
        keep_specs[[nm]]$nested_in <- NULL
      }
    }
  }
  do.call(permanova_design, keep_specs)
}
