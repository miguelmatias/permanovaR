#' Specify a factor in a PERMANOVA design
#'
#' @param type `"fixed"` or `"random"`.
#' @param nested_in Character vector of parent factor names, or `NULL`
#'   for a crossed factor.
#' @return An object of class `factor_spec`.
#' @examples
#' factor_spec("fixed")
#' factor_spec("random", nested_in = "Location")
#' @export
factor_spec <- function(type = c("fixed", "random"), nested_in = NULL) {
  type <- match.arg(type)
  if (!is.null(nested_in)) {
    nested_in <- as.character(nested_in)
  }
  structure(list(kind = "factor", type = type, nested_in = nested_in),
            class = "factor_spec")
}

#' Specify a quantitative covariate
#'
#' @return An object of class `covariate_spec`.
#' @examples
#' data(sim_nested)
#' D <- resemblance(sqrt(sim_nested$counts), method = "bray", percent = TRUE)
#' set.seed(1)
#' meta <- sim_nested$meta
#' meta$depth <- rnorm(nrow(meta))
#' des <- permanova_design(depth = covariate_spec(),
#'                         Location = factor_spec("fixed"))
#' permanova(D, meta, des, ss_type = 1, permutations = 199, seed = 1)
#' @export
covariate_spec <- function() {
  structure(list(kind = "covariate", type = "fixed", nested_in = NULL),
            class = c("covariate_spec", "factor_spec"))
}

#' Build a PERMANOVA design
#'
#' @param ... Named `factor_spec()` / `covariate_spec()` objects, or a
#'   single formula (e.g. `~ Location / Site / Area`).
#' @param data Optional data frame used when `...` is a formula.
#' @param random Character vector of random factor names, or `TRUE` to
#'   treat every factor as random. Ignored when specs are supplied
#'   directly.
#' @param interactions Logical; include crossed interactions among
#'   non-nested factors. Nested factors never generate extra
#'   interactions beyond the nesting chain.
#' @return An object of class `permanova_design`.
#' @export
#' @examples
#' des <- permanova_design(
#'   Location = factor_spec("random"),
#'   Site = factor_spec("random", nested_in = "Location"),
#'   Area = factor_spec("random", nested_in = "Site")
#' )
permanova_design <- function(..., data = NULL, random = NULL,
                             interactions = TRUE) {
  dots <- list(...)
  if (length(dots) == 1L && inherits(dots[[1]], "formula")) {
    return(design_from_formula(dots[[1]], data = data, random = random,
                               interactions = interactions))
  }
  if (length(dots) == 1L && inherits(dots[[1]], "permanova_design")) {
    return(dots[[1]])
  }
  if (!length(dots) || is.null(names(dots)) || any(names(dots) == "")) {
    stop("Supply named factor_spec() / covariate_spec() arguments.",
         call. = FALSE)
  }
  specs <- lapply(dots, function(x) {
    if (!inherits(x, "factor_spec")) {
      stop("Each argument must be a factor_spec() or covariate_spec().",
           call. = FALSE)
    }
    x
  })
  build_design(specs, interactions = interactions)
}

#' @keywords internal
design_from_formula <- function(formula, data = NULL, random = NULL,
                                interactions = TRUE) {
  if (is.null(data)) {
    vars <- all.vars(formula)
    specs <- lapply(vars, function(v) {
      is_rand <- isTRUE(random) || (is.character(random) && v %in% random)
      factor_spec(if (is_rand) "random" else "fixed")
    })
    names(specs) <- vars
    # honour nesting operators in the formula
    specs <- add_nesting_from_formula(specs, formula)
    return(build_design(specs, interactions = interactions))
  }
  tt <- stats::terms(formula, data = data)
  vars <- attr(tt, "term.labels")
  # Use the formula only to recover main variables and nesting
  main <- all.vars(formula)
  match_names(main, data)
  specs <- lapply(main, function(v) {
    if (is.numeric(data[[v]]) && !is.factor(data[[v]])) {
      return(covariate_spec())
    }
    is_rand <- isTRUE(random) || (is.character(random) && v %in% random)
    factor_spec(if (is_rand) "random" else "fixed")
  })
  names(specs) <- main
  specs <- add_nesting_from_formula(specs, formula)
  build_design(specs, interactions = interactions)
}

#' @keywords internal
add_nesting_from_formula <- function(specs, formula) {
  txt <- paste(deparse(formula), collapse = "")
  # A / B / C  => B nested in A, C nested in B
  if (grepl("/", txt, fixed = TRUE)) {
    parts <- trimws(unlist(strsplit(gsub("~", "", txt), "/", fixed = TRUE)))
    parts <- gsub("\\s+", "", parts)
    parts <- parts[nzchar(parts)]
    if (length(parts) >= 2L) {
      for (i in seq.int(2L, length(parts))) {
        if (!is.null(specs[[parts[i]]])) {
          specs[[parts[i]]]$nested_in <- parts[i - 1L]
        }
      }
    }
  }
  specs
}

#' @keywords internal
build_design <- function(specs, interactions = TRUE) {
  nms <- names(specs)
  for (nm in nms) {
    par <- specs[[nm]]$nested_in
    if (!is.null(par)) {
      missing <- setdiff(par, nms)
      if (length(missing)) {
        stop("Parent factor(s) of '", nm, "' not in design: ",
             paste(missing, collapse = ", "), call. = FALSE)
      }
      # expand nesting to the full ancestor chain
      specs[[nm]]$nested_in <- expand_ancestors(par, specs)
    }
  }
  factors <- nms[vapply(specs, function(s) s$kind == "factor", logical(1))]
  covariates <- nms[vapply(specs, function(s) s$kind == "covariate", logical(1))]
  terms <- expand_design_terms(specs, factors, covariates, interactions)
  structure(
    list(
      specs = specs,
      factors = factors,
      covariates = covariates,
      terms = terms,
      random = nms[vapply(specs, function(s) identical(s$type, "random"),
                          logical(1))],
      fixed = nms[vapply(specs, function(s) identical(s$type, "fixed"),
                         logical(1))]
    ),
    class = "permanova_design"
  )
}

#' @keywords internal
expand_ancestors <- function(parents, specs) {
  out <- unique(as.character(parents))
  changed <- TRUE
  while (changed) {
    changed <- FALSE
    extra <- unique(unlist(lapply(out, function(p) specs[[p]]$nested_in)))
    extra <- setdiff(extra, out)
    if (length(extra)) {
      out <- unique(c(extra, out))
      changed <- TRUE
    }
  }
  out
}

#' @keywords internal
expand_design_terms <- function(specs, factors, covariates, interactions) {
  terms <- list()
  # covariates first (fixed, 1 df each)
  for (cv in covariates) {
    terms[[cv]] <- list(
      name = cv,
      factors = cv,
      kind = "covariate",
      type = "fixed",
      nested = FALSE,
      label = cv
    )
  }
  nested <- factors[vapply(factors, function(f) !is.null(specs[[f]]$nested_in),
                           logical(1))]
  crossed <- setdiff(factors, nested)

  # nested terms: factor plus all ancestors
  for (f in factors) {
    anc <- specs[[f]]$nested_in
    facs <- unique(c(anc, f))
    label <- if (is.null(anc)) {
      f
    } else {
      paste0(f, "(", paste(rev_nest_label(f, specs), collapse = "("),
             paste(rep(")", length(anc)), collapse = ""))
    }
    # cleaner nested label: Site(Location), Area(Site(Location))
    label <- nested_label(f, specs)
    terms[[label]] <- list(
      name = label,
      factors = facs,
      kind = "factor",
      type = term_type(facs, specs),
      nested = !is.null(anc),
      label = label,
      source_factor = f
    )
  }

  if (isTRUE(interactions) && length(crossed) >= 2L) {
    for (k in 2:length(crossed)) {
      combos <- utils::combn(crossed, k, simplify = FALSE)
      for (cb in combos) {
        # skip combinations that mix a nested child; crossed only
        label <- paste(cb, collapse = "x")
        terms[[label]] <- list(
          name = label,
          factors = cb,
          kind = "interaction",
          type = term_type(cb, specs),
          nested = FALSE,
          label = label,
          source_factor = NA_character_
        )
      }
    }
  }

  # interactions of crossed factors with nested terms when the nested
  # factor is not already in the crossed set (e.g. Treatment x Site(Location))
  # Only generate crossed × top-level-nested when user listed both.
  # Default: generate A × nested-term if A is crossed and not an ancestor.
  if (isTRUE(interactions) && length(crossed) && length(nested)) {
    nest_term_names <- names(terms)[vapply(terms, function(t) isTRUE(t$nested),
                                           logical(1))]
    for (cr in crossed) {
      for (nt in nest_term_names) {
        facs <- unique(c(cr, terms[[nt]]$factors))
        if (cr %in% terms[[nt]]$factors) next
        label <- paste(c(cr, terms[[nt]]$label), collapse = "x")
        if (!is.null(terms[[label]])) next
        terms[[label]] <- list(
          name = label,
          factors = facs,
          kind = "interaction",
          type = term_type(facs, specs),
          nested = TRUE,
          label = label,
          source_factor = NA_character_
        )
      }
    }
  }

  terms
}

#' @keywords internal
nested_label <- function(f, specs) {
  anc <- specs[[f]]$nested_in
  if (is.null(anc)) {
    return(f)
  }
  # parent is the most immediate nesting factor
  immediate <- setdiff(anc, unlist(lapply(anc, function(p) specs[[p]]$nested_in)))
  if (!length(immediate)) {
    immediate <- anc[length(anc)]
  }
  immediate <- immediate[1]
  paste0(f, "(", nested_label(immediate, specs), ")")
}

#' @keywords internal
rev_nest_label <- function(f, specs) {
  anc <- specs[[f]]$nested_in
  if (is.null(anc)) f else c(f, rev_nest_label(anc[length(anc)], specs))
}

#' @keywords internal
term_type <- function(facs, specs) {
  types <- vapply(facs, function(f) specs[[f]]$type %||% "fixed", character(1))
  if (any(types == "random")) "random" else "fixed"
}

#' @export
print.permanova_design <- function(x, ...) {
  cat("PERMANOVA design\n")
  cat("Factors:\n")
  for (nm in names(x$specs)) {
    sp <- x$specs[[nm]]
    nest <- if (is.null(sp$nested_in)) "" else
      paste0(", nested in ", paste(sp$nested_in, collapse = ":"))
    cat(sprintf("  %s [%s, %s%s]\n", nm, sp$kind, sp$type, nest))
  }
  cat("Terms:\n")
  for (tm in x$terms) {
    cat(sprintf("  %s (%s)\n", tm$label, tm$type))
  }
  invisible(x)
}

#' @keywords internal
design_terms <- function(design) {
  design$terms
}

#' Evaluate a design against a data frame
#'
#' @keywords internal
materialize_design <- function(design, data) {
  vars <- names(design$specs)
  match_names(vars, data)
  data <- as.data.frame(data)
  n <- nrow(data)
  groups <- list()
  n_levels <- list()
  is_cov <- list()
  for (nm in vars) {
    if (design$specs[[nm]]$kind == "covariate") {
      groups[[nm]] <- as.numeric(data[[nm]])
      n_levels[[nm]] <- 2L
      is_cov[[nm]] <- TRUE
    } else {
      groups[[nm]] <- droplevels(as.factor(data[[nm]]))
      n_levels[[nm]] <- nlevels(groups[[nm]])
      is_cov[[nm]] <- FALSE
    }
  }
  # unique grouping for each term (used as Z incidence)
  term_groups <- list()
  term_nlev <- numeric(length(design$terms))
  names(term_nlev) <- names(design$terms)
  for (i in seq_along(design$terms)) {
    tm <- design$terms[[i]]
    if (identical(tm$kind, "covariate")) {
      term_groups[[tm$label]] <- groups[[tm$factors]]
      term_nlev[[tm$label]] <- 2L
    } else {
      facs <- tm$factors
      # for nested terms use the full ancestor chain so groups are unique
      term_groups[[tm$label]] <- interaction_id(data, facs)
      term_nlev[[tm$label]] <- nlevels(term_groups[[tm$label]])
    }
  }
  # per-parent levels for Cornfield-Tukey (levels of f within parents)
  per_parent_levels <- list()
  for (nm in vars) {
    if (isTRUE(is_cov[[nm]])) {
      per_parent_levels[[nm]] <- 2L
      next
    }
    par <- design$specs[[nm]]$nested_in
    if (is.null(par)) {
      per_parent_levels[[nm]] <- n_levels[[nm]]
    } else {
      parent_id <- interaction_id(data, par)
      child <- groups[[nm]]
      tab <- table(parent_id, child)
      # number of child levels per parent; take the typical (max) value
      per_parent_levels[[nm]] <- max(rowSums(tab > 0))
    }
  }
  residual_groups <- if (length(term_groups)) {
    interaction_id(data, vars[vapply(vars, function(v) !isTRUE(is_cov[[v]]),
                                     logical(1))])
  } else {
    factor(seq_len(n))
  }
  n_rep <- {
    tab <- table(residual_groups)
    if (!length(tab)) 1 else as.numeric(stats::median(tab))
  }
  # Balanced means equal replication in every cell, the same number of
  # levels of each nested factor within every parent cell, and no
  # covariates. Otherwise the quadratic-form EMS are used.
  nested_equal <- vapply(vars, function(nm) {
    if (isTRUE(is_cov[[nm]])) return(TRUE)
    par <- design$specs[[nm]]$nested_in
    if (is.null(par)) return(TRUE)
    tab <- table(interaction_id(data, par), groups[[nm]])
    length(unique(rowSums(tab > 0))) == 1L
  }, logical(1))
  balanced <- is_balanced_cells(residual_groups) && all(nested_equal) &&
    !any(unlist(is_cov))
  list(
    data = data,
    n = n,
    groups = groups,
    n_levels = n_levels,
    per_parent_levels = per_parent_levels,
    term_groups = term_groups,
    term_nlev = term_nlev,
    residual_groups = residual_groups,
    n_rep = n_rep,
    balanced = balanced
  )
}

#' Build model matrices for each term
#'
#' Uses sum-to-zero contrasts so Type III partial tests are well defined.
#' A nested factor is coded by contrasts among its levels *within* each
#' parent cell, so its columns never span the parent (coding it over all
#' cells would absorb the parent and leave it with 0 df under Type III).
#' Interactions are column-wise Kronecker products of the contrasts of
#' their leaf factors (factors that are not an ancestor of another factor
#' in the term), e.g. `Trt x Site(Location)` = Trt contrasts x Site
#' contrasts within Location.
#'
#' @keywords internal
term_model_matrices <- function(design, mat, contrasts = "contr.sum") {
  data <- mat$data
  X_list <- list()
  leaf_contrast <- function(f) {
    par <- design$specs[[f]]$nested_in
    if (is.null(par) || !length(par)) {
      contrast_matrix(data[[f]], contrasts, f)
    } else {
      within_parent_contrasts(data[[f]], interaction_id(data, par),
                              contrasts, f)
    }
  }
  for (tm in design$terms) {
    if (identical(tm$kind, "covariate")) {
      z <- as.numeric(data[[tm$factors]])
      z <- z - mean(z)
      X_list[[tm$label]] <- matrix(z, ncol = 1, dimnames = list(NULL, tm$label))
    } else if (length(term_leaves(tm$factors, design$specs)) == 1L) {
      X <- leaf_contrast(term_leaves(tm$factors, design$specs))
      if (ncol(X)) {
        colnames(X) <- paste0(tm$label, seq_len(ncol(X)))
      }
      X_list[[tm$label]] <- X
    } else {
      mm_parts <- lapply(term_leaves(tm$factors, design$specs), leaf_contrast)
      X <- mm_parts[[1]]
      if (length(mm_parts) > 1L) {
        for (k in 2:length(mm_parts)) {
          X <- column_kronecker(X, mm_parts[[k]])
        }
      }
      if (ncol(X)) {
        colnames(X) <- paste0(tm$label, seq_len(ncol(X)))
      }
      X_list[[tm$label]] <- X
    }
  }
  X_list
}

#' @keywords internal
contrast_matrix <- function(fac, contrasts, label) {
  fac <- droplevels(as.factor(fac))
  if (nlevels(fac) < 2L) {
    return(matrix(0, length(fac), 0))
  }
  contr <- if (identical(contrasts, "contr.sum")) {
    stats::contr.sum(nlevels(fac))
  } else {
    stats::contr.treatment(nlevels(fac))
  }
  X <- stats::model.matrix(~ fac, contrasts.arg = list(fac = contr))[, -1, drop = FALSE]
  if (ncol(X)) {
    colnames(X) <- paste0(label, seq_len(ncol(X)))
  }
  X
}

#' Factors of a term that are not an ancestor of another factor in it
#' @keywords internal
term_leaves <- function(facs, specs) {
  facs <- as.character(facs)
  ancestors <- unique(unlist(lapply(facs, function(f) specs[[f]]$nested_in)))
  setdiff(facs, ancestors)
}

#' Contrasts of a nested factor among its levels within each parent cell
#'
#' Block-diagonal coding: for every parent cell with k >= 2 child levels,
#' k - 1 sum-to-zero (or treatment) contrasts that are zero outside the
#' cell. Child labels may be reused across parents.
#'
#' @keywords internal
within_parent_contrasts <- function(child, parent, contrasts, label) {
  child <- as.factor(child)
  parent <- droplevels(as.factor(parent))
  n <- length(child)
  blocks <- list()
  for (p in levels(parent)) {
    idx <- which(parent == p)
    ch <- droplevels(child[idx])
    k <- nlevels(ch)
    if (k < 2L) next
    C <- if (identical(contrasts, "contr.sum")) {
      stats::contr.sum(k)
    } else {
      stats::contr.treatment(k)
    }
    B <- matrix(0, n, k - 1L)
    B[idx, ] <- C[as.integer(ch), , drop = FALSE]
    blocks[[length(blocks) + 1L]] <- B
  }
  if (!length(blocks)) {
    return(matrix(0, n, 0))
  }
  X <- do.call(cbind, blocks)
  colnames(X) <- paste0(label, seq_len(ncol(X)))
  X
}

#' @keywords internal
column_kronecker <- function(A, B) {
  if (!ncol(A)) return(B)
  if (!ncol(B)) return(A)
  out <- matrix(0, nrow(A), ncol(A) * ncol(B))
  col <- 1L
  for (j in seq_len(ncol(A))) {
    for (k in seq_len(ncol(B))) {
      out[, col] <- A[, j] * B[, k]
      col <- col + 1L
    }
  }
  out
}

#' @keywords internal
intercept_matrix <- function(n) {
  matrix(1, n, 1, dimnames = list(NULL, "(Intercept)"))
}

#' @keywords internal
cbind_terms <- function(X_list, include = NULL) {
  if (is.null(include)) {
    include <- names(X_list)
  }
  parts <- X_list[intersect(include, names(X_list))]
  parts <- parts[vapply(parts, ncol, integer(1)) > 0]
  if (!length(parts)) {
    return(matrix(0, nrow(X_list[[1]]), 0))
  }
  do.call(cbind, parts)
}

#' Drop or pool terms from a design
#'
#' @param design A `permanova_design`.
#' @param drop Character vector of term labels to remove from the model
#'   (their SS is left unpartitioned, i.e. absorbed into Residual).
#' @return The modified design.
#' @examples
#' des <- permanova_design(
#'   Location = factor_spec("random"),
#'   Site     = factor_spec("random", nested_in = "Location"),
#'   Area     = factor_spec("random", nested_in = "Site")
#' )
#' pool_terms(des, "Area(Site(Location))")
#' @export
pool_terms <- function(design, drop) {
  stopifnot(inherits(design, "permanova_design"))
  drop <- as.character(drop)
  keep <- setdiff(names(design$terms), drop)
  missing <- setdiff(drop, names(design$terms))
  if (length(missing)) {
    stop("Unknown term(s) to pool: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  design$terms <- design$terms[keep]
  design
}
