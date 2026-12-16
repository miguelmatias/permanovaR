#' Distance-based linear models (DISTLM)
#'
#' Partition a resemblance matrix against continuous (and optional
#' categorical) predictors, with permutation tests and model selection
#' (McArdle & Anderson 2001).
#'
#' @param x A `dist`, square matrix, Gower matrix, or data matrix.
#' @param data Data frame of predictors.
#' @param formula Optional formula on the right-hand side only,
#'   e.g. `~ depth + temp`. If `NULL`, every column of `data` is used
#'   additively.
#' @param selection `"none"`, `"forward"`, `"backward"`, `"stepwise"`,
#'   or `"best"`.
#' @param criterion `"aicc"`, `"aic"`, `"bic"`, `"r2"`, or `"adjr2"`.
#' @param permutations Number of permutations for tests.
#' @param method_dist,binary,percent Passed to [resemblance()].
#' @param seed Optional seed.
#' @return An object of class `msdistlm`.
#' @examples
#' data(sim_nested)
#' D <- resemblance(sqrt(sim_nested$counts), method = "bray", percent = TRUE)
#' set.seed(1)
#' env <- data.frame(depth = rnorm(80), temp = rnorm(80))
#' distlm(D, env, selection = "forward", permutations = 199, seed = 1)
#' @export
distlm <- function(x, data, formula = NULL,
                   selection = c("none", "forward", "backward",
                                 "stepwise", "best"),
                   criterion = c("aicc", "aic", "bic", "r2", "adjr2"),
                   permutations = 999,
                   method_dist = "bray",
                   binary = FALSE,
                   percent = FALSE,
                   seed = NULL) {
  selection <- match.arg(selection)
  criterion <- match.arg(criterion)
  if (!is.null(seed)) set.seed(seed)
  data <- as.data.frame(data)
  G <- prepare_gower(x, method = method_dist, binary = binary,
                     percent = percent)
  n <- nrow(G)
  check_square_n(n, data)
  if (is.null(formula)) {
    formula <- stats::as.formula(paste("~", paste(names(data), collapse = "+")))
  }
  Xall <- stats::model.matrix(formula, data)
  # drop intercept for predictor list, keep it in fits
  pred_names <- setdiff(colnames(Xall), "(Intercept)")
  if (!length(pred_names)) {
    stop("DISTLM needs at least one predictor.", call. = FALSE)
  }
  X_pred <- Xall[, pred_names, drop = FALSE]
  groups <- split_predictor_columns(formula, data, X_pred)

  ss_tot <- sum(diag(G))
  marginal <- marginal_tests(G, Xall, groups, permutations)
  chosen <- switch(
    selection,
    none = names(groups),
    forward = select_forward(G, Xall, groups, criterion),
    backward = select_backward(G, Xall, groups, criterion),
    stepwise = select_stepwise(G, Xall, groups, criterion),
    best = select_best(G, Xall, groups, criterion)
  )
  sequential <- sequential_table(G, Xall, groups, chosen, permutations)
  X_sel <- cbind(1, X_pred[, unlist(groups[chosen], use.names = FALSE), drop = FALSE])
  fit <- qr_hat_ss(G, X_sel)
  r2 <- fit$ss / ss_tot
  p <- fit$rank - 1L
  adj <- if (n - p - 1L <= 0) NA_real_ else 1 - (1 - r2) * (n - 1) / (n - p - 1)
  crit_val <- information_criteria(ss_tot - fit$ss, n, fit$rank)
  structure(
    list(
      marginal = marginal,
      sequential = sequential,
      selected = chosen,
      selection = selection,
      criterion = criterion,
      criteria = crit_val,
      r2 = r2,
      adj_r2 = adj,
      ss_model = fit$ss,
      ss_total = ss_tot,
      G = G,
      X = X_sel,
      groups = groups,
      call = match.call()
    ),
    class = "msdistlm"
  )
}

#' @keywords internal
split_predictor_columns <- function(formula, data, X_pred) {
  tl <- attr(stats::terms(formula, data = data), "term.labels")
  if (!length(tl)) {
    return(list())
  }
  groups <- list()
  used <- character()
  for (tm in tl) {
    cols <- colnames(X_pred)
    # columns that start with the term name or match exactly
    hit <- cols[cols == tm | startsWith(cols, paste0(tm, ""))]
    # fallback: model.matrix names like FactorA, FactorB
    if (!length(hit)) {
      hit <- grep(paste0("^", gsub(":", "", tm)), cols, value = TRUE)
    }
    hit <- setdiff(hit, used)
    if (!length(hit)) {
      # last resort: assign remaining unused columns one at a time
      hit <- setdiff(cols, used)
      if (length(hit)) hit <- hit[1]
    }
    groups[[tm]] <- hit
    used <- c(used, hit)
  }
  groups
}

#' @keywords internal
information_criteria <- function(ss_res, n, q) {
  if (ss_res <= 0) ss_res <- .Machine$double.eps
  rss <- ss_res / n
  aic <- n * log(rss) + 2 * q
  aicc <- aic + 2 * q * (q + 1) / max(n - q - 1, 1)
  bic <- n * log(rss) + q * log(n)
  c(aic = aic, aicc = aicc, bic = bic)
}

#' @keywords internal
fit_subset <- function(G, Xall, groups, include) {
  n <- nrow(G)
  cols <- unique(unlist(groups[include], use.names = FALSE))
  X <- if (!length(cols)) {
    Xall[, "(Intercept)", drop = FALSE]
  } else {
    cbind(Xall[, "(Intercept)", drop = FALSE],
          Xall[, cols, drop = FALSE])
  }
  fit <- qr_hat_ss(G, X)
  ss_tot <- sum(diag(G))
  r2 <- fit$ss / ss_tot
  p <- max(fit$rank - 1L, 0L)
  adj <- if (n - p - 1L <= 0) NA_real_ else 1 - (1 - r2) * (n - 1) / (n - p - 1)
  ic <- information_criteria(ss_tot - fit$ss, n, fit$rank)
  list(ss = fit$ss, rank = fit$rank, r2 = r2, adjr2 = adj,
       aic = ic["aic"], aicc = ic["aicc"], bic = ic["bic"], X = X)
}

#' @keywords internal
criterion_value <- function(fit, criterion) {
  switch(criterion,
         aicc = unname(fit$aicc),
         aic = unname(fit$aic),
         bic = unname(fit$bic),
         r2 = -fit$r2,
         adjr2 = -fit$adjr2)
}

#' @keywords internal
marginal_tests <- function(G, Xall, groups, permutations) {
  ss_tot <- sum(diag(G))
  n <- nrow(G)
  rows <- lapply(names(groups), function(tm) {
    fit <- fit_subset(G, Xall, groups, tm)
    ss <- fit$ss
    df <- max(fit$rank - 1L, 1L)
    ss_res <- ss_tot - ss
    df_res <- n - fit$rank
    Fobs <- (ss / df) / (ss_res / max(df_res, 1))
    p <- perm_reg_p(G, fit$X, Fobs, permutations)
    data.frame(
      Variable = tm,
      df = df,
      SS = ss,
      PseudoF = Fobs,
      P = p,
      R2 = ss / ss_tot,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' @keywords internal
sequential_table <- function(G, Xall, groups, chosen, permutations) {
  if (!length(chosen)) {
    return(data.frame())
  }
  ss_tot <- sum(diag(G))
  n <- nrow(G)
  rows <- list()
  included <- character()
  ss_prev <- 0
  rank_prev <- 1L
  for (tm in chosen) {
    included <- c(included, tm)
    fit <- fit_subset(G, Xall, groups, included)
    ss_add <- fit$ss - ss_prev
    df_add <- max(fit$rank - rank_prev, 1L)
    ss_res <- ss_tot - fit$ss
    df_res <- n - fit$rank
    Fobs <- (ss_add / df_add) / (ss_res / max(df_res, 1))
    p <- perm_reg_p(G, fit$X, Fobs, permutations)
    rows[[tm]] <- data.frame(
      Variable = tm,
      df = df_add,
      SS = ss_add,
      PseudoF = Fobs,
      P = p,
      R2 = fit$r2,
      Cumul_R2 = fit$r2,
      stringsAsFactors = FALSE
    )
    ss_prev <- fit$ss
    rank_prev <- fit$rank
  }
  do.call(rbind, rows)
}

#' @keywords internal
perm_reg_p <- function(G, X, Fobs, nperm) {
  if (nperm < 1L || is.na(Fobs)) return(NA_real_)
  n <- nrow(G)
  n_ge <- 0
  ss_tot <- sum(diag(G))
  q <- qr(X, tol = 1e-10)$rank
  df <- max(q - 1L, 1L)
  df_res <- n - q
  for (b in seq_len(nperm)) {
    perm <- sample.int(n)
    Gp <- G[perm, perm]
    ss <- qr_hat_ss(Gp, X)$ss
    ss_res <- ss_tot - ss
    Fp <- (ss / df) / (ss_res / max(df_res, 1))
    if (!is.na(Fp) && Fp >= Fobs) n_ge <- n_ge + 1
  }
  (n_ge + 1) / (nperm + 1)
}

#' @keywords internal
select_forward <- function(G, Xall, groups, criterion) {
  remaining <- names(groups)
  chosen <- character()
  current <- fit_subset(G, Xall, groups, chosen)
  best <- criterion_value(current, criterion)
  repeat {
    if (!length(remaining)) break
    scores <- vapply(remaining, function(tm) {
      criterion_value(fit_subset(G, Xall, groups, c(chosen, tm)), criterion)
    }, numeric(1))
    i <- which.min(scores)
    if (scores[i] < best - 1e-10) {
      chosen <- c(chosen, remaining[i])
      remaining <- remaining[-i]
      best <- scores[i]
    } else {
      break
    }
  }
  chosen
}

#' @keywords internal
select_backward <- function(G, Xall, groups, criterion) {
  chosen <- names(groups)
  current <- fit_subset(G, Xall, groups, chosen)
  best <- criterion_value(current, criterion)
  repeat {
    if (length(chosen) <= 1L) break
    scores <- vapply(chosen, function(tm) {
      criterion_value(fit_subset(G, Xall, groups, setdiff(chosen, tm)),
                      criterion)
    }, numeric(1))
    i <- which.min(scores)
    if (scores[i] <= best + 1e-10) {
      chosen <- chosen[-i]
      best <- scores[i]
    } else {
      break
    }
  }
  chosen
}

#' @keywords internal
select_stepwise <- function(G, Xall, groups, criterion) {
  chosen <- select_forward(G, Xall, groups, criterion)
  # one backward pass
  if (length(chosen) > 1L) {
    current <- criterion_value(fit_subset(G, Xall, groups, chosen), criterion)
    improved <- TRUE
    while (improved && length(chosen) > 1L) {
      improved <- FALSE
      scores <- vapply(chosen, function(tm) {
        criterion_value(fit_subset(G, Xall, groups, setdiff(chosen, tm)),
                        criterion)
      }, numeric(1))
      i <- which.min(scores)
      if (scores[i] < current - 1e-10) {
        chosen <- chosen[-i]
        current <- scores[i]
        improved <- TRUE
      }
    }
  }
  chosen
}

#' @keywords internal
select_best <- function(G, Xall, groups, criterion) {
  nms <- names(groups)
  k <- length(nms)
  if (k > 16L) {
    warning("best subset limited to the first 16 predictors.", call. = FALSE)
    nms <- nms[seq_len(16L)]
    k <- 16L
  }
  best_set <- character()
  best <- Inf
  for (m in seq_len(k)) {
    combos <- utils::combn(nms, m, simplify = FALSE)
    for (cb in combos) {
      val <- criterion_value(fit_subset(G, Xall, groups, cb), criterion)
      if (val < best) {
        best <- val
        best_set <- cb
      }
    }
  }
  best_set
}
