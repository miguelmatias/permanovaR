#' Estimate components of variation from EMS
#'
#' Solves `MS = EMS %*% components`. Negative estimates are retained
#' (they are valid ANOVA estimators). Percentages are only defined when
#' every estimate is non-negative.
#'
#' @keywords internal
variance_components <- function(ems, ms) {
  labs <- rownames(ems)
  ms_vec <- ms[labs]
  ok <- !is.na(ms_vec)
  est <- setNames(rep(NA_real_, length(labs)), labs)
  if (sum(ok) >= 1L) {
    A <- ems[ok, ok, drop = FALSE]
    sol <- try(solve(A, ms_vec[ok]), silent = TRUE)
    if (inherits(sol, "try-error")) {
      sol <- try(stats::lsfit(A, ms_vec[ok], intercept = FALSE)$coefficients,
                 silent = TRUE)
    }
    if (!inherits(sol, "try-error")) {
      est[ok] <- as.numeric(sol)
    }
  }
  sqroot <- safe_sqrt(est)
  pct <- if (any(is.na(est)) || any(est < 0, na.rm = TRUE)) {
    setNames(rep(NA_real_, length(est)), labs)
  } else {
    tot <- sum(est)
    if (tot <= 0) setNames(rep(NA_real_, length(est)), labs) else 100 * est / tot
  }
  data.frame(
    Source = labs,
    Estimate = as.numeric(est),
    Sq.root = as.numeric(sqroot),
    Percent = as.numeric(pct),
    row.names = labs,
    check.names = FALSE
  )
}
