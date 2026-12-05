#' P-values for testing H0: beta(s,t) = const
#'
#' The p-value is the smallest significance level alpha at which the
#' (1 - alpha) simultaneous confidence band excludes `const` somewhere on the
#' (s, t) grid. Writing vm for the simulated sup-null distribution stored in the
#' fit, that smallest alpha is
#'
#'   P( vm >= max_{(s,t)} |betaHat(s,t) - const| / se(s,t) ),
#'
#' computed directly from the empirical distribution of `vm`.
#'
#' @param object gfmm2d model with `betaHat`, `betaHat.cov` and `vm`
#' @param const the constant value for the null hypothesis, default is 0 to test no effects
#' @return p-values of all covariates in gfmm2d model

pvalues.gfmm2d <- function(object, const = 0) {
  vm <- object$vm
  M <- ncol(vm)
  p_values <- rep(1, nrow(vm))
  for (p in seq_len(nrow(vm))) {
    betaHat <- as.vector(object$betaHat[[p]])
    se <- sqrt(diag(object$betaHat.cov[, , p]))
    # Observed sup statistic, on the same scale as the simulated null distribution.
    stat <- max(abs(betaHat - const) / se)
    # Finite-M correction of P(vm >= stat): (r + 1) / (M + 1).
    p_values[p] <- (1 + sum(vm[p, ] >= stat)) / (M + 1)
  }
  p_values
}

#' Smallest alpha at which one side of the SCB excludes `const`
#'
#' Binary search on alpha for one side of the simultaneous band, used by
#' [pvalues.gfmm2d_bisection()]. See [pvalues.gfmm2d()] for the direct
#' inversion, which gives the same answer.
#'
#' @param v simulated sup-null draws for one coefficient
#' @param betaHat estimated coefficient surface, as a vector
#' @param se standard errors, as a vector
#' @param const null value
#' @param side "upper" (test betaHat + q se < const) or "lower"
#' @param tol tolerance on alpha
#' @keywords internal
#' @noRd
.scb_alpha_bisection <- function(v, betaHat, se, const, side, tol) {
  alpha_left <- 0
  alpha_right <- 1
  while (alpha_right - alpha_left > tol) {
    alpha <- (alpha_left + alpha_right) / 2
    # type = 1 makes the empirical quantile agree with P(vm >= stat);
    # the default type = 7 interpolates and shifts alpha by O(1/M).
    qn <- quantile(v, 1 - alpha, type = 1, names = FALSE)
    hit <- if (side == "upper") {
      any(betaHat + qn * se < const)
    } else {
      any(betaHat - qn * se > const)
    }
    # Widen the band when it already excludes const; otherwise narrow it.
    if (hit) alpha_right <- alpha else alpha_left <- alpha
  }
  (alpha_left + alpha_right) / 2
}

#' P-values via binary search on the simultaneous confidence band
#'
#' Same target quantity as [pvalues.gfmm2d()] -- the smallest alpha at which the
#' (1 - alpha) SCB excludes `const` -- but obtained by inverting the band with
#' two binary searches instead of counting the simulated null draws.
#'
#' The empirical quantile uses type = 1, matching P(vm >= stat). Alpha is
#' snapped to the nearest null-draw count, r = round(M * alpha), and returned
#' as (r + 1) / (M + 1), the same finite-M correction used by
#' [pvalues.gfmm2d()]. `tol` defaults to the Monte Carlo resolution 1/(M + 1).
#'
#' @inheritParams pvalues.gfmm2d
#' @param tol tolerance on alpha; default 1/(M + 1)
#' @return p-values of all covariates in gfmm2d model
pvalues.gfmm2d_bisection <- function(object, const = 0, tol = NULL) {
  vm <- object$vm
  M <- ncol(vm)
  if (is.null(tol)) tol <- 1 / (M + 1)
  p_values <- rep(1, nrow(vm))
  for (p in seq_len(nrow(vm))) {
    betaHat <- as.vector(object$betaHat[[p]])
    se <- sqrt(diag(object$betaHat.cov[, , p]))
    alpha_high <- .scb_alpha_bisection(vm[p, ], betaHat, se, const, "upper", tol)
    alpha_low <- .scb_alpha_bisection(vm[p, ], betaHat, se, const, "lower", tol)
    alpha <- min(alpha_low, alpha_high)
    r <- round(M * alpha)
    p_values[p] <- (r + 1) / (M + 1)
  }
  p_values
}
