# follow-up outcomes are in periods 1 through J and X is the period-zero outcome

# period intercepts and baseline slopes with common effects by capped duration
fit_exposure_mean <- function(Y, X, Z, ell) {
  I <- nrow(Y)
  periods <- ncol(Y)
  duration <- pmin(outer(-Z, seq_len(periods), "+"), ell)
  treated <- which(duration >= 0L)
  effect_column <- duration[treated] + 1L
  indicators <- matrix(0, I * periods, ell + 1L)
  indicators[cbind(treated, effect_column)] <- 1

  baseline <- qr(cbind(1, X))
  if (baseline$rank != 2L) stop("The baseline covariate is constant.")
  # residualize the outcome and duration indicators within each period
  residual_Y <- qr.resid(baseline, Y)
  indicator_columns <- matrix(indicators, nrow = I)
  residual_indicators <- matrix(qr.resid(baseline, indicator_columns),
                                nrow = I * periods, ncol = ell + 1L)
  exposure_fit <- lm.fit(residual_indicators, as.vector(residual_Y))
  if (exposure_fit$rank != ell + 1L) stop("The allocation does not identify the fitted exposure effects.")
  Delta <- unname(exposure_fit$coefficients)
  treatment_mean <- matrix(0, I, periods)
  treatment_mean[treated] <- Delta[effect_column]
  residual <- qr.resid(baseline, Y - treatment_mean)
  list(Delta = Delta, residual = residual)
}

# fit both working correlations to the same residuals
fit_working_correlations <- function(residual) {
  J <- ncol(residual)
  previous <- seq_len(J - 1L)
  total_ss <- sum(residual^2)
  if (total_ss == 0) return(c(AR1 = 0, EXCH = 0))
  lag_ss <- sum(residual[, previous, drop = FALSE]^2)
  ar <- if (lag_ss == 0) 0 else
    sum(residual[, 1L + previous, drop = FALSE] *
        residual[, previous, drop = FALSE]) / lag_ss
  exch <- (sum(rowSums(residual)^2) - total_ss) / ((J - 1L) * total_ss)
  c(AR1 = max(-1 + 1e-8, min(1 - 1e-8, ar)),
    EXCH = max(-1 / (J - 1L) + 1e-8, min(1 - 1e-8, exch)))
}

# use supported periods and the latest available stabilized group
supported_contrasts <- function(counts, ell, d) {
  J <- length(counts)
  periods <- seq.int(d + 1L, J - 1L)
  group <- vapply(periods, function(j) {
    if (sum(counts[(j + 1L):J]) == 0L) return(0L)
    z <- j - d
    candidates <- if (d == ell) seq_len(z) else z
    active <- candidates[counts[candidates] > 0L]
    if (length(active)) max(active) else 0L
  }, integer(1))
  keep <- group > 0L
  if (!any(keep)) stop("No treated-versus-untreated contrast exists at the requested duration.")
  data.frame(j = periods[keep], z = group[keep])
}

# use centered covariances and the original mean of the restriction scores
projection_adjustment <- function(score, eta) {
  q <- ncol(eta)
  if (q == 0L) return(0)

  I <- length(score)
  mean_eta <- colMeans(eta)
  centered_eta <- sweep(eta, 2L, mean_eta, "-")
  b <- drop(crossprod(centered_eta, score - mean(score))) / I
  if (all(b == 0)) return(0)

  if (q == 1L) {
    variance <- mean(centered_eta^2)
    if (!is.finite(variance) || variance <= 0) stop("Degenerate scalar projection for nonzero b.")
    return((b / variance) * mean_eta)
  }

  # check the covariance in the original restriction coordinates
  H <- crossprod(centered_eta) / I
  R <- tryCatch(chol(H), error = function(e) NULL)
  if (!is.null(R)) {
    reciprocal_condition <- tryCatch(rcond(H, norm = "1"), error = function(e) NA_real_)
    if (is.finite(reciprocal_condition) && reciprocal_condition > sqrt(.Machine$double.eps)) {
      coefficient <- tryCatch(backsolve(R, forwardsolve(t(R), b)), error = function(e) NA_real_)
      adjustment <- sum(coefficient * mean_eta)
      if (is.finite(adjustment)) return(adjustment)
    }
  }

  # one conjugate gradient step, using a rescaled direction
  direction <- b / max(abs(b))
  variance <- mean(drop(centered_eta %*% direction)^2)
  if (!is.finite(variance) || variance <= 0) stop("Degenerate one-step projection for nonzero b.")
  slope <- sum(direction * b) / variance
  slope * sum(direction * mean_eta)
}

# column k+1 uses the first k untreated residuals
period_mean_scores <- function(residual, j, rho, correlation, group_weight,
                               tail_weight, cumulative_residual) {
  I <- nrow(residual)
  prediction <- matrix(0, I, j)
  history <- matrix(0, I, j)
  if (j > 1L) for (k in seq_len(j - 1L)) {
    if (correlation == "AR1") {
      prediction[, k + 1L] <- rho^(j - k) * residual[, k]
    } else {
      prediction[, k + 1L] <- rho / (1 + (k - 1L) * rho) * cumulative_residual[, k]
    }
    increment <- prediction[, k + 1L] - prediction[, k]
    history[, k + 1L] <- history[, k] + tail_weight[, k] * increment
  }
  # the common baseline prediction cancels in each within-period contrast
  treated <- history + group_weight[, seq_len(j), drop = FALSE] *
    (residual[, j] - prediction)
  untreated <- if (j < ncol(residual)) {
    history[, j] + tail_weight[, j] * (residual[, j] - prediction[, j])
  } else NULL
  list(treated = treated, untreated = untreated)
}

# the final period contributes treated-mean equalities
estimate_aipw <- function(fit, contrasts, durations, ell, counts, group_weight,
                          tail_weight, rho, correlation, cumulative_residual) {
  I <- nrow(fit$residual)
  periods <- ncol(fit$residual)
  summed <- matrix(0, I, length(contrasts))
  restrictions <- list()
  for (j in seq_len(periods)) {
    needed <- vapply(contrasts, function(cells) j %in% cells$j, logical(1))
    saturated <- if (j > ell) which(counts[seq_len(j - ell)] > 0L) else integer()
    if (!any(needed) && length(saturated) < 2L) next
    phi <- period_mean_scores(fit$residual, j, rho, correlation, group_weight,
                              tail_weight, cumulative_residual)
    for (t in which(needed)) {
      cells <- contrasts[[t]]
      z <- cells$z[match(j, cells$j)]
      summed[, t] <- summed[, t] + phi$treated[, z] - phi$untreated
    }
    if (length(saturated) >= 2L) {
      anchor <- max(saturated)
      restrictions[[length(restrictions) + 1L]] <-
        phi$treated[, saturated[saturated < anchor], drop = FALSE] - phi$treated[, anchor]
    }
  }
  eta <- if (length(restrictions)) do.call(cbind, restrictions) else matrix(0, I, 0L)
  vapply(seq_along(contrasts), function(t) {
    fit$Delta[durations[t] + 1L] +
      (mean(summed[, t]) - projection_adjustment(summed[, t], eta)) / nrow(contrasts[[t]])
  }, numeric(1))
}

estimate_trial <- function(Y, X, Z, ell, targets = "GTE") {
  I <- nrow(Y)
  periods <- ncol(Y)
  if (!is.matrix(Y) || !is.numeric(Y) || !is.numeric(X) || !is.numeric(Z) ||
      length(X) != I || length(Z) != I || any(!is.finite(c(Y, X, Z))) ||
      any(Z != floor(Z) | Z < 1L | Z > periods) || length(ell) != 1L ||
      !is.finite(ell) || ell != floor(ell) || ell < 0L || ell > periods - 2L ||
      !length(targets) || anyDuplicated(targets) || !all(targets %in% c("GTE", "CTE0")))
    stop("Invalid trial dimensions, exposure duration, adoption periods, or targets.")

  counts <- tabulate(Z, nbins = periods)
  durations <- as.integer(ifelse(targets == "GTE", ell, 0L))
  contrasts <- lapply(durations, function(d) supported_contrasts(counts, ell, d))
  fit <- fit_exposure_mean(Y, X, Z, ell)
  rho <- fit_working_correlations(fit$residual)

  # empty adoption groups have zero weight
  group_weight <- tail_weight <- matrix(0, I, periods)
  for (z in seq_len(periods)) {
    if (counts[z] > 0L) group_weight[, z] <- (Z == z) * (I / counts[z])
    later <- Z > z
    if (any(later)) tail_weight[, z] <- later * (I / sum(later))
  }
  cumulative_residual <- fit$residual
  for (j in seq.int(2L, periods))
    cumulative_residual[, j] <- cumulative_residual[, j - 1L] + fit$residual[, j]

  ipw <- vapply(contrasts, function(cells) {
    mean((group_weight[, cells$z, drop = FALSE] - tail_weight[, cells$j, drop = FALSE]) *
         Y[, cells$j, drop = FALSE])
  }, numeric(1))
  result <- cbind(
    'AIPW-AR(1)' = estimate_aipw(fit, contrasts, durations, ell, counts, group_weight,
                                 tail_weight, rho["AR1"], "AR1", cumulative_residual),
    'AIPW-EXCH' = estimate_aipw(fit, contrasts, durations, ell, counts, group_weight,
                                tail_weight, rho["EXCH"], "EXCH", cumulative_residual),
    IPW = ipw, OR = fit$Delta[durations + 1L])
  rownames(result) <- targets
  if (any(!is.finite(result))) stop("A trial produced a nonfinite estimate.")
  result
}
