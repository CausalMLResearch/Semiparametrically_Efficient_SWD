# fit period means and capped exposure effects separately by role
dyad_mean_fit <- function(Y, Z, ell) {
  I <- dim(Y)[1L]
  J <- dim(Y)[2L]
  duration <- pmin(outer(-Z, seq_len(J), "+"), ell)
  indicators <- outer(as.vector(duration), 0L:ell, "==") * 1
  role_outcomes <- matrix(Y, nrow = I * J, ncol = 2L)
  variables <- cbind(indicators, role_outcomes)
  centered <- variables
  for (j in seq_len(J)) {
    rows <- (j - 1L) * I + seq_len(I)
    centered[rows, ] <- sweep(variables[rows, , drop = FALSE], 2L,
                              colMeans(variables[rows, , drop = FALSE]), "-")
  }
  n_effects <- ell + 1L
  responses <- n_effects + seq_len(2L)
  fit <- lm.fit(centered[, seq_len(n_effects), drop = FALSE], centered[, responses, drop = FALSE])
  if (fit$rank != n_effects)
    stop("The assigned rollout does not identify all fitted exposure-duration effects.")
  residual <- array(fit$residuals, dim = c(I, J, 2L))
  list(or = mean(fit$coefficients[n_effects, ]), residual = residual)
}

# one conjugate gradient step using dyad-level scores
dyad_projection <- function(score, restrictions) {
  if (!length(restrictions)) return(0)
  eta <- do.call(cbind, restrictions)
  mean_eta <- colMeans(eta)
  centered <- sweep(eta, 2L, mean_eta, "-")
  b <- drop(crossprod(centered, score - mean(score))) / length(score)
  scale <- max(abs(b))
  if (scale == 0) return(0)
  direction <- b / scale
  variance <- mean(drop(centered %*% direction)^2)
  if (!is.finite(variance) || variance <= 0)
    stop("A nonzero projection direction has zero or nonfinite variance.")
  sum(direction * b) * sum(direction * mean_eta) / variance
}

occupied_plateau_groups <- function(counts, j, ell) {
  which(counts[seq_len(j - ell)] > 0L)
}

dyad_aipw <- function(Sigma, residual, fit_or, ell, counts, group_weight, tail_weight) {
  I <- dim(residual)[1L]
  J <- dim(residual)[2L]
  p <- 2L * J
  if (!is.matrix(Sigma) || !is.numeric(Sigma) || any(dim(Sigma) != p) ||
      any(!is.finite(Sigma)) || !isSymmetric(unname(Sigma), tol = 1e-10, check.attributes = FALSE))
    stop("The trial working covariance must be a symmetric finite 2J-by-2J matrix.")
  L <- t(chol(Sigma))
  history_residual <- matrix(aperm(residual, c(1L, 3L, 2L)), nrow = I)
  innovations <- t(forwardsolve(L, t(history_residual)))
  patient <- 2L * seq_len(J) - 1L
  # each history increment uses both roles from the same day
  average_L <- (L[patient, , drop = FALSE] + L[patient + 1L, , drop = FALSE]) / 2
  residual_mean <- (residual[, , 1L] + residual[, , 2L]) / 2
  score <- numeric(I)
  restrictions <- list()
  for (j in seq.int(ell + 1L, J)) {
    saturated <- occupied_plateau_groups(counts, j, ell)
    if (j == J && length(saturated) < 2L) next
    prediction <- weighted <- matrix(0, I, j)
    for (k in seq_len(j - 1L)) {
      block <- (2L * k - 1L):(2L * k)
      increment <- drop(innovations[, block, drop = FALSE] %*% average_L[j, block])
      prediction[, k + 1L] <- prediction[, k] + increment
      weighted[, k + 1L] <- weighted[, k] + tail_weight[, k] * increment
    }
    treated <- weighted[, saturated, drop = FALSE] + group_weight[, saturated, drop = FALSE] *
      (residual_mean[, j] - prediction[, saturated, drop = FALSE])
    # use the latest occupied stabilized group in this period
    anchor <- length(saturated)
    if (j < J) {
      untreated <- weighted[, j] + tail_weight[, j] * (residual_mean[, j] - prediction[, j])
      score <- score + treated[, anchor] - untreated
    }
    if (anchor > 1L) {
      restrictions[[length(restrictions) + 1L]] <-
        treated[, seq_len(anchor - 1L), drop = FALSE] - treated[, anchor]
    }
  }
  fit_or + (mean(score) - dyad_projection(score, restrictions)) / (J - ell - 1L)
}

dyad_estimates <- function(Y, Z, counts, ell) {
  if (!is.array(Y) || !is.numeric(Y) || length(dim(Y)) != 3L || dim(Y)[3L] != 2L ||
      any(!is.finite(Y))) stop("Y must contain two finite role outcomes per dyad and period.")
  I <- dim(Y)[1L]
  J <- dim(Y)[2L]
  if (I < 3L || J < 3L)
    stop("The trial covariance fit needs at least three dyads and three experimental periods.")
  if (!is.numeric(Z) || length(Z) != I || any(!is.finite(Z)) ||
      any(Z != floor(Z) | Z < 1L | Z > J)) stop("Invalid dyad adoption periods.")
  if (!is.numeric(counts) || length(counts) != J || any(!is.finite(counts)) ||
      any(counts != tabulate(Z, nbins = J)))
    stop("The assigned adoption counts must equal the prespecified fixed counts.")
  if (!is.numeric(ell) || length(ell) != 1L || !is.finite(ell) ||
      ell != floor(ell) || ell < 0L || ell > J - 2L) stop("ell must be an integer from 0 to J-2.")
  if (counts[1L] == 0 || counts[J] == 0)
    stop("GTE support requires an occupied plateau group and positive probability of remaining untreated at each target period.")
  group_weight <- sweep(outer(Z, seq_len(J), "==") * 1, 2L, pmax(counts, 1L) / I, "/")
  tail_weight <- sweep(outer(Z, seq_len(J), ">") * 1, 2L, pmax(I - cumsum(counts), 1L) / I, "/")
  fit <- dyad_mean_fit(Y, Z, ell)
  Sigma <- fit_dyad_trial_covariance(Y, Z, ell)
  result <- dyad_aipw(Sigma, fit$residual, fit$or, ell, counts, group_weight, tail_weight)
  if (!is.finite(result)) stop("The dyadic AIPW estimate is nonfinite.")
  c(AIPW = unname(result))
}
