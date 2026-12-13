# fit period means and one treatment coefficient for each capped duration
mobile_mean_fit <- function(Y, Z, ell) {
  n <- nrow(Y)
  J <- ncol(Y)
  duration <- pmin(outer(-Z, seq_len(J), "+"), ell)
  durations <- 0:ell
  p <- length(durations)
  B <- array(0, dim = c(n, p + 1L, J))
  for (j in seq_len(J)) {
    Xj <- outer(duration[, j], durations, "==")
    variables <- cbind(Xj, Y[, j])
    B[, , j] <- sweep(variables, 2L, colMeans(variables), "-")
  }
  stacked <- matrix(aperm(B, c(1L, 3L, 2L)), nrow = n * J)
  fit <- lm.fit(stacked[, seq_len(p), drop = FALSE], stacked[, p + 1L])
  if (fit$rank != p) stop("The assigned rollout does not identify all duration effects.")
  list(Delta = unname(fit$coefficients), residual = matrix(fit$residuals, nrow = n), B = B)
}

# cross-products for the profiled restricted likelihood
mobile_reml_terms <- function(B) {
  I <- dim(B)[1L]
  p <- dim(B)[2L]
  J <- dim(B)[3L]
  stacked <- function(periods) {
    matrix(aperm(B[, , periods, drop = FALSE], c(1L, 3L, 2L)), ncol = p)
  }
  cross <- crossprod(stacked(seq_len(J - 1L)), stacked(seq.int(2L, J)))
  edge <- B[, , 1L] + B[, , J]
  interior <- matrix(0, I, p)
  middle <- seq_len(J - 2L) + 1L
  for (k in middle) interior <- interior + B[, , k]
  edge_interior <- crossprod(edge, interior)
  list(I = I, J = J, df = (I - 1L) * J - (p - 1L),
       diagonal = crossprod(stacked(seq_len(J))),
       inner_diagonal = crossprod(stacked(middle)),
       adjacent = cross + t(cross), edge = crossprod(edge),
       edge_inner = edge_interior + t(edge_interior), inner = crossprod(interior))
}

# profile out the common covariance scale
mobile_reml_objective <- function(rho, share, x) {
  a <- share / (1 - share)
  h <- (2 + (x$J - 2L) * (1 - rho)) / (1 + rho)
  log_det <- (x$J - 1L) * log1p(-rho^2) + log1p(a * h)
  ar_cross <- (x$diagonal + rho^2 * x$inner_diagonal - rho * x$adjacent) / (1 - rho^2)
  ri_cross <- (x$edge + (1 - rho) * x$edge_inner + (1 - rho)^2 * x$inner) / (1 + rho)^2
  gram <- ar_cross - (a / (1 + a * h)) * ri_cross
  # the final pivot gives the generalized residual sum of squares
  L <- tryCatch(chol(gram), error = function(e) NULL)
  if (is.null(L)) return(1e20)
  pivots <- diag(L)
  q <- length(pivots)
  rss <- pivots[q]^2
  ((x$I - 1L) * log_det + 2 * sum(log(pivots[-q]))) / x$df + log(rss / x$df)
}

mobile_working_covariances <- function(fit, all_estimators) {
  J <- ncol(fit$residual)
  # a perfect mean fit needs no covariance adjustment
  scale <- max(1, max(abs(fit$B[, dim(fit$B)[2L], ])))
  if (max(abs(fit$residual)) <= length(fit$residual) * .Machine$double.eps * scale) {
    result <- list(AIPW = diag(J))
    if (all_estimators) result[["AIPW-EXCH"]] <- diag(J)
    return(result)
  }
  x <- mobile_reml_terms(fit$B)
  limit <- 1 - 1e-6
  criterion <- function(par) mobile_reml_objective(par[1L], par[2L], x)
  # include a zero random-intercept variance in the fit
  face <- optimize(function(rho) mobile_reml_objective(rho, 0, x),
                   interval = c(-limit, limit), tol = 1e-7)
  best <- c(face$minimum, 0)
  best_value <- face$objective
  converged <- FALSE
  starts <- list(best, c(0.35, 0.5))
  fit_joint <- function(start) {
    optim(start, criterion, method = "L-BFGS-B", lower = c(-limit, 0),
          upper = c(limit, limit), control = list(factr = 1e6, ndeps = c(1e-5, 1e-5)))
  }
  for (start in starts) {
    candidate <- fit_joint(start)
    if (candidate$convergence == 0L && is.finite(candidate$value)) {
      converged <- TRUE
      if (candidate$value < best_value) {
        best <- candidate$par
        best_value <- candidate$value
      }
    }
  }
  if (!converged) {
    retry <- nlminb(c(0.35, 0.5), criterion, lower = c(-limit, 0),
                    upper = c(limit, limit))
    if (retry$convergence != 0L || !is.finite(retry$objective))
      stop("Experimental random-intercept plus AR(1) REML did not converge.")
    if (retry$objective < best_value) best <- retry$par
  }
  lag <- abs(outer(seq_len(J), seq_len(J), "-"))
  result <- list(AIPW = (1 - best[2L]) * best[1L]^lag + best[2L])
  if (all_estimators) {
    exch <- optimize(function(correlation) mobile_reml_objective(0, correlation, x),
                     interval = c(-limit / (J - 1L), limit), tol = 1e-7)$minimum
    result[["AIPW-EXCH"]] <- (1 - exch) * diag(J) + exch
  }
  result
}

# one conjugate gradient step from zero
projection_adjustment <- function(score, eta) {
  if (ncol(eta) == 0L) return(0)
  mean_eta <- colMeans(eta)
  centered_eta <- sweep(eta, 2L, mean_eta, "-")
  b <- drop(crossprod(centered_eta, score - mean(score))) / length(score)
  if (all(b == 0)) return(0)

  direction <- b / max(abs(b))
  variance <- mean(drop(centered_eta %*% direction)^2)
  if (!is.finite(variance) || variance <= 0)
    stop("Invalid one-step denominator for a nonzero covariance direction.")
  slope <- sum(direction * b) / variance
  slope * sum(direction * mean_eta)
}

# accumulate untreated-history predictions from the whitened residuals
mobile_aipw <- function(fit, Sigma, ell, counts, group_weight, tail_weight, reference) {
  I <- nrow(fit$residual)
  J <- ncol(fit$residual)
  L <- t(chol(Sigma))
  innovation <- t(forwardsolve(L, t(fit$residual)))
  weighted_innovation <- innovation * tail_weight
  score <- numeric(I)
  restrictions <- list()
  for (j in seq.int(ell + 1L, J)) {
    saturated <- which(counts[seq_len(j - ell)] > 0L)
    if (j == J && length(saturated) <= 1L) next
    prediction <- history <- matrix(0, I, j)
    for (k in seq_len(j - 1L)) {
      prediction[, k + 1L] <- prediction[, k] + L[j, k] * innovation[, k]
      history[, k + 1L] <- history[, k] + L[j, k] * weighted_innovation[, k]
    }
    # use the latest occupied stabilized group as the reference
    treated <- history[, saturated, drop = FALSE] +
      group_weight[, saturated, drop = FALSE] *
        (fit$residual[, j] - prediction[, saturated, drop = FALSE])
    anchor <- length(saturated)
    if (j < J) {
      untreated <- history[, j] + tail_weight[, j] * (fit$residual[, j] - prediction[, j])
      score <- score + treated[, anchor] - untreated
    }
    if (anchor > 1L) {
      restrictions[[length(restrictions) + 1L]] <- treated[, seq_len(anchor - 1L), drop = FALSE] -
        treated[, anchor]
    }
  }
  eta <- if (length(restrictions)) do.call(cbind, restrictions) else matrix(0, I, 0L)
  fit$Delta[ell + 1L] + (mean(score) - projection_adjustment(score, eta)) / length(reference)
}

estimate_mobile <- function(Y, Z, ell, all_estimators = FALSE) {
  J <- ncol(Y)
  I <- nrow(Y)
  if (!is.matrix(Y) || !is.numeric(Y) || any(!is.finite(Y)) || J < 2L ||
      length(Z) != I || any(!is.finite(Z)) || any(Z != floor(Z) | Z < 1L | Z > J) ||
      length(ell) != 1L || !is.finite(ell) || ell != floor(ell) || ell < 0L || ell > J - 2L)
    stop("Invalid experimental outcomes, adoption periods, or exposure duration.")
  counts <- tabulate(Z, nbins = J)
  if (counts[1L] == 0L || counts[J] == 0L)
    stop("The GTE comparison requires occupied first and last adoption groups.")
  fit <- mobile_mean_fit(Y, Z, ell)
  working <- mobile_working_covariances(fit, all_estimators)
  group_weight <- outer(Z, seq_len(J), "==") * 1
  group_weight <- sweep(group_weight, 2L, pmax(counts, 1L) / I, "/")
  tail_weight <- outer(Z, seq_len(J), ">") * 1
  tail_weight <- sweep(tail_weight, 2L, pmax(I - cumsum(counts), 1L) / I, "/")
  periods <- seq.int(ell + 1L, J - 1L)
  reference <- vapply(periods, function(j) max(which(counts[seq_len(j - ell)] > 0L)), integer(1L))
  result <- vapply(working, mobile_aipw, numeric(1L), fit = fit, ell = ell, counts = counts,
                   group_weight = group_weight, tail_weight = tail_weight, reference = reference)
  if (all_estimators) {
    ipw <- mean((group_weight[, reference, drop = FALSE] - tail_weight[, periods, drop = FALSE]) *
                  Y[, periods, drop = FALSE])
    result <- c(result, IPW = ipw, OR = fit$Delta[ell + 1L])
  }
  if (any(!is.finite(result))) stop("Nonfinite GTE estimate.")
  result
}
