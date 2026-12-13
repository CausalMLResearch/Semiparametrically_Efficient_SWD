ri_ar_covariance <- function(n_periods, rho, sigma_epsilon_sq, sigma_alpha_sq) {
  stopifnot(n_periods >= 2L, abs(rho) < 1, sigma_epsilon_sq > 0, sigma_alpha_sq >= 0)
  lag <- abs(outer(seq_len(n_periods), seq_len(n_periods), "-"))
  sigma_epsilon_sq * rho^lag + sigma_alpha_sq
}

# profile the two variances after centering each historical day
fit_historical_covariance <- function(Y_hist) {
  stopifnot(is.matrix(Y_hist), all(is.finite(Y_hist)), nrow(Y_hist) > 1, ncol(Y_hist) >= 3)
  S <- stats::cov(Y_hist)
  p <- ncol(Y_hist)
  diagonal <- diag(S)
  edge <- diagonal[1L] + diagonal[p]
  middle <- sum(diagonal) - edge
  lag_one <- sum(S[cbind(seq_len(p - 1L), 2:p)])
  profile <- function(rho, return_parameters = FALSE) {
    trace <- (edge + (1 + rho^2) * middle - 2 * rho * lag_one) / (1 - rho^2)
    w <- rep((1 - rho) / (1 + rho), p)
    w[c(1L, p)] <- 1 / (1 + rho)
    c1 <- sum(w)
    along <- drop(crossprod(w, S %*% w)) / c1
    sigma_eps <- (trace - along) / (p - 1L)
    sigma_alpha <- (along - sigma_eps) / c1
    if (sigma_alpha < 0) {
      sigma_alpha <- 0
      sigma_eps <- trace / p
    }
    if (return_parameters)
      return(list(rho = rho, sigma_epsilon_sq = sigma_eps, sigma_alpha_sq = sigma_alpha))
    if (!is.finite(sigma_eps) || sigma_eps <= 0) return(Inf)
    (p - 1L) * (log1p(-rho^2) + log(sigma_eps)) + log(sigma_eps + c1 * sigma_alpha)
  }

  # check interior and boundary minima
  grid <- seq(-0.9999, 0.9999, length.out = 33L)
  values <- vapply(grid, profile, numeric(1))
  n <- length(grid)
  local <- which(values[2:(n-1L)] <= values[1:(n-2L)] &
                 values[2:(n-1L)] <= values[3:n]) + 1L
  candidates <- c(grid[1L], grid[n], grid[which.min(values)])
  for (k in unique(c(local, which.min(values)))) {
    interval <- grid[c(max(1L, k-1L), min(n, k+1L))]
    candidates <- c(candidates, optimize(profile, interval, tol = 1e-9)$minimum)
  }
  best <- candidates[which.min(vapply(candidates, profile, numeric(1)))]
  answer <- profile(best, return_parameters = TRUE)
  stopifnot(is.finite(answer$sigma_epsilon_sq), answer$sigma_epsilon_sq > 0)
  answer
}

# profile out the period-specific unsaturated treatment means
mobile_design_problem <- function(J, ell, covariance) {
  stopifnot(length(J) == 1L, J == as.integer(J), J >= 2L,
            length(ell) == 1L, ell == as.integer(ell), ell >= 0L, ell <= J - 2L)
  J <- as.integer(J)
  stopifnot(is.matrix(covariance), identical(dim(covariance), c(J, J)), isSymmetric(covariance))
  # control means in periods 1 to J-1, then stabilized means in periods ell+1 to J
  size <- 2L * J - ell - 1L
  contrast <- numeric(size)
  target <- seq.int(ell + 1L, J - 1L)
  contrast[target] <- -1 / length(target)
  contrast[J - 1L + target - ell] <- 1 / length(target)
  period <- seq_len(J)
  information <- vapply(period, function(z) {
    control <- period[period < z]
    saturated <- period[period >= z + ell]
    observed <- c(control, saturated)
    parameters <- c(control, J - 1L + saturated - ell)
    A <- matrix(0, size, size)
    if (length(observed))
      A[parameters, parameters] <- chol2inv(chol(covariance[observed, observed, drop = FALSE]))
    as.vector(A)
  }, numeric(size * size))
  list(J = J, ell = ell, information = information, contrast = contrast)
}

mobile_design_bound <- function(problem, pi, gradient = FALSE) {
  contrast <- problem$contrast
  A <- matrix(drop(problem$information %*% pi), nrow = length(contrast))
  # a nonzero contrast on an unobserved mean has infinite bound
  observed <- diag(A) > 0
  if (any(!observed)) {
    if (gradient) stop("A gradient requires positive adoption probabilities.")
    if (any(contrast[!observed] != 0)) return(Inf)
    A <- A[observed, observed, drop = FALSE]
    contrast <- contrast[observed]
  }
  scale <- sqrt(diag(A))
  R <- chol(A / tcrossprod(scale))
  u <- drop(backsolve(R, forwardsolve(t(R), contrast / scale))) / scale
  value <- sum(contrast * u)
  if (!gradient) return(value)
  derivative <- -drop(crossprod(problem$information, as.vector(tcrossprod(u))))
  list(value = value, gradient = derivative)
}

# use the supporting hyperplane to certify the optimum
mobile_design_gap <- function(pi, fit, guard) {
  max(0, sum((pi - guard) * fit$gradient) -
        (1 - length(pi)*guard) * min(fit$gradient)) / fit$value
}

# refine one pair of probabilities at a time
refine_mobile_cobyla <- function(problem, candidate, guard, tolerance) {
  pi <- candidate$pi
  value <- candidate$value
  n <- length(pi)
  for (sweep in seq_len(30L)) {
    for (a in seq_len(n-1L)) for (b in seq.int(a+1L, n)) {
      mass <- (pi[a] - guard) + (pi[b] - guard)
      if (mass <= 1e-13) next
      pair_value <- function(x) {
        trial <- pi
        trial[a] <- guard + x
        trial[b] <- guard + mass - x
        mobile_design_bound(problem, trial)
      }
      interior <- optimize(pair_value, c(0, mass), tol = 1e-10)
      choices <- c(interior$minimum, 0, mass)
      values <- c(interior$objective, pair_value(0), pair_value(mass))
      best <- which.min(values)
      if (values[best] < value) {
        pi[a] <- guard + choices[best]
        pi[b] <- guard + mass - choices[best]
        value <- values[best]
      }
    }
    fit <- mobile_design_bound(problem, pi, TRUE)
    gap <- mobile_design_gap(pi, fit, guard)
    if (gap <= tolerance) break
  }
  list(pi = pi, value = value, gap = gap)
}

optimize_mobile_rollout <- function(J, ell, covariance) {
  problem <- mobile_design_problem(J, ell, covariance)
  n <- J
  guard <- 1e-8
  equal <- rep(1/n, n)
  scale <- mobile_design_bound(problem, equal)

  run <- function(method, start) {
    args <- list(x0 = start, lb = rep(guard, n), ub = rep(1, n),
                 eval_g_eq = function(pi) sum(pi) - 1,
                 opts = list(algorithm = method, maxeval = 20000L, xtol_rel = 1e-10,
                             ftol_rel = 1e-13, tol_constraints_eq = 1e-10))
    if (method == "NLOPT_LN_COBYLA") {
      args$eval_f <- function(pi) mobile_design_bound(problem, pi) / scale
    } else {
      args$eval_f <- function(pi) {
        fit <- mobile_design_bound(problem, pi, TRUE)
        list(objective = fit$value / scale, gradient = fit$gradient / scale)
      }
      args$eval_jac_g_eq <- function(pi) rep(1, n)
    }
    result <- do.call(nloptr::nloptr, args)
    pi <- result$solution
    if (any(!is.finite(pi)) || min(pi) < guard-1e-9 || abs(sum(pi)-1) > 1e-7)
      stop("Infeasible allocation from ", method)
    # restore the simplex constraint after numerical optimization
    excess <- pmax(pi - guard, 0)
    pi <- guard + (1-n*guard)*excess/sum(excess)
    fit <- mobile_design_bound(problem, pi, TRUE)
    list(pi = pi, value = fit$value, gap = mobile_design_gap(pi, fit, guard))
  }

  tolerance <- 1e-5
  attempt <- function(method, start) {
    candidate <- tryCatch(run(method, start), error = function(e) NULL)
    if (!is.null(candidate)) candidate$method <- method
    candidate
  }
  certified <- function(candidate) {
    !is.null(candidate) && is.finite(candidate$value) && is.finite(candidate$gap) &&
      candidate$gap <= tolerance
  }
  solution <- attempt("NLOPT_LD_SLSQP", equal)
  if (!certified(solution) && !is.null(solution))
    solution <- attempt("NLOPT_LD_SLSQP", solution$pi)
  if (!certified(solution)) {
    alternative <- attempt("NLOPT_LN_COBYLA", equal)
    if (!is.null(alternative) && !certified(alternative)) {
      polished <- attempt("NLOPT_LD_SLSQP", alternative$pi)
      if (certified(polished)) {
        alternative <- polished
      } else {
        alternative <- refine_mobile_cobyla(problem, alternative, guard, tolerance)
        alternative$method <- "COBYLA with pairwise refinement"
      }
    }
    if (!certified(alternative))
      stop(sprintf("Could not certify the design to relative gap %g for J=%d, ell=%d.",
                   tolerance, J, ell))
    solution <- alternative
  }
  list(pi = solution$pi, objective = solution$value, solver = solution$method,
       diagnostics = c(relative_gap = solution$gap, tolerance = tolerance, guard = guard))
}

# round the cumulative counts half up, retaining both endpoint groups
rollout_counts <- function(I, J, design, pi = NULL) {
  j <- seq_len(J - 1L)
  cumulative <- switch(design,
    "FF" = rep(0.5, J - 1L),
    "Equally spaced" = j / J,
    "Linear" = (2*j + 1) / (2*(J + 1)),
    "Efficient" = {
      stopifnot(length(pi) == J, all(is.finite(pi)), min(pi) >= 0,
                abs(sum(pi)-1) < 1e-8)
      cumsum(pi)[j]
    },
    stop("Unknown design: ", design))
  cumulative_counts <- floor(I*cumulative + 0.5)
  cumulative_counts <- pmin(I-1L, pmax(1L, cumulative_counts))
  counts <- as.integer(diff(c(0L, cumulative_counts, I)))
  stopifnot(I >= 2L, min(counts) >= 0L, sum(counts) == I,
            counts[1L] > 0L, counts[J] > 0L)
  counts
}
