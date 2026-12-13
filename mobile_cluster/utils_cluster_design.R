# center each historical role within day
historical_roles <- function(history) {
  if (is.array(history) && length(dim(history)) == 3L && dim(history)[3L] == 2L) {
    roles <- dimnames(history)[[3L]]
    order <- if (is.null(roles)) 1:2 else match(c("patient", "caregiver"), tolower(roles))
    if (anyNA(order)) stop("The role dimension must contain patient and caregiver.")
    history <- list(patient = history[, , order[1L]], caregiver = history[, , order[2L]])
  }
  if (!is.list(history) || !all(c("patient", "caregiver") %in% names(history)))
    stop("Supply matched historical patient and caregiver matrices.")
  history <- history[c("patient", "caregiver")]
  p <- history$patient
  g <- history$caregiver
  if (!is.matrix(p) || !is.matrix(g) || !identical(dim(p), dim(g)) ||
      nrow(p) < 3L || ncol(p) < 3L || any(!is.finite(p)) || any(!is.finite(g)))
    stop("Histories require at least three complete dyads and three paired days.")
  if (!is.null(rownames(p)) && !is.null(rownames(g)) && !identical(rownames(p), rownames(g)))
    stop("Patient and caregiver historical rows are not aligned.")
  if (!is.null(colnames(p)) && !is.null(colnames(g)) && !identical(colnames(p), colnames(g)))
    stop("Patient and caregiver historical days are not aligned.")
  lapply(history, function(x) sweep(x, 2L, colMeans(x), "-"))
}

# role covariance at lag h is B + rho^h W
dyad_covariances <- function(history, J, exchangeable = FALSE) {
  x <- historical_roles(history)
  if (length(J) != 1L || !is.finite(J) || J < 1L || J != as.integer(J))
    stop("J must be the number of experimental periods.")
  H <- ncol(x$patient)
  I_hist <- nrow(x$patient)
  S <- lapply(x, function(a) lapply(x, function(b) crossprod(a, b) / (I_hist - 1L)))
  standard <- vapply(seq_along(x), function(a) mean(diag(S[[a]][[a]])), numeric(1))
  if (any(standard <= 0)) stop("Both roles must have positive historical variance.")
  # stabilize near-singular role directions
  floor_matrix <- diag(standard * 1e-9, 2L)
  matrix_by_role <- function(fun) {
    vapply(seq_along(x), function(b)
      vapply(seq_along(x), function(a) fun(S[[a]][[b]]), numeric(1)), numeric(2L))
  }
  total_diag <- matrix_by_role(function(s) sum(diag(s)))
  end_diag <- matrix_by_role(function(s) s[1L,1L] + s[H,H])
  off <- seq_len(H - 1L)
  adjacent <- matrix_by_role(function(s)
    sum(s[cbind(off, off + 1L)]) + sum(s[cbind(off + 1L, off)]))
  symmetric <- function(s) (s + t(s)) / 2
  profile <- function(rho, fitted = FALSE) {
    w <- rep((1 - rho) / (1 + rho), H)
    w[c(1L, H)] <- 1 / (1 + rho)
    c1 <- sum(w)
    axis_cov <- symmetric(matrix_by_role(function(s) drop(crossprod(w, s %*% w)) / c1))
    whitened_sum <- (end_diag + (1 + rho^2) * (total_diag - end_diag) -
                      rho * adjacent) / (1 - rho^2)
    noise_cov <- symmetric((whitened_sum - axis_cov) / (H - 1L)) + floor_matrix
    axis_cov <- axis_cov + floor_matrix
    L <- t(chol(noise_cov))
    Linv <- forwardsolve(L, diag(2L))
    # fit the intercept and residual variances in the shared eigenbasis
    eig <- eigen(symmetric(Linv %*% axis_cov %*% t(Linv)), symmetric = TRUE)
    lambda <- pmax(0, eig$values)
    noise <- ifelse(lambda < 1, (H - 1L + lambda) / H, 1)
    axis <- pmax(noise, lambda)
    directions <- L %*% eig$vectors
    W <- tcrossprod(sweep(directions, 2L, sqrt(noise), "*"))
    B <- tcrossprod(sweep(directions, 2L, sqrt(pmax(0, axis - noise) / c1), "*"))
    objective <- 2 * (H - 1L) * log1p(-rho^2) + H * 2 * sum(log(diag(L))) +
                 (H - 1L) * sum(log(noise)) + sum(log(axis))
    if (fitted) list(rho = rho, B = B, W = W) else objective
  }
  grid <- seq(-0.995, 0.995, length.out = 33L)
  values <- vapply(grid, profile, numeric(1))
  inner <- 2:(length(grid)-1L)
  minima <- inner[values[inner] <= values[inner-1L] & values[inner] <= values[inner+1L]]
  candidates <- unique(c(grid[c(1L, length(grid))], grid[which.min(values)],
    vapply(unique(c(minima, which.min(values))), function(k)
      optimize(profile, grid[c(max(1L, k-1L), min(length(grid), k+1L))], tol = 1e-8)$minimum,
      numeric(1))))
  rho <- candidates[which.min(vapply(candidates, profile, numeric(1)))]
  build <- function(rho) {
    fit <- profile(rho, TRUE)
    periods <- seq_len(J)
    lag <- abs(outer(periods, periods, "-"))
    Sigma <- kronecker(matrix(1, J, J), fit$B) + kronecker(rho^lag, fit$W)
    names_period <- paste0(rep(periods, each = 2L), "_", c("patient", "caregiver"))
    dimnames(Sigma) <- list(names_period, names_period)
    chol(Sigma)
    attr(Sigma, "covariance_fit") <- fit
    Sigma
  }
  result <- list(AIPW = build(rho))
  if (exchangeable) result[["AIPW-EXCH"]] <- build(0)
  result
}

# separate untreated role means and share the stabilized dyad mean
dyad_design_problem <- function(J, ell, Sigma) {
  if (length(J) != 1L || !is.finite(J) || J != as.integer(J) || J < 2L ||
      length(ell) != 1L || !is.finite(ell) || ell != as.integer(ell) || ell < 0L || ell > J - 2L)
    stop("Require integer J >= 2 and 0 <= ell <= J - 2.")
  J <- as.integer(J)
  ell <- as.integer(ell)
  if (!is.matrix(Sigma) || !identical(dim(Sigma), rep(2L*J, 2L)) ||
      any(!is.finite(Sigma)) || !isSymmetric(unname(Sigma), check.attributes = FALSE))
    stop("Expected a symmetric planning covariance for both roles in periods 1 through J.")
  chol(Sigma)
  size <- 2L*(J - 1L) + J - ell
  role_index <- function(j) as.vector(rbind(2L*j - 1L, 2L*j))
  saturated_index <- function(j) 2L*(J - 1L) + j - ell
  target <- seq.int(ell + 1L, J - 1L)
  contrast <- numeric(size)
  contrast[role_index(target)] <- -0.5 / length(target)
  contrast[saturated_index(target)] <- 1 / length(target)
  periods <- seq_len(J)
  information <- vapply(periods, function(z) {
    before <- periods[periods < z]
    plateau <- periods[periods >= z + ell]
    pre_idx <- role_index(before)
    parameters <- c(pre_idx, saturated_index(plateau))
    select <- matrix(0, length(parameters), 2L*J)
    if (length(pre_idx)) select[cbind(seq_along(pre_idx), pre_idx)] <- 1
    if (length(plateau)) {
      rows <- length(pre_idx) + seq_along(plateau)
      select[cbind(rows, 2L*plateau - 1L)] <- 0.5
      select[cbind(rows, 2L*plateau)] <- 0.5
    }
    A <- matrix(0, size, size)
    if (length(parameters))
      A[parameters, parameters] <- chol2inv(chol(select %*% Sigma %*% t(select)))
    as.vector(A)
  }, numeric(size^2))
  list(J = J, ell = ell, information = information, contrast = contrast)
}

dyad_design_bound <- function(problem, pi, gradient = FALSE) {
  contrast <- problem$contrast
  A <- matrix(drop(problem$information %*% pi), nrow = length(contrast))
  # a target with an empty required cell is unidentified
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

dyad_design_gap <- function(pi, fit, guard) {
  max(0, sum((pi - guard) * fit$gradient) -
        (1 - length(pi)*guard) * min(fit$gradient)) / fit$value
}

refine_dyad_cobyla <- function(problem, candidate, guard, tolerance) {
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
        dyad_design_bound(problem, trial)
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
    fit <- dyad_design_bound(problem, pi, TRUE)
    gap <- dyad_design_gap(pi, fit, guard)
    if (gap <= tolerance) break
  }
  list(pi = pi, value = value, gap = gap)
}

dyad_design <- function(J, ell, Sigma) {
  problem <- dyad_design_problem(J, ell, Sigma)
  guard <- 1e-8
  equal <- rep(1/J, J)
  scale <- dyad_design_bound(problem, equal)

  run <- function(method, start) {
    args <- list(x0 = start, lb = rep(guard, J), ub = rep(1, J),
                 eval_g_eq = function(pi) sum(pi) - 1,
                 opts = list(algorithm = method, maxeval = 20000L, xtol_rel = 1e-10,
                             ftol_rel = 1e-13, tol_constraints_eq = 1e-10))
    if (method == "NLOPT_LN_COBYLA") {
      args$eval_f <- function(pi) dyad_design_bound(problem, pi) / scale
    } else {
      args$eval_f <- function(pi) {
        fit <- dyad_design_bound(problem, pi, TRUE)
        list(objective = fit$value / scale, gradient = fit$gradient / scale)
      }
      args$eval_jac_g_eq <- function(pi) rep(1, J)
    }
    result <- do.call(nloptr::nloptr, args)
    pi <- result$solution
    if (any(!is.finite(pi)) || min(pi) < guard-1e-9 || abs(sum(pi)-1) > 1e-7)
      stop("Infeasible allocation from ", method)
    excess <- pmax(pi - guard, 0)
    pi <- guard + (1-J*guard)*excess/sum(excess)
    fit <- dyad_design_bound(problem, pi, TRUE)
    list(pi = pi, value = fit$value, gap = dyad_design_gap(pi, fit, guard))
  }

  # certify the solution with the convex first-order bound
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
        alternative <- refine_dyad_cobyla(problem, alternative, guard, tolerance)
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

# round cumulative counts half up and keep both endpoint groups occupied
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
