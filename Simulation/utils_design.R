# the design bound conditions on baseline and allows period-specific effects

design_problem <- function(J, ell, rho, objective) {
  stopifnot(length(J) == 1L, J == as.integer(J), J >= 2L,
            length(ell) == 1L, ell == as.integer(ell), ell >= 0L, ell <= J - 2L,
            length(rho) == 1L, is.finite(rho), abs(rho) < 1)
  objective <- match.arg(objective, c("GTE", "CTE0", "joint"))
  durations <- switch(objective, GTE = ell, CTE0 = 0L, joint = c(ell, 0L))
  Sigma_0 <- rho^abs(outer(seq_len(J), seq_len(J), "-"))
  R <- chol(Sigma_0)

  # control uses -1, adoption uses 0, and later durations are capped at ell
  period <- row(matrix(0, J, J))
  duration <- pmax(-1L, pmin(period - col(period), ell))
  cell_key <- matrix(paste(period, duration, sep = "/"), J, J)
  keys <- unique(c(cell_key))
  cell <- matrix(match(cell_key, keys), J, J)
  n_cells <- length(keys)
  contrast <- matrix(0, n_cells, length(durations))
  for (k in seq_along(durations)) {
    d <- durations[k]
    for (j in seq.int(d + 1L, J - 1L)) {
      contrast[cell[j, j - d], k] <- 1 / (J - d - 1L)
      contrast[cell[j, J], k] <- -1 / (J - d - 1L)
    }
  }

  # each whitened selector gives the information for one adoption group
  white <- lapply(seq_len(J), function(z) {
    X_z <- matrix(0, J, n_cells)
    X_z[cbind(seq_len(J), cell[, z])] <- 1
    forwardsolve(t(R), X_z)
  })
  info <- vapply(white, function(W) as.vector(crossprod(W)), numeric(n_cells^2))
  list(J = J, ell = ell, rho = rho, durations = durations,
       contrast = contrast, information = info, white = white, R = R)
}

# the joint objective averages the two bounds and their gradients
design_bound <- function(problem, pi, gradient = FALSE) {
  J <- problem$J
  stopifnot(length(pi) == J, all(is.finite(pi)), all(pi > 0))
  contrast <- problem$contrast
  A <- matrix(drop(problem$information %*% pi), nrow(contrast), nrow(contrast))
  # scale the information matrix near the simplex boundary
  s <- sqrt(diag(A))
  U <- chol(A / tcrossprod(s))
  rhs <- contrast / s
  u <- backsolve(U, forwardsolve(t(U), rhs)) / s
  value <- mean(colSums(contrast * u))
  if (!gradient) return(value)
  derivative <- vapply(problem$white, function(W) {
    -mean(colSums((W %*% u)^2))
  }, numeric(1))
  list(value = value, gradient = derivative)
}

# a nonzero contrast in an unobserved cell makes the rounded bound infinite
rounded_design_bound <- function(problem, counts) {
  stopifnot(length(counts) == problem$J, all(is.finite(counts)),
            all(counts >= 0), all(counts == floor(counts)), sum(counts) > 0)
  contrast <- problem$contrast
  information <- matrix(drop(problem$information %*% (counts / sum(counts))),
                        nrow = nrow(contrast), ncol = nrow(contrast))
  observed <- diag(information) > 0
  if (any(contrast[!observed, , drop = FALSE] != 0)) return(Inf)
  information <- information[observed, observed, drop = FALSE]
  contrast <- contrast[observed, , drop = FALSE]
  scale <- sqrt(diag(information))
  R <- chol(information / tcrossprod(scale))
  whitened_contrast <- forwardsolve(t(R), contrast / scale)
  mean(colSums(whitened_contrast^2))
}

# compute the projected eif independently using the conditional ar(1) law
full_eif_bound <- function(problem, pi) {
  J <- problem$J
  ell <- problem$ell
  rho <- problem$rho
  tail_probability <- rev(cumsum(rev(pi)))[-1L]
  e <- diag(J)
  r <- function(j, k) if (k == 0L) numeric(J) else rho^(j-k) * e[, k]
  coefficient <- function(j, z, sequence) {
    last <- if (z == 0L) j - 1L else z - 1L
    v <- numeric(J)
    for (k in seq_len(min(last, sequence - 1L))) {
      v <- v + (r(j, k) - r(j, k-1L)) / tail_probability[k]
    }
    if (z == 0L && sequence > j) v <- v + (e[, j] - r(j, last)) / tail_probability[j]
    if (z > 0L && sequence == z) v <- v + (e[, j] - r(j, last)) / pi[z]
    v
  }
  p <- length(problem$durations)
  h <- (J - ell - 1L) * (J - ell) / 2L
  stacked <- lapply(seq_len(J), function(sequence) {
    V <- matrix(0, J, p+h)
    for (t in seq_len(p)) {
      d <- problem$durations[t]
      for (j in seq.int(d + 1L, J - 1L)) {
        V[, t] <- V[, t] + coefficient(j, j - d, sequence) - coefficient(j, 0L, sequence)
      }
      V[, t] <- V[, t] / (J - d - 1L)
    }
    k <- p
    for (j in seq.int(ell + 2L, J)) for (z in seq_len(j - ell - 1L)) {
      k <- k + 1L
      V[, k] <- coefficient(j, z, sequence) - coefficient(j, j - ell, sequence)
    }
    sqrt(pi[sequence]) * (problem$R %*% V)
  })
  stacked <- do.call(rbind, stacked)
  contrasts <- stacked[, seq_len(p), drop = FALSE]
  D <- stacked[, p + seq_len(h), drop = FALSE]
  scaled_D <- sweep(D, 2L, sqrt(colSums(D^2)), "/")
  residual <- qr.resid(qr(scaled_D, tol = 1e-12), contrasts)
  mean(colSums(residual^2))
}

# the convex bound gives a first-order certificate on the guarded simplex
design_gap <- function(pi, fit, floor_pi) {
  max(0, sum((pi-floor_pi) * fit$gradient) -
        (1-length(pi)*floor_pi) * min(fit$gradient)) / fit$value
}

# refine each pair of probabilities while preserving its total mass
refine_cobyla <- function(problem, candidate, floor_pi, gap_tolerance) {
  pi <- candidate$pi
  n <- length(pi)
  value <- candidate$value
  for (sweep in seq_len(20L)) {
    for (a in seq_len(n - 1L)) for (b in seq.int(a + 1L, n)) {
      free_mass <- (pi[a] - floor_pi) + (pi[b] - floor_pi)
      if (free_mass <= 1e-14) next
      pair_bound <- function(x) {
        trial <- pi
        trial[a] <- floor_pi + x
        trial[b] <- floor_pi + (free_mass - x)
        design_bound(problem, trial)
      }
      interior <- stats::optimize(pair_bound, c(0, free_mass), tol = 1e-11)
      positions <- c(interior$minimum, 0, free_mass)
      values <- c(interior$objective, pair_bound(0), pair_bound(free_mass))
      best <- which.min(values)
      if (values[best] < value) {
        pi[a] <- floor_pi + positions[best]
        pi[b] <- floor_pi + (free_mass - positions[best])
        value <- values[best]
      }
    }
    # use the gradient only to certify the derivative-free solution
    fit <- design_bound(problem, pi, gradient = TRUE)
    gap <- design_gap(pi, fit, floor_pi)
    if (gap <= gap_tolerance) break
  }
  stopifnot(all(pi >= floor_pi), abs(sum(pi) - 1) <= 1e-10)
  list(pi = pi, value = fit$value, gap = gap, sweeps = sweep)
}

optimize_rollout <- function(J, ell, rho, objective = "GTE") {
  if (!requireNamespace("nloptr", quietly = TRUE)) stop("Install the nloptr package.")
  P <- design_problem(J, ell, rho, objective)
  # approximate a boundary allocation while keeping each probability positive
  floor_pi <- 1e-8
  equal <- rep(1/J, J)
  scale <- design_bound(P, equal)
  check <- function(pi) {
    abs(design_bound(P, pi) - full_eif_bound(P, pi)) / design_bound(P, pi)
  }
  if (check(equal) > 1e-8) stop("The information and EIF bounds disagree at equal allocation.")

  # both optimizers start from equal allocation
  run <- function(method, start, lower = floor_pi) {
    opts <- list(algorithm = method, maxeval = 20000L, xtol_rel = 1e-10,
                 ftol_rel = 1e-13, tol_constraints_eq = 1e-10, print_level = 0)
    args <- list(x0 = start, lb = rep(lower, J), ub = rep(1, J),
                 eval_g_eq = function(pi) sum(pi)-1, opts = opts)
    if (method == "NLOPT_LN_COBYLA") {
      args$eval_f <- function(pi) design_bound(P, pi) / scale
    } else {
      args$eval_f <- function(pi) {
        fit <- design_bound(P, pi, gradient = TRUE)
        list(objective = fit$value / scale, gradient = fit$gradient / scale)
      }
      args$eval_jac_g_eq <- function(pi) rep(1, J)
    }
    answer <- do.call(nloptr::nloptr, args)
    pi <- answer$solution
    if (any(!is.finite(pi)) || min(pi) < lower-1e-10 || abs(sum(pi)-1) > 1e-7) {
      stop(method, " returned an infeasible design.")
    }
    excess <- pmax(0, pi-lower)
    pi <- lower + (1-J*lower)*excess/sum(excess)
    fit <- design_bound(P, pi, gradient = TRUE)
    list(pi = pi, value = fit$value, gap = design_gap(pi, fit, lower))
  }
  cobyla <- run("NLOPT_LN_COBYLA", equal)
  slsqp <- run("NLOPT_LD_SLSQP", equal)
  gap_tolerance <- 1e-4
  initial_cobyla_gap <- cobyla$gap
  sweeps <- 0L
  if (slsqp$gap > gap_tolerance)
    slsqp <- run("NLOPT_LD_SLSQP", slsqp$pi)
  if (cobyla$gap > gap_tolerance ||
      abs(cobyla$value - slsqp$value) > 1e-6 * slsqp$value ||
      max(abs(cobyla$pi - slsqp$pi)) > 1e-3) {
    message("refining the COBYLA allocation at J=", J, ", ell=", ell,
            ", rho=", rho, ", target=", objective)
    cobyla <- refine_cobyla(P, cobyla, floor_pi, gap_tolerance / 10)
    sweeps <- cobyla$sweeps
  }
  relative_difference <- abs(cobyla$value-slsqp$value) / slsqp$value
  probability_difference <- max(abs(cobyla$pi-slsqp$pi))
  final_check <- max(check(cobyla$pi), check(slsqp$pi))
  if (relative_difference > 1e-6 || max(cobyla$gap, slsqp$gap) > gap_tolerance ||
      probability_difference > 1e-3 || final_check > 1e-7) {
    stop(sprintf(paste("Design check failed at J=%d, ell=%d, rho=%g, target=%s.",
                       "Relative bound difference %.3g, maximum allocation difference %.3g,",
                       "COBYLA gap %.3g, SLSQP gap %.3g, full EIF discrepancy %.3g."),
                 J, ell, rho, objective, relative_difference, probability_difference,
                 cobyla$gap, slsqp$gap, final_check))
  }
  diagnostics <- c(bound_COBYLA = cobyla$value, bound_SLSQP = slsqp$value,
                   relative_bound_difference = relative_difference,
                   max_probability_difference = probability_difference,
                   initial_gap_COBYLA = initial_cobyla_gap, COBYLA_refinement_sweeps = sweeps,
                   gap_COBYLA = cobyla$gap, gap_SLSQP = slsqp$gap,
                   relative_EIF_discrepancy = final_check)
  list(pi = slsqp$pi, objective = slsqp$value, diagnostics = diagnostics)
}
