# fit the joint working covariance to the experimental outcomes
fit_dyad_trial_covariance <- function(Y, Z, ell) {
  dims <- dim(Y)
  if (!is.numeric(Y) || length(dims) != 3L || dims[3L] != 2L ||
      dims[1L] < 3L || dims[2L] < 3L || any(!is.finite(Y)))
    stop("Trial covariance requires two finite role outcomes over at least three dyads and periods.")
  I <- dims[1L]
  J <- dims[2L]
  if (!is.numeric(Z) || length(Z) != I || any(!is.finite(Z)) ||
      any(Z != floor(Z) | Z < 1L | Z > J))
    stop("Invalid trial adoption periods.")
  if (!is.numeric(ell) || length(ell) != 1L || !is.finite(ell) ||
      ell != floor(ell) || ell < 0L || ell > J - 2L)
    stop("ell must be an integer from 0 to J-2.")
  ell <- as.integer(ell)
  n_effects <- ell + 1L
  exposure <- seq_len(n_effects)
  response <- n_effects + seq_len(2L)
  duration_index <- rep(exposure, each = 2L)
  role_index <- rep(seq_len(2L), n_effects)
  duration <- pmin(outer(-Z, seq_len(J), "+"), ell)
  variables <- cbind(outer(as.vector(duration), 0L:ell, "==") * 1,
                     matrix(Y, ncol = 2L))
  # remove the role-specific period intercepts
  for (j in seq_len(J)) {
    rows <- (j - 1L) * I + seq_len(I)
    variables[rows, ] <- sweep(variables[rows, , drop = FALSE], 2L,
                               colMeans(variables[rows, , drop = FALSE]), "-")
  }
  initial <- lm.fit(variables[, exposure, drop = FALSE], variables[, response, drop = FALSE])
  if (initial$rank != n_effects) stop("Trial fixed exposure effects are not identifiable.")
  role_scale <- sqrt(colMeans(initial$residuals^2))
  if (any(!is.finite(role_scale)) || any(role_scale <= 0))
    stop("Both roles need positive residual trial variance.")
  variables[, response] <- sweep(variables[, response, drop = FALSE], 2L, role_scale, "/")
  p <- ncol(variables)
  blocks <- array(variables, c(I, J, p))
  stack <- function(days) matrix(blocks[, days, , drop = FALSE], ncol = p)

  # sufficient statistics for the autoregressive and random-intercept components
  gram <- crossprod(variables)
  middle <- seq.int(2L, J - 1L)
  inner_gram <- crossprod(stack(middle))
  adjacent <- crossprod(stack(seq_len(J - 1L)), stack(2L:J))
  adjacent <- adjacent + t(adjacent)
  end_sum <- blocks[, 1L, ] + blocks[, J, ]
  inner_sum <- apply(blocks[, middle, , drop = FALSE], c(1L, 3L), sum)
  end_outer <- crossprod(end_sum)
  inner_outer <- crossprod(inner_sum)
  mixed_outer <- crossprod(end_sum, inner_sum)
  mixed_outer <- mixed_outer + t(mixed_outer)

  unpack <- function(par) {
    Lw <- matrix(c(exp(par[2L]), par[3L], 0, exp(par[4L])), 2L)
    Lb <- matrix(c(par[5L], par[6L], 0, par[7L]), 2L)
    list(W = tcrossprod(Lw), B = tcrossprod(Lb), Lw = Lw)
  }
  invalid <- 1e75
  deviance <- function(par) {
    rho <- par[1L]
    cov <- unpack(par)
    w_end <- 1 / (1 + rho)
    w_inner <- (1 - rho) * w_end
    c1 <- 2 * w_end + (J - 2L) * w_inner
    axis <- cov$W + c1 * cov$B
    if (any(!is.finite(axis)) || any(diag(cov$Lw) <= 0)) return(invalid)
    axis_R <- tryCatch(chol(axis), error = function(e) NULL)
    if (is.null(axis_R)) return(invalid)
    noise_precision <- chol2inv(t(cov$Lw))
    axis_precision <- chol2inv(axis_R)
    if (any(!is.finite(noise_precision)) || any(!is.finite(axis_precision))) return(invalid)
    M <- (gram + rho^2 * inner_gram - rho * adjacent) / (1 - rho^2)
    N <- (w_end^2 * end_outer + w_end * w_inner * mixed_outer +
          w_inner^2 * inner_outer) / c1
    orthogonal <- M - N
    # order the two role coefficients within each duration
    info <- orthogonal[duration_index, duration_index] * noise_precision[role_index, role_index] +
            N[duration_index, duration_index] * axis_precision[role_index, role_index]
    if (any(!is.finite(info))) return(invalid)
    R <- tryCatch(chol(info), error = function(e) NULL)
    if (is.null(R)) return(invalid)
    rhs <- orthogonal[exposure, response, drop = FALSE] %*% noise_precision +
           N[exposure, response, drop = FALSE] %*% axis_precision
    beta <- backsolve(R, forwardsolve(t(R), as.vector(t(rhs))))
    residual_map <- rbind(-matrix(beta, ncol = 2L, byrow = TRUE), diag(2L))
    quadratic <- sum(crossprod(residual_map, orthogonal %*% residual_map) * noise_precision) +
                 sum(crossprod(residual_map, N %*% residual_map) * axis_precision)
    logdet <- 2 * (J - 1L) * log1p(-rho^2) +
              2 * (J - 1L) * (par[2L] + par[4L]) + 2 * sum(log(diag(axis_R)))
    value <- (I - 1L) * logdet + 2 * sum(log(diag(R))) + quadratic
    if (is.finite(value)) value else invalid
  }

  e <- sweep(initial$residuals, 2L, role_scale, "/")
  e <- array(e, c(I, J, 2L))
  lag_cov <- function(h) {
    early <- matrix(e[, seq_len(J - h), , drop = FALSE], ncol = 2L)
    late <- matrix(e[, seq.int(1L + h, J), , drop = FALSE], ncol = 2L)
    xy <- crossprod(early, late) / nrow(early)
    (xy + t(xy)) / 2
  }
  S0 <- lag_cov(0L)
  S1 <- lag_cov(1L)
  S2 <- lag_cov(2L)
  total_L <- t(chol(S0 + diag(1e-8, 2L)))
  rho_start <- sum(diag(S1 - S2)) / max(1e-8, sum(diag(S0 - S1)))
  rho_start <- min(0.85, max(-0.85, rho_start))
  start_at <- function(rho) {
    inv_L <- forwardsolve(total_L, diag(2L))
    B_moment <- (S1 - rho * S0) / (1 - rho)
    rel <- inv_L %*% B_moment %*% t(inv_L)
    eig <- eigen((rel + t(rel)) / 2, symmetric = TRUE)
    share <- pmax(0.02, pmin(0.95, eig$values))
    directions <- total_L %*% eig$vectors
    Lb <- t(chol(tcrossprod(sweep(directions, 2L, sqrt(share), "*"))))
    Lw <- t(chol(tcrossprod(sweep(directions, 2L, sqrt(1 - share), "*"))))
    c(rho, log(Lw[1L, 1L]), Lw[2L, 1L], log(Lw[2L, 2L]),
      Lb[1L, 1L], Lb[2L, 1L], Lb[2L, 2L])
  }
  lower <- c(-0.995, -Inf, -Inf, -Inf, 0, -Inf, 0)
  upper <- c(0.995, rep(Inf, 6L))
  controls <- list(iter.max = 200L, eval.max = 500L, rel.tol = 1e-9)
  fit_from <- function(start, zero_B = FALSE) {
    indices <- if (zero_B) 1:4 else 1:7
    expand <- function(par) if (zero_B) c(par, 0, 0, 0) else par
    criterion <- function(par) deviance(expand(par))
    fit <- tryCatch(nlminb(start[indices], criterion, lower = lower[indices],
                           upper = upper[indices], control = controls), error = function(e) NULL)
    if (is.null(fit) || fit$convergence != 0L || !is.finite(fit$objective) ||
        fit$objective >= invalid) {
      restart <- if (!is.null(fit) && all(is.finite(fit$par))) fit$par else start[indices]
      fit <- tryCatch(optim(restart, criterion, method = "L-BFGS-B", lower = lower[indices],
                            upper = upper[indices], control = list(maxit = 300L, factr = 1e7)),
                      error = function(e) NULL)
      if (is.null(fit) || fit$convergence != 0L) return(NULL)
    }
    par <- expand(fit$par)
    value <- deviance(par)
    if (any(!is.finite(par)) || !is.finite(value) || value >= invalid) return(NULL)
    list(par = par, value = value)
  }
  alt_rho <- if (abs(rho_start) < 0.1) 0.5 else 0
  starts <- list(start_at(rho_start), start_at(alt_rho))
  candidates <- Filter(Negate(is.null), lapply(starts, fit_from))
  if (!length(candidates)) stop("Trial REML failed to converge from both trial-based starts.")
  # include the zero random-intercept covariance
  zero <- fit_from(starts[[1L]], zero_B = TRUE)
  if (!is.null(zero)) candidates[[length(candidates) + 1L]] <- zero
  best <- candidates[[which.min(vapply(candidates, function(x) x$value, numeric(1L)))]]
  par <- best$par
  fit <- unpack(par)
  scale_role <- tcrossprod(role_scale)
  B <- fit$B * scale_role
  W <- fit$W * scale_role
  lag <- abs(outer(seq_len(J), seq_len(J), "-"))
  Sigma <- kronecker(matrix(1, J, J), B) + kronecker(par[1L]^lag, W)
  chol(Sigma)
  labels <- paste0(rep(seq_len(J), each = 2L), "_", c("patient", "caregiver"))
  dimnames(Sigma) <- list(labels, labels)
  attr(Sigma, "covariance_fit") <- list(rho = par[1L], B = B, W = W)
  Sigma
}
