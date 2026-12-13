# 50 jobs with 40 paired replications each, using 100 units per trial
# Rscript simulation.R prepare
# Rscript simulation.R run 1

# reports share a configuration when the outcome model and allocation agree
make_scenarios <- function() {
  rows <- list()
  add <- function(study, J, ell, rho, objective = "GTE",
                  plan_ell = ell, plan_rho = rho, benchmarks = TRUE) {
    designs <- c(if (benchmarks) c("Linear", "Equally spaced", "FF"), "Efficient")
    for (design in designs) {
      efficient <- design == "Efficient"
      config_id <- sprintf("J%d_ell%d_r%02d_%s", J, ell, round(100*rho),
                           gsub(" ", "_", design))
      if (efficient) {
        config_id <- paste(config_id, sprintf("ell%d_r%02d", plan_ell, round(100*plan_rho)),
                           objective, sep = "_")
      }
      rows[[length(rows) + 1L]] <<- data.frame(
        config_id = config_id, study = study, J = J, ell = ell, rho = rho,
        design = design, plan_ell = if (efficient) plan_ell else NA_integer_,
        plan_rho = if (efficient) plan_rho else NA_real_,
        objective = if (efficient) objective else NA_character_)
    }
  }
  baseline_J <- 11L
  baseline_ell <- 7L
  baseline_rho <- .95
  add("Base", baseline_J, baseline_ell, baseline_rho)
  for (ell in 6:8) for (plan_ell in 6:8) {
    add("Duration", baseline_J, ell, baseline_rho, plan_ell = plan_ell, benchmarks = plan_ell == ell)
  }
  for (rho in c(.90, .95)) for (plan_rho in c(.90, .95)) {
    add("Within-unit correlation", baseline_J, baseline_ell, rho, plan_rho = plan_rho, benchmarks = plan_rho == rho)
  }
  # period ell + 1 is the first possible comparison with control
  for (J in (baseline_ell + 2L):13L) add("Number of periods", J, baseline_ell, baseline_rho)
  for (objective in c("GTE", "CTE0", "joint")) {
    add("Target estimand", baseline_J, baseline_ell, baseline_rho, objective, benchmarks = objective == "GTE")
  }
  rows <- do.call(rbind, rows)
  list(configs = unique(rows[names(rows) != "study"]),
       reports = unique(rows[c("config_id", "study")]))
}

# round cumulative counts half up before taking differences
rollout_counts <- function(I, J, design, pi = NULL) {
  j <- seq_len(J - 1L)
  cumulative <- switch(design,
    "Linear" = (2*j + 1) / (2*(J + 1)),
    "Equally spaced" = j / J,
    "FF" = rep(0.5, J - 1L),
    "Efficient" = {
      stopifnot(length(pi) == J, all(is.finite(pi)), min(pi) >= 0,
                abs(sum(pi) - 1) < 1e-8)
      cumsum(pi)[j]
    },
    stop("Unknown design: ", design))
  counts <- as.integer(diff(c(0, floor(I*cumulative + 0.5), I)))
  stopifnot(sum(counts) == I, min(counts) >= 0L)
  counts
}

atomic_rds <- function(object, path) {
  temporary <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) stop("Could not publish ", path)
}

script_hashes <- function() {
  tools::md5sum(c("utils_design.R", "utils_estimation.R", "simulation.R"))
}

prepare_plan <- function(directory) {
  I <- 100L
  plan <- make_scenarios()
  plan$I <- I
  plan$projection_rule <- "full_if_stable_else_one_step"
  plan$n_jobs <- 50L
  plan$per_job <- 40L
  # one seed per paired replication
  plan$seed_base <- 184958000L
  plan$hashes <- script_hashes()
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  plan_file <- file.path(directory, "plan.rds")
  if (file.exists(plan_file)) {
    old <- readRDS(plan_file)
    if (!identical(old$hashes, plan$hashes) || old$I != plan$I ||
        old$n_jobs != plan$n_jobs || old$per_job != plan$per_job)
      stop("Existing plan belongs to different scripts, sample size or batch settings. Use a new run directory.")
    return(invisible(old))
  }
  configs <- plan$configs
  efficient <- subset(configs, design == "Efficient")
  settings <- unique(efficient[c("J", "plan_ell", "plan_rho", "objective")])
  key <- function(J, ell, rho, objective) paste(J, ell, rho, objective, sep = "/")
  allocations <- list()
  for (r in seq_len(nrow(settings))) {
    s <- settings[r, ]
    id <- key(s$J, s$plan_ell, s$plan_rho, s$objective)
    cat("\nOptimizing J / planning ell / planning rho / target =", id, "\n")
    fit <- optimize_rollout(s$J, s$plan_ell, s$plan_rho, s$objective)
    print(fit$diagnostics)
    allocations[[id]] <- fit$pi
  }
  plan$allocations <- allocations
  plan$counts <- setNames(vector("list", nrow(configs)), configs$config_id)
  true_problems <- list()
  multi <- plan$reports$config_id[plan$reports$study == "Target estimand"]
  for (r in seq_len(nrow(configs))) {
    s <- configs[r, ]
    pi <- if (s$design == "Efficient") allocations[[key(s$J, s$plan_ell, s$plan_rho, s$objective)]]
    counts <- rollout_counts(plan$I, s$J, s$design, pi)
    plan$counts[[s$config_id]] <- counts
    cat(s$config_id, " counts:", paste(counts, collapse = " "), "\n")
    # evaluate the integer allocation under the true outcome model
    targets <- if (s$config_id %in% multi) c("GTE", "CTE0", "joint") else "GTE"
    for (target in targets) {
      id <- key(s$J, s$ell, s$rho, target)
      if (is.null(true_problems[[id]]))
        true_problems[[id]] <- design_problem(s$J, s$ell, s$rho, target)
      bound <- rounded_design_bound(true_problems[[id]], counts)
      # an infinite bound flags an unidentified target under the general model
      cat("  True-model rounded bound / I for ", target, ": ",
          format(bound / I, digits = 10), "\n", sep = "")
    }
  }
  atomic_rds(plan, plan_file)
  invisible(plan)
}

# designs share the baseline, innovations and permutation within each replication
simulate_replication <- function(plan, replication) {
  set.seed(plan$seed_base + replication, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion",
           sample.kind = "Rejection")
  I <- plan$I
  configs <- plan$configs
  periods <- max(configs$J)
  X <- rnorm(I)
  innovation <- matrix(rnorm(I * periods), nrow = I)
  permutation <- sample.int(I)
  control <- list()
  for (rho in unique(configs$rho)) {
    error <- innovation
    for (j in 2:periods) error[, j] <- rho * error[, j-1L] + sqrt(1 - rho^2) * innovation[, j]
    control[[as.character(rho)]] <- error + X/2
  }
  estimates <- vector("list", nrow(configs))
  multiple <- plan$reports$config_id[plan$reports$study == "Target estimand"]
  for (r in seq_len(nrow(configs))) {
    s <- configs[r, ]
    j <- seq_len(s$J)
    Z <- rep(j, plan$counts[[s$config_id]])[permutation]
    duration <- outer(-Z, j, "+")
    treatment <- ifelse(duration < 0L, 0, 2^(pmin(duration, s$ell) - s$ell + 1L))
    Y <- sweep(control[[as.character(s$rho)]][, j, drop = FALSE], 2L, j/s$J, "+") + treatment
    targets <- if (s$config_id %in% multiple) c("GTE", "CTE0") else "GTE"
    estimates[[r]] <- tryCatch(estimate_trial(Y, X, Z, s$ell, targets),
      error = function(e) stop(s$config_id, " in replication ", replication, ": ", conditionMessage(e)))
  }
  setNames(estimates, configs$config_id)
}

# form the joint loss within each replication before averaging
replication_moments <- function(plan, estimates) {
  rows <- vector("list", length(estimates))
  for (r in seq_along(estimates)) {
    s <- plan$configs[r, ]
    estimate <- estimates[[s$config_id]]
    target <- rownames(estimate)
    error <- sweep(estimate, 1L, c(GTE = 2, CTE0 = 2^(1L - s$ell))[target], "-")
    if (!all(is.finite(error))) stop("Nonfinite estimate for ", s$config_id)
    rows[[r]] <- data.frame(config_id = s$config_id,
      estimator = rep(colnames(estimate), each = length(target)),
      target = rep(target, times = ncol(estimate)), n = 1L,
      sum_error = as.vector(error), sum_abs = as.vector(abs(error)),
      sum_sq = as.vector(error^2), sum_fourth = as.vector(error^4))
    if (length(target) == 2L) {
      loss <- colMeans(error^2)
      rows[[r]] <- rbind(rows[[r]], data.frame(config_id = s$config_id,
        estimator = names(loss), target = "Joint", n = 1L,
        sum_error = NA_real_, sum_abs = NA_real_, sum_sq = loss, sum_fourth = loss^2))
    }
  }
  do.call(rbind, rows)
}

# compare correctly planned designs across consecutive periods using paired draws
period_designs <- function(plan) {
  panel <- plan$reports$config_id[plan$reports$study == "Number of periods"]
  selected <- with(plan$configs, config_id %in% panel & design == "Efficient" &
                     objective == "GTE" & plan_ell == ell & plan_rho == rho)
  cells <- plan$configs[which(selected), c("J", "config_id")]
  cells <- cells[order(cells$J), , drop = FALSE]
  requested_J <- sort(unique(plan$configs$J[plan$configs$config_id %in% panel]))
  if (!identical(cells$J, requested_J) || length(requested_J) < 2L || any(diff(requested_J) != 1L))
    stop("Expected one correctly planned efficient design at each consecutive J.")
  cells
}

validate_batch <- function(batch, plan, plan_md5, job_id, periods) {
  m <- batch$moments
  changes <- batch$period_changes
  moment_names <- c("config_id", "estimator", "target", "n", "sum_error", "sum_abs", "sum_sq", "sum_fourth")
  change_names <- c("J_from", "J_to", "n", "sum_difference", "sum_difference_sq")
  if (!identical(batch$plan_md5, plan_md5) || !identical(batch$job_id, job_id) ||
      !is.data.frame(m) || !identical(names(m), moment_names) ||
      !is.data.frame(changes) || !identical(names(changes), change_names))
    stop("Batch metadata or summary columns disagree with the plan.")

  methods <- c("AIPW-AR(1)", "AIPW-EXCH", "IPW", "OR")
  multi <- plan$reports$config_id[plan$reports$study == "Target estimand"]
  allowed <- rbind(expand.grid(config_id = plan$configs$config_id, estimator = methods, target = "GTE"),
                   expand.grid(config_id = multi, estimator = methods, target = c("CTE0", "Joint")))
  key <- function(x) paste(x$config_id, x$estimator, x$target, sep = "/")
  if (anyDuplicated(key(m)) || !setequal(key(m), key(allowed)) ||
      anyNA(m$n) || any(m$n != plan$per_job) ||
      any(!is.finite(as.matrix(m[c("sum_sq", "sum_fourth")]))) ||
      any(!is.finite(as.matrix(m[m$target != "Joint", c("sum_error", "sum_abs"), drop = FALSE]))))
    stop("Incomplete estimator moments in batch ", job_id, ".")

  # check the replication losses against the accumulated squared errors
  primary <- m[m$estimator == "AIPW-AR(1)", ]
  cells <- paste(primary$config_id, primary$estimator, primary$target, sep = "|")
  replications <- (job_id - 1L) * plan$per_job + seq_len(plan$per_job)
  loss <- batch$loss
  if (!is.matrix(loss) || !is.numeric(loss) ||
      !identical(rownames(loss), as.character(replications)) || !identical(colnames(loss), cells) ||
      any(!is.finite(loss)) || any(loss < 0) ||
      !isTRUE(all.equal(unname(colSums(loss)), primary$sum_sq, tolerance = 1e-10)))
    stop("Invalid AIPW replication losses in batch ", job_id, ".")

  if (!identical(changes$J_from, head(periods$J, -1L)) ||
      !identical(changes$J_to, tail(periods$J, -1L)) ||
      anyNA(changes$n) || any(changes$n != plan$per_job) ||
      any(!is.finite(as.matrix(changes[c("sum_difference", "sum_difference_sq")]))) ||
      any(changes$sum_difference_sq < 0))
    stop("Invalid paired period changes in batch ", job_id, ".")
  gte <- m[m$estimator == "AIPW-AR(1)" & m$target == "GTE", ]
  summed_loss <- gte$sum_sq[match(periods$config_id, gte$config_id)]
  if (!isTRUE(all.equal(changes$sum_difference, diff(summed_loss), tolerance = 1e-10)))
    stop("Paired sums disagree with the GTE squared errors in batch ", job_id, ".")
  invisible(NULL)
}

run_batch <- function(directory, job_id) {
  plan_file <- file.path(directory, "plan.rds")
  plan <- readRDS(plan_file)
  if (!identical(plan$I, 100L)) stop("Expected an I=100 plan in SIM_RUN_DIR.")
  if (!identical(plan$hashes, script_hashes())) stop("The scripts have changed since design preparation.")
  if (length(job_id) != 1L || is.na(job_id) || job_id < 1L || job_id > plan$n_jobs)
    stop("Invalid batch number.")
  periods <- period_designs(plan)
  plan_md5 <- unname(tools::md5sum(plan_file))
  file <- file.path(directory, sprintf("batch_%02d.rds", job_id))
  if (file.exists(file)) {
    validate_batch(readRDS(file), plan, plan_md5, job_id, periods)
    message("Batch ", job_id, " already completed.")
    return(invisible(NULL))
  }
  moments <- NULL
  totals <- c("n", "sum_error", "sum_abs", "sum_sq", "sum_fourth")
  changes <- data.frame(J_from = head(periods$J, -1L), J_to = tail(periods$J, -1L),
                        n = 0L, sum_difference = 0, sum_difference_sq = 0)
  replications <- (job_id - 1L) * plan$per_job + seq_len(plan$per_job)
  loss <- NULL
  for (k in seq_along(replications)) {
    replication <- replications[k]
    estimates <- simulate_replication(plan, replication)
    step <- replication_moments(plan, estimates)
    if (is.null(moments)) moments <- step else moments[totals] <- moments[totals] + step[totals]

    primary <- step[step$estimator == "AIPW-AR(1)", ]
    cells <- paste(primary$config_id, primary$estimator, primary$target, sep = "|")
    if (is.null(loss))
      loss <- matrix(NA_real_, length(replications), length(cells),
                     dimnames = list(as.character(replications), cells))
    if (!identical(cells, colnames(loss))) stop("The AIPW design/target ordering changed.")
    loss[k, ] <- primary$sum_sq

    period_loss <- vapply(estimates[periods$config_id], function(x) (x["GTE", "AIPW-AR(1)"] - 2)^2,
                   numeric(1), USE.NAMES = FALSE)
    difference <- diff(period_loss)  # loss at J_to minus loss at J_from in the same replication
    changes$n <- changes$n + 1L
    changes$sum_difference <- changes$sum_difference + difference
    changes$sum_difference_sq <- changes$sum_difference_sq + difference^2
  }
  batch <- list(job_id = job_id, plan_md5 = plan_md5, moments = moments, period_changes = changes, loss = loss)
  validate_batch(batch, plan, plan_md5, job_id, periods)
  atomic_rds(batch, file)
  message("Completed batch ", job_id, " of ", plan$n_jobs, " for I=", plan$I, ".")
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
  setwd(dirname(normalizePath(script)))
  source("utils_design.R")
  source("utils_estimation.R")
  args <- commandArgs(trailingOnly = TRUE)
  if (Sys.getenv("SIM_I", unset = "100") != "100") stop("This study uses I=100.")
  directory <- file.path(Sys.getenv("SIM_RUN_DIR", unset = "results"), ".work")
  if (identical(args, "prepare")) {
    prepare_plan(directory)
  } else if (length(args) == 2L && args[1L] == "run" && grepl("^[0-9]+$", args[2L])) {
    run_batch(directory, as.integer(args[2L]))
  } else stop("Use Rscript simulation.R prepare or Rscript simulation.R run BATCH.")
}
