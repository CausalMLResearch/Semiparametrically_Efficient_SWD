experimental_periods <- 15L:18L
plateau_durations <- 5L:6L
simulation_seed <- 37519427L
rollout_names <- c("Efficient", "FF", "Linear", "Equally spaced")

mobile_panel <- function(path = "trial_data_mobile.rds") {
  dat <- readRDS(path)
  required <- c("pair_id", "cohort", "day", "sqrt_steps_std")
  if (!is.data.frame(dat) || !all(required %in% names(dat)) ||
      nrow(dat) != 49L * 98L * 2L || anyNA(dat[required]) ||
      !all(is.finite(dat$sqrt_steps_std)) ||
      !all(dat$pair_id %in% seq_len(49L)) || !all(dat$day %in% seq_len(98L)) ||
      !all(dat$cohort %in% c("patient", "caregiver")) ||
      anyDuplicated(dat[c("pair_id", "day", "cohort")])) {
    stop("Expected one finite outcome for each member of each of the 49 dyads on days 1 to 98.")
  }
  panel <- array(NA_real_, c(49L, 98L, 2L),
                 dimnames = list(NULL, NULL, c("patient", "caregiver")))
  role <- match(dat$cohort, dimnames(panel)[[3L]])
  panel[cbind(dat$pair_id, dat$day, role)] <- dat$sqrt_steps_std
  panel
}

# both members receive the same increment, with duration zero on the adoption day
mobile_treated_outcomes <- function(control, adoption, ell) {
  duration <- outer(-adoption, seq_len(dim(control)[2L]), "+")
  increment <- ifelse(duration < 0L, 0, 2^(pmin(duration, ell) - ell + 1L))
  sweep(control, c(1L, 2L), increment, "+")
}

positive_integer <- function(x, name) {
  if (length(x) != 1L || !grepl("^[1-9][0-9]*$", x)) stop("Expected a positive integer for ", name)
  x <- suppressWarnings(as.integer(x))
  if (is.na(x)) stop(name, " exceeds the integer range.")
  x
}

atomic_batch_save <- function(batch, path) {
  tmp <- tempfile(pattern = ".checkpoint_", tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(batch, tmp)
  if (!file.rename(tmp, path)) stop("Could not publish checkpoint ", path)
}

# each period count uses common dyads, dates and ordering across rollouts
simulate_dyad_replication <- function(panel, replication) {
  I <- 40L
  blocks <- lapply(experimental_periods, function(J) {
    list(ids = sample.int(dim(panel)[1L], I),
         start = sample.int(dim(panel)[2L] - (2L * J - 1L) + 1L, 1L),
         permutation = sample.int(I))
  })
  count_names <- paste0("n", seq_len(max(experimental_periods)))
  records <- vector("list", length(experimental_periods) * length(plateau_durations))
  pos <- 0L
  for (index in seq_along(experimental_periods)) {
    J <- experimental_periods[index]
    block <- blocks[[index]]
    historical_days <- block$start + seq_len(J - 1L) - 1L
    trial_days <- tail(historical_days, 1L) + seq_len(J)
    history <- panel[block$ids, historical_days, , drop = FALSE]
    control <- panel[block$ids, trial_days, , drop = FALSE]
    planning_covariance <- dyad_covariances(history, J)[["AIPW"]]
    for (ell in plateau_durations) {
      pi <- dyad_design(J, ell, planning_covariance)$pi
      counts <- matrix(NA_integer_, nrow = length(rollout_names), ncol = length(count_names),
                       dimnames = list(NULL, count_names))
      estimates <- numeric(length(rollout_names))
      for (k in seq_along(rollout_names)) {
        n <- rollout_counts(I, J, rollout_names[k], pi = pi)
        Z <- rep(seq_len(J), times = n)[block$permutation]
        observed <- mobile_treated_outcomes(control, Z, ell)
        estimates[k] <- tryCatch(dyad_estimates(observed, Z, n, ell)[["AIPW"]],
          error = function(e) stop("J=", J, ", ell=", ell, ", ", rollout_names[k], ": ",
                                   conditionMessage(e), call. = FALSE))
        counts[k, seq_along(n)] <- n
      }
      if (any(!is.finite(estimates))) stop("Nonfinite primary AIPW estimate.")
      pos <- pos + 1L
      records[[pos]] <- data.frame(replication = replication, J = J, ell = ell,
                                   design = rollout_names, estimate = estimates, counts)
    }
  }
  do.call(rbind, records)
}

simulation_signature <- function() {
  files <- c("simulation.R", "utils_cluster_design.R", "utils_cluster_trial_covariance.R",
             "utils_cluster_estimation.R", "trial_data_mobile.rds")
  signature <- unname(tools::md5sum(files))
  if (anyNA(signature)) stop("Missing a simulation source file or the mobile data.")
  signature
}

run_dyad_batch <- function(job, jobs, per_job, output_dir) {
  if (job > jobs || as.double(jobs) * per_job > .Machine$integer.max) {
    stop("Invalid job index or batch size.")
  }
  first <- (job - 1L) * per_job + 1L
  last <- job * per_job
  metadata <- list(job = job, jobs = jobs, per_job = per_job, first_rep = first,
                   last_rep = last, signature = simulation_signature())
  work_dir <- file.path(output_dir, ".work")
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(work_dir)) stop("Cannot create ", work_dir)
  path <- file.path(work_dir, sprintf("batch_%03d.rds", job))
  if (file.exists(path)) {
    saved <- readRDS(path)
    if (!is.data.frame(saved) ||
        !identical(attr(saved, "batch_metadata", exact = TRUE), metadata) ||
        !identical(attr(saved, "simulation_seed", exact = TRUE), simulation_seed) ||
        nrow(saved) != per_job * length(experimental_periods) * length(plateau_durations) * length(rollout_names) ||
        !identical(sort(unique(saved$replication)), seq.int(first, last))) {
      stop("Completed batch has incompatible configuration or contents: ", path,
           ". Use a fresh DYAD_OUTPUT_DIR for a different configuration.")
    }
    message("Batch ", job, " is already complete.")
    return(invisible(NULL))
  }
  panel <- mobile_panel()
  set.seed(simulation_seed, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion",
           sample.kind = "Rejection")
  stream <- .Random.seed
  for (i in seq_len(first - 1L)) stream <- parallel::nextRNGStream(stream)
  records <- vector("list", per_job)
  for (offset in seq_len(per_job)) {
    replication <- first + offset - 1L
    assign(".Random.seed", stream, envir = .GlobalEnv)
    records[[offset]] <- tryCatch(simulate_dyad_replication(panel, replication),
                                  error = function(e) stop("Replication ", replication, ": ", conditionMessage(e)))
    stream <- parallel::nextRNGStream(stream)
  }
  result <- do.call(rbind, records)
  attr(result, "simulation_seed") <- simulation_seed
  attr(result, "batch_metadata") <- metadata
  atomic_batch_save(result, path)
  message("Finished batch ", job, " (replications ", first, " through ", last, ").")
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Run from the extracted folder: Rscript --vanilla simulation.R JOB_ID")
  source("utils_cluster_design.R")
  source("utils_cluster_trial_covariance.R")
  source("utils_cluster_estimation.R")
  run_dyad_batch(positive_integer(args, "JOB_ID"),
                 positive_integer(Sys.getenv("DYAD_JOBS", "50"), "DYAD_JOBS"),
                 positive_integer(Sys.getenv("DYAD_REPS_PER_JOB", "40"), "DYAD_REPS_PER_JOB"),
                 Sys.getenv("DYAD_OUTPUT_DIR", "results"))
}
