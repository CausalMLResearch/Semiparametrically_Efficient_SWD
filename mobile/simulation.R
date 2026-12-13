load_mobile_panels <- function(file = "trial_data_mobile.rds") {
  data <- readRDS(file)
  required <- c("pair_id", "cohort", "day", "sqrt_steps_std")
  if (!is.data.frame(data) || !all(required %in% names(data)))
    stop("Expected the cleaned Roadmap data with columns ", paste(required, collapse = ", "), ".")
  if (nrow(data) != 49L * 98L * 2L || anyNA(data[required]) ||
      any(!is.finite(data$sqrt_steps_std)) ||
      !setequal(data$cohort, c("patient", "caregiver")) ||
      !all(data$pair_id %in% 1:49) || !all(data$day %in% 1:98) ||
      anyDuplicated(data[c("pair_id", "cohort", "day")]))
    stop("Expected one finite step outcome for each dyad, cohort and study day.")

  cohorts <- c("patient", "caregiver")
  setNames(lapply(cohorts, function(cohort) {
    x <- data[data$cohort == cohort, ]
    panel <- matrix(NA_real_, nrow = 49L, ncol = 98L)
    panel[cbind(x$pair_id, x$day)] <- x$sqrt_steps_std
    panel
  }), cohorts)
}

# duration is zero on the adoption day
observed_outcomes <- function(control, Z, ell) {
  duration <- outer(-Z, seq_len(ncol(control)), "+")
  increment <- ifelse(duration < 0L, 0, 2^(pmin(duration, ell) - ell + 1L))
  control + increment
}

experiment_moments <- function(estimates, cohort, J, ell) {
  error <- estimates - 2
  rows <- data.frame(cohort = cohort, J = J, ell = ell,
                     design = rep(colnames(error), each = nrow(error)),
                     estimator = rep(rownames(error), times = ncol(error)),
                     n = 1L, sum_error = as.vector(error), sum_sq = as.vector(error^2),
                     sum_abs = as.vector(abs(error)), sum_fourth = as.vector(error^4))
  benchmarks <- c("FF", "Linear", "Equally spaced")
  # positive differences favor the efficient design
  difference <- unname(error["AIPW", benchmarks]^2 - error["AIPW", "Efficient"]^2)
  paired <- data.frame(cohort = cohort, J = J, ell = ell, benchmark = benchmarks,
                       n = 1L, sum_diff = difference, sum_diff_sq = difference^2)
  list(moments = rows, paired = paired)
}

simulate_mobile_replication <- function(panels) {
  I <- 40L
  designs <- c("Efficient", "FF", "Linear", "Equally spaced")
  periods <- 8L:12L
  # for each J the cohorts and designs share dyads, days and a permutation
  blocks <- lapply(periods, function(J) {
    list(id = sample.int(49L, I), start = sample.int(98L - (2L * J - 1L) + 1L, 1L),
         permutation = sample.int(I))
  })

  results <- list()
  for (k in seq_along(periods)) {
    J <- periods[k]
    block <- blocks[[k]]
    historical_days <- block$start + seq_len(J - 1L) - 1L
    experimental_days <- tail(historical_days, 1L) + seq_len(J)
    methods <- if (J == 11L) c("AIPW", "AIPW-EXCH", "IPW", "OR") else "AIPW"

    for (cohort in names(panels)) {
      history <- panels[[cohort]][block$id, historical_days, drop = FALSE]
      control <- panels[[cohort]][block$id, experimental_days, drop = FALSE]
      fit <- fit_historical_covariance(history)
      covariance <- ri_ar_covariance(J, fit$rho, fit$sigma_epsilon_sq, fit$sigma_alpha_sq)

      for (ell in 5L:6L) {
        context <- sprintf("%s, J=%d, ell=%d, historical day %d", cohort, J, ell, block$start)
        efficient <- tryCatch(optimize_mobile_rollout(J, ell, covariance),
                              error = function(e) stop(context, ": ", conditionMessage(e)))
        estimates <- matrix(NA_real_, length(methods), length(designs),
                            dimnames = list(methods, designs))
        for (design in designs) {
          counts <- rollout_counts(I, J, design, pi = efficient$pi)
          if (sum(counts) != I || counts[1L] < 1L || counts[J] < 1L)
            stop("Unsupported allocation for ", context, ", ", design)
          Z <- rep(seq_len(J), times = counts)[block$permutation]
          Y <- observed_outcomes(control, Z, ell)
          answer <- tryCatch(estimate_mobile(Y, Z, ell, all_estimators = (J == 11L)),
            error = function(e) stop(context, ", ", design, ": ", conditionMessage(e)))
          if (!all(methods %in% names(answer)) || any(!is.finite(answer[methods])))
            stop("Incomplete estimates for ", context, ", ", design)
          estimates[, design] <- answer[methods]
        }
        results[[length(results) + 1L]] <- experiment_moments(estimates, cohort, J, ell)
      }
    }
  }
  list(moments = do.call(rbind, lapply(results, "[[", "moments")),
       paired = do.call(rbind, lapply(results, "[[", "paired")))
}

add_moments <- function(total, new, keys) {
  if (is.null(total)) return(new)
  if (!identical(total[keys], new[keys])) stop("Inconsistent keys across replications.")
  numbers <- setdiff(names(new), keys)
  total[numbers] <- total[numbers] + new[numbers]
  total
}

# retain paired losses for the bootstrap
primary_loss_row <- function(moments, replication) {
  primary <- moments[moments$estimator == "AIPW", , drop = FALSE]
  keys <- c("cohort", "J", "ell", "design", "estimator")
  cells <- do.call(paste, c(primary[keys], sep = "|"))
  if (length(cells) != 80L || anyDuplicated(cells)) stop("Invalid primary AIPW settings.")
  matrix(primary$sum_sq, nrow = 1L, dimnames = list(as.character(replication), cells))
}

atomic_batch_save <- function(batch, path) {
  tmp <- tempfile(pattern = ".batch_", tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(batch, tmp)
  if (!file.rename(tmp, path)) stop("Could not publish ", path)
}

positive_integer <- function(value, name) {
  if (length(value) != 1L || !grepl("^[1-9][0-9]*$", value))
    stop(name, " must be a positive integer.")
  value <- suppressWarnings(as.integer(value))
  if (is.na(value)) stop(name, " is too large.")
  value
}

run_mobile_batch <- function(job, jobs, per_job, results_dir) {
  if (job > jobs || as.double(jobs) * per_job > .Machine$integer.max)
    stop("Invalid batch number or replication settings.")
  first <- as.integer((job - 1L) * per_job + 1L)
  last <- as.integer(job * per_job)
  work_dir <- file.path(results_dir, ".work")
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(work_dir)) stop("Could not create ", work_dir)

  path <- file.path(work_dir, sprintf("batch_%02d.rds", job))
  partial <- paste0(path, ".partial")
  inputs <- c("simulation.R", "utils_design.R", "utils_estimation.R", "trial_data_mobile.rds")
  signature <- unname(tools::md5sum(inputs))
  if (anyNA(signature)) stop("Missing a study script or the cleaned data.")
  batch <- list(job_id = job, first_rep = first, last_rep = first - 1L,
                signature = signature, target_last = last, moments = NULL, paired = NULL, loss = NULL)
  checkpoint <- if (file.exists(path)) path else partial
  if (file.exists(checkpoint)) {
    saved <- readRDS(checkpoint)
    if (!identical(saved[c("job_id", "first_rep", "signature", "target_last")],
                   batch[c("job_id", "first_rep", "signature", "target_last")]) ||
        length(saved$last_rep) != 1L || !is.finite(saved$last_rep) ||
        saved$last_rep < first || saved$last_rep > last ||
        nrow(saved$moments) != 128L || nrow(saved$paired) != 60L ||
        any(saved$moments$n != saved$last_rep - first + 1L) ||
        any(saved$paired$n != saved$last_rep - first + 1L))
      stop("Checkpoint does not match this batch: ", checkpoint)
    cells <- colnames(primary_loss_row(saved$moments, saved$last_rep))
    if (!is.matrix(saved$loss) || !is.numeric(saved$loss) ||
        !identical(rownames(saved$loss), as.character(seq.int(first, saved$last_rep))) ||
        !identical(colnames(saved$loss), cells) ||
        any(!is.finite(saved$loss)) || any(saved$loss < 0))
      stop("Invalid replication losses in ", checkpoint)
    if (identical(checkpoint, path)) {
      if (saved$last_rep != last) stop("Incomplete final batch at ", path)
      message("Batch ", job, " is already complete.")
      return(invisible(NULL))
    }
    batch <- saved
  }

  panels <- load_mobile_panels()
  # one reproducible random-number stream per replication
  set.seed(405621087L, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
  stream <- .Random.seed
  for (i in seq_len(batch$last_rep)) stream <- parallel::nextRNGStream(stream)
  if (batch$last_rep < last) for (replication in seq.int(batch$last_rep + 1L, last)) {
    assign(".Random.seed", stream, envir = .GlobalEnv)
    step <- tryCatch(simulate_mobile_replication(panels),
                     error = function(e) stop("Replication ", replication, ": ", conditionMessage(e)))
    batch$moments <- add_moments(batch$moments, step$moments,
                                 c("cohort", "J", "ell", "design", "estimator"))
    batch$paired <- add_moments(batch$paired, step$paired, c("cohort", "J", "ell", "benchmark"))
    batch$loss <- rbind(batch$loss, primary_loss_row(step$moments, replication))
    batch$last_rep <- replication
    atomic_batch_save(batch, partial)
    stream <- parallel::nextRNGStream(stream)
    message("Batch ", job, ": completed replication ", replication, " of ", last)
  }
  if (!file.rename(partial, path)) stop("Could not publish ", path)
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Run from mobile: Rscript simulation.R JOB_ID")
  source("utils_design.R")
  source("utils_estimation.R")
  run_mobile_batch(positive_integer(args, "JOB_ID"),
                   positive_integer(Sys.getenv("MOBILE_JOBS", "50"), "MOBILE_JOBS"),
                   positive_integer(Sys.getenv("MOBILE_PER_JOB", "40"), "MOBILE_PER_JOB"),
                   Sys.getenv("MOBILE_RESULTS_DIR", "results"))
}
