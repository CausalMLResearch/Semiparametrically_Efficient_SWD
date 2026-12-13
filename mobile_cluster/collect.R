source("simulation.R")
source("draw_figure.R")

read_dyad_results <- function(directory, jobs, per_job, grid) {
  work <- file.path(directory, ".work")
  names_expected <- sprintf("batch_%03d.rds", seq_len(jobs))
  found <- list.files(work, pattern = "^batch_[0-9]+[.]rds$")
  if (!setequal(names_expected, found)) {
    stop("Expected ", jobs, " completed batches in ", work, ". Missing: ",
         paste(setdiff(names_expected, found), collapse = ", "),
         ". Unexpected: ", paste(setdiff(found, names_expected), collapse = ", "))
  }
  signatures <- simulation_signature()
  counts <- paste0("n", seq_len(max(experimental_periods)))
  columns <- c("replication", "J", "ell", "design", "estimate", counts)
  batches <- vector("list", jobs)
  for (job in seq_len(jobs)) {
    path <- file.path(work, names_expected[job])
    batch <- readRDS(path)
    first <- (job - 1L) * per_job + 1L
    last <- job * per_job
    metadata <- list(job = job, jobs = jobs, per_job = per_job, first_rep = first,
                     last_rep = last, signature = signatures)
    if (!is.data.frame(batch) || anyDuplicated(names(batch)) ||
        !all(columns %in% names(batch)) || nrow(batch) != per_job * nrow(grid) ||
        !identical(attr(batch, "simulation_seed", exact = TRUE), simulation_seed) ||
        !identical(attr(batch, "batch_metadata", exact = TRUE), metadata) ||
        !all(batch$replication %in% seq.int(first, last))) {
      stop("The batch contents, seed or configuration disagree with ", path)
    }
    batches[[job]] <- batch[columns]
  }
  do.call(rbind, batches)
}

# resample paired experiments across designs
bootstrap_mse <- function(loss) {
  n <- nrow(loss)
  set.seed(20261118L, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  result <- matrix(NA_real_, 1000L, ncol(loss))
  for (b in seq_len(nrow(result))) {
    draw <- sample.int(n, n, replace = TRUE)
    result[b, ] <- colMeans(loss[draw, , drop = FALSE])
  }
  result
}

percent_reduction <- function(efficient, benchmark) {
  gain <- 100 * (1 - efficient / benchmark)
  gain[benchmark == 0] <- NA_real_
  gain
}

interval95 <- function(x) {
  if (anyNA(x)) return(c(NA_real_, NA_real_))
  unname(stats::quantile(x, probs = c(0.025, 0.975), type = 7L))
}

dyad_summary <- function(data, grid, n) {
  key <- function(j, ell, design) paste(j, ell, design, sep = ":")
  grid_key <- key(grid$J, grid$ell, grid$design)
  group <- match(key(data$J, data$ell, data$design), grid_key)
  index <- data$replication + n * (group - 1L)
  if (nrow(data) != n * nrow(grid) || anyNA(group) ||
      !all(data$replication %in% seq_len(n)) || anyDuplicated(index) ||
      !all(is.finite(data$estimate))) {
    stop("Each replication must have one finite AIPW estimate per setting and design.")
  }
  loss <- matrix(NA_real_, n, nrow(grid))
  loss[index] <- (data$estimate - 2)^2
  mse <- colMeans(loss)
  efficient <- match(key(grid$J, grid$ell, "Efficient"), grid_key)

  bands <- differences <- gains <- matrix(NA_real_, nrow = 2L, ncol = nrow(grid))
  if (n > 1L) {
    boot <- bootstrap_mse(loss)
    paired_efficient <- boot[, efficient, drop = FALSE]
    bands <- apply(boot, 2L, interval95)
    differences <- apply(boot - paired_efficient, 2L, interval95)
    gains <- apply(percent_reduction(paired_efficient, boot), 2L, interval95)
  }

  counts <- as.matrix(data[paste0("n", seq_len(max(experimental_periods)))])
  unused <- outer(data$J, seq_len(ncol(counts)), FUN = "<")
  observed <- counts[!unused]
  if (!identical(unname(is.na(counts)), unname(unused)) ||
      !all(is.finite(observed)) || any(observed < 0 | observed != floor(observed)) ||
      any(rowSums(counts, na.rm = TRUE) != 40L) ||
      any(counts[, 1L] < 1L) || any(counts[cbind(seq_len(nrow(data)), data$J)] < 1L)) {
    stop("Expected 40 dyads, occupied endpoints and counts for each of the J sequences.")
  }
  ff <- which(data$design == "FF")
  if (any(counts[ff, 1L] != 20L) || any(counts[cbind(ff, data$J[ff])] != 20L)) {
    stop("Fifty-fifty must assign exactly 20 dyads to each endpoint.")
  }
  counts[unused] <- 0L
  ordered_counts <- counts[order(index), , drop = FALSE]
  efficient_rows <- rep(seq_len(n), nrow(grid)) + rep(n * (efficient - 1L), each = n)
  # half the absolute count difference gives the minimum number of reassignments
  distances <- rowSums(abs(ordered_counts - ordered_counts[efficient_rows, , drop = FALSE])) / 2
  distances <- matrix(distances, nrow = n, ncol = nrow(grid))

  data.frame(J = grid$J, ell = grid$ell, design = grid$design, estimator = "AIPW", n = n,
             mse = mse, mse_boot_lower95 = bands[1L, ], mse_boot_upper95 = bands[2L, ],
             benchmark_minus_efficient_mse = mse - mse[efficient],
             paired_difference_lower95 = differences[1L, ], paired_difference_upper95 = differences[2L, ],
             efficient_mse_reduction_pct = percent_reduction(mse[efficient], mse),
             paired_reduction_lower95 = gains[1L, ], paired_reduction_upper95 = gains[2L, ],
             benchmark_lower_minus_efficient_upper = bands[1L, ] - bands[2L, efficient],
             mean_dyads_reassigned_to_match_efficient = colMeans(distances),
             min_dyads_reassigned_to_match_efficient = apply(distances, 2L, min),
             identical_allocations = colSums(distances == 0))
}

write_dyad_png <- function(pdf, png, summary) {
  converter <- Sys.which("pdftoppm")
  if (nzchar(converter)) {
    prefix <- tools::file_path_sans_ext(png)
    status <- system2(converter, c("-png", "-r", "205", "-singlefile", shQuote(pdf), shQuote(prefix)))
    if (status == 0L && file.exists(png)) return(TRUE)
  }
  native <- identical(Sys.info()[["sysname"]], "Darwin")
  backend <- if (native) "aqua" else "cairo"
  if (isTRUE(capabilities(backend, Xchk = FALSE)) && isTRUE(capabilities("png", Xchk = FALSE))) {
    write_dyad_plot(png, summary, experimental_periods, plateau_durations, raster = TRUE)
    return(TRUE)
  }
  FALSE
}

collect_dyads <- function(directory, jobs, per_job, figure_dir = "Revision_Figures") {
  n <- as.double(jobs) * per_job
  grid <- expand.grid(design = rollout_names, J = experimental_periods, ell = plateau_durations,
                      stringsAsFactors = FALSE)
  if (n * nrow(grid) > .Machine$integer.max) stop("Too many trial estimates for collection.")
  n <- as.integer(n)
  data <- read_dyad_results(directory, jobs, per_job, grid)
  summary <- dyad_summary(data, grid, n)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(".collect_", tmpdir = figure_dir)
  if (!dir.create(staging)) stop("Cannot stage figures in ", figure_dir)
  csv <- tempfile(".summary_", tmpdir = directory)
  on.exit(unlink(c(staging, csv), recursive = TRUE), add = TRUE)
  pdf <- file.path(staging, "mobile_cluster.pdf")
  png <- file.path(staging, "mobile_cluster.png")
  write_dyad_plot(pdf, summary, experimental_periods, plateau_durations)
  has_png <- write_dyad_png(pdf, png, summary)
  utils::write.csv(summary, csv, row.names = FALSE)
  for (file in c(pdf, if (has_png) png)) {
    destination <- file.path(figure_dir, basename(file))
    if (!file.rename(file, destination)) stop("Could not publish ", destination)
  }
  if (!has_png) {
    unlink(file.path(figure_dir, "mobile_cluster.png"))
    message("The PNG preview requires pdftoppm or an R PNG device with Cairo or Quartz.")
  }
  summary_file <- file.path(directory, "summary.csv")
  if (!file.rename(csv, summary_file)) stop("Could not publish ", summary_file)
  message("Collected ", n, " paired replications per setting in ", summary_file,
          " and wrote the figure to ", figure_dir)
  invisible(summary)
}

if (sys.nframe() == 0L) {
  collect_dyads(Sys.getenv("DYAD_OUTPUT_DIR", "results"),
                positive_integer(Sys.getenv("DYAD_JOBS", "50"), "DYAD_JOBS"),
                positive_integer(Sys.getenv("DYAD_REPS_PER_JOB", "40"), "DYAD_REPS_PER_JOB"),
                Sys.getenv("DYAD_FIGURE_DIR", "Revision_Figures"))
}
