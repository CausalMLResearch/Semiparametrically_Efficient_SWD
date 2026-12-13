plot_empirical <- function(summary, figure_dir = "Revision_Figures",
                           ell_values = 5L:6L, j_values = 8L:12L,
                           font_family = "Nimbus Roman", filename = "mobile.pdf",
                           y_limits = NULL) {
  packages <- c("ggplot2", "RColorBrewer")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Install the plotting packages first: ", paste(missing, collapse = ", "))
  }
  if (length(ell_values) != 2L || anyDuplicated(ell_values)) {
    stop("This layout requires two distinct values of ell.")
  }
  if (!is.character(filename) || length(filename) != 1L || is.na(filename) ||
      !nzchar(filename) || basename(filename) != filename) {
    stop("filename must be a nonempty file name within figure_dir.")
  }
  data <- .roadmap_plot_data(summary, ell_values, j_values)
  design_names <- levels(data$design)

  colors <- setNames(rev(RColorBrewer::brewer.pal(6, "Set3"))[1:4], design_names)
  labels <- expression(bold(Z)[linear], bold(Z)[equal], bold(Z)[ff], bold(Z)[efficient])
  if (is.null(y_limits)) y_limits <- .roadmap_y_limits(data)
  if (!is.numeric(y_limits) || length(y_limits) != 2L ||
      any(!is.finite(y_limits)) || y_limits[1] >= y_limits[2]) {
    stop("y_limits must contain two finite, increasing numeric values.")
  }
  y_breaks <- pretty(y_limits, n = 5L)
  y_breaks <- y_breaks[y_breaks >= y_limits[1] & y_breaks <= y_limits[2]]

  make_plot <- function(cohort, ell, unicode = TRUE) {
    panel_data <- data[data$cohort == cohort & data$ell == ell, , drop = FALSE]
    cohort_label <- if (cohort == "patient") "Patient" else "Caregiver"
    title <- paste0(cohort_label, " Cohort: ", if (unicode) "\u2113" else "l",
                    " = ", ell)
    p <- ggplot2::ggplot(panel_data, ggplot2::aes(x = J, y = mse, color = design, fill = design))
    if (all(panel_data$n > 1L)) {
      p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_lower, ymax = ci_upper),
                                    alpha = 0.2, linewidth = 0.25)
    }
    p + ggplot2::geom_line(linewidth = 1) +
      ggplot2::geom_point(size = 2, stroke = 0.2) +
      ggplot2::scale_color_manual(values = colors, breaks = design_names, labels = labels,
                                  drop = FALSE, name = NULL) +
      ggplot2::scale_fill_manual(values = colors, breaks = design_names, labels = labels,
                                 drop = FALSE, name = NULL) +
      ggplot2::scale_x_continuous(breaks = j_values,
                                  expand = ggplot2::expansion(mult = 0.06)) +
      ggplot2::scale_y_continuous(breaks = y_breaks, expand = c(0, 0)) +
      ggplot2::coord_cartesian(ylim = y_limits) +
      ggplot2::labs(x = "J", y = "MSE", title = title) +
      ggplot2::theme_bw(base_family = font_family) +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(linewidth = 0.3, color = "gray90"),
        axis.text = ggplot2::element_text(size = 14),
        axis.title = ggplot2::element_text(size = 16),
        plot.title = ggplot2::element_text(size = 16, hjust = 0.5,
                                          margin = ggplot2::margin(b = 3)),
        plot.margin = ggplot2::margin(5, 5, 5, 5),
        legend.position = "none", aspect.ratio = 1
      )
  }

  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(figure_dir)) stop("Cannot create figure directory: ", figure_dir)
  figure_file <- file.path(figure_dir, filename)
  temporary_file <- tempfile(pattern = paste0(".", tools::file_path_sans_ext(filename), "-"),
                             tmpdir = figure_dir, fileext = ".pdf")
  plot_device <- NULL
  on.exit({
    if (!is.null(plot_device) && plot_device %in% grDevices::dev.list()) {
      try(grDevices::dev.off(plot_device), silent = TRUE)
    }
    if (file.exists(temporary_file)) unlink(temporary_file)
  }, add = TRUE)
  old_device <- grDevices::dev.cur()
  cairo_opened <- FALSE
  if (!identical(Sys.info()[["sysname"]], "Darwin") && isTRUE(capabilities("cairo", Xchk = FALSE))) {
    cairo_opened <- tryCatch({
      suppressWarnings(grDevices::cairo_pdf(temporary_file, width = 13, height = 3,
                                            family = font_family, onefile = TRUE))
      grDevices::dev.cur() != old_device
    }, error = function(e) FALSE)
  }
  if (!cairo_opened) {
    if (grDevices::dev.cur() != old_device) grDevices::dev.off()
    grDevices::pdf(temporary_file, width = 13, height = 3, family = "Times",
                   onefile = TRUE, useDingbats = FALSE)
    font_family <- "Times"
  }
  plot_device <- unname(grDevices::dev.cur())
  grid::grid.newpage()

  cohorts <- rep(c("patient", "caregiver"), each = 2L)
  panel_ell <- rep(ell_values, 2L)
  plots <- Map(function(cohort, ell) make_plot(cohort, ell, cairo_opened),
               cohorts, panel_ell)
  grobs <- lapply(plots, ggplot2::ggplotGrob)
  if (!cairo_opened) {
    for (k in seq_along(grobs)) {
      index <- which(grobs[[k]]$layout$name == "title")
      prefix <- if (cohorts[k] == "patient") "Patient Cohort: " else "Caregiver Cohort: "
      grobs[[k]]$grobs[[index]] <- .roadmap_title(prefix, panel_ell[k], font_family)
    }
  }
  legend_plot <- plots[[1]] + ggplot2::labs(title = NULL) +
    ggplot2::theme(legend.position = "right", legend.title = ggplot2::element_blank(),
                   legend.text = ggplot2::element_text(size = 18, family = font_family),
                   legend.key.width = grid::unit(0.25, "in"),
                   legend.key.height = grid::unit(0.25, "in"),
                   legend.margin = ggplot2::margin(0, 0, 0, 0))
  legend_gtable <- ggplot2::ggplotGrob(legend_plot)
  indices <- grep("^guide-box", legend_gtable$layout$name)
  indices <- indices[vapply(legend_gtable$grobs[indices],
                             function(x) inherits(x, "gtable"), logical(1))]
  if (length(indices) != 1L) stop("Could not construct the shared legend.")
  grobs[[5]] <- legend_gtable$grobs[[indices]]

  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 1L, ncol = 5L, widths = grid::unit(c(1, 1, 1, 1, 0.58), "null"))))
  for (k in seq_along(grobs)) {
    grid::pushViewport(grid::viewport(layout.pos.row = 1L, layout.pos.col = k))
    grid::grid.draw(grobs[[k]])
    grid::popViewport()
  }
  grid::popViewport()

  grDevices::dev.off(plot_device)
  plot_device <- NULL
  size <- file.info(temporary_file)$size
  if (length(size) != 1L || !is.finite(size) || size <= 0) {
    stop("The completed figure is empty: ", figure_file)
  }
  if (!file.rename(temporary_file, figure_file)) {
    stop("Cannot save the completed figure: ", figure_file)
  }
  invisible(normalizePath(figure_file, mustWork = TRUE))
}

.roadmap_plot_data <- function(summary, ell_values, j_values) {
  required <- c("cohort", "ell", "J", "design", "estimator", "mse",
                "mse_boot_lower95", "mse_boot_upper95", "n")
  if (!all(required %in% names(summary))) stop("The summary table is incomplete.")

  design_names <- c("Linear", "Equal", "FF", "Efficient")
  design_lookup <- c(linear = "Linear", equal = "Equal", ff = "FF",
                     efficient = "Efficient", "equally spaced" = "Equal")
  data <- summary[summary$estimator == "AIPW", required, drop = FALSE]
  data$cohort <- tolower(as.character(data$cohort))
  data$design <- unname(design_lookup[tolower(as.character(data$design))])
  if (anyNA(data$design)) stop("An AIPW summary has an unknown design.")
  data <- data[data$cohort %in% c("patient", "caregiver") &
                 data$ell %in% ell_values & data$J %in% j_values, , drop = FALSE]
  key <- paste(data$cohort, data$ell, data$J, data$design)
  expected <- expand.grid(cohort = c("patient", "caregiver"), ell = ell_values,
                          J = j_values, design = design_names,
                          stringsAsFactors = FALSE)
  expected_key <- with(expected, paste(cohort, ell, J, design))
  if (anyDuplicated(key) || !setequal(key, expected_key)) {
    stop("The AIPW summary must contain every cohort, ell, J, and design exactly once.")
  }
  data$ci_lower <- data$mse_boot_lower95
  data$ci_upper <- data$mse_boot_upper95
  n <- unique(data$n)
  if (length(n) != 1L || !is.finite(n) || n < 1L ||
      any(!is.finite(data$mse)) || any(data$mse < 0) ||
      (n > 1L && (any(!is.finite(data$ci_lower)) || any(!is.finite(data$ci_upper)) ||
                  any(data$ci_lower < 0) || any(data$ci_lower > data$ci_upper)))) {
    stop("The AIPW MSE summaries or Monte Carlo intervals are invalid.")
  }
  data$design <- factor(data$design, levels = design_names)
  data <- data[order(data$cohort, data$ell, data$design, data$J), ]

  data
}

.roadmap_y_limits <- function(data) {
  y_range <- range(c(0, data$mse, data$ci_lower, data$ci_upper), na.rm = TRUE)
  if (diff(y_range) == 0) y_range[2] <- y_range[1] + 1
  y_range + c(0, 0.04 * diff(y_range))
}

# draw the script ell as a path when the pdf font lacks the glyph
.roadmap_title <- function(prefix, ell, family) {
  x <- c(.24,.2665,.2893,.3088,.3254,.3397,.352,.3706,.3864,.399,.4083,.414,.416,.4139,.4077,.3979,.3846,.3682,.349,.3089,.2723,.2386,.2074,.178,.15,.1359,.1251,.1165,.1093,.1024,.095,.0892,.0846,.0811,.0788,.0774,.077,.0776,.0793,.0818,.0847,.0879,.091,.0955,.1025,.1114,.1215,.1323,.143,.1404,.1385,.1373,.1365,.1361,.136,.1381,.1442,.1544,.1684,.1863,.208,.2232,.2377,.2516,.265,.2777,.29,.2956,.3005,.3045,.3075,.3094,.31,.3095,.3081,.306,.3032,.2998,.296,.2918,.2881,.2849,.2819,.2789,.276,.267,.2589,.2514,.2441,.2367,.229,.2239,.2197,.2164,.214,.2125,.212,.213,.2157,.22,.2256,.2324,.24,
         .249,.267,.2834,.2991,.3149,.3316,.35,.3566,.3624,.3673,.3709,.3732,.374,.3731,.3706,.3666,.3614,.3551,.348,.3364,.3232,.3083,.2911,.2715,.249)
  y <- c(.262,.2907,.3161,.339,.3599,.3793,.398,.4304,.4631,.4956,.5272,.5572,.585,.6089,.6294,.6461,.6586,.6663,.669,.6582,.6251,.569,.4889,.3838,.253,.2364,.2239,.2144,.2068,.2,.193,.187,.1818,.1772,.1732,.1695,.166,.1614,.1568,.1526,.1492,.1469,.146,.1476,.152,.1589,.1676,.1778,.189,.1595,.136,.1172,.102,.089,.077,.0484,.0248,.0063,-.0071,-.0153,-.018,-.0164,-.0117,-.0039,.007,.021,.038,.0484,.0584,.068,.0769,.0849,.092,.0967,.1006,.1037,.1061,.1075,.108,.1076,.1062,.1037,.1001,.0953,.089,.0716,.0582,.0484,.0418,.0381,.037,.0377,.0399,.0435,.0484,.0546,.062,.0793,.1052,.138,.1761,.218,.262,
         .32,.4222,.5003,.5567,.5941,.6147,.621,.6198,.6164,.611,.604,.5955,.586,.571,.5536,.5345,.5144,.494,.474,.4468,.421,.3959,.371,.3459,.32)
  gp <- grid::gpar(fontfamily = family, fontsize = 16)
  left <- grid::textGrob(prefix, just = "left", gp = gp)
  right <- grid::textGrob(paste0(" = ", ell), just = "left", gp = gp)
  glyph_width <- grid::unit(0.479 * 16, "points")
  origin <- grid::unit(0.5, "npc") -
    (grid::grobWidth(left) + glyph_width + grid::grobWidth(right)) / 2
  left$x <- origin
  right$x <- origin + grid::grobWidth(left) + glyph_width
  glyph <- grid::pathGrob(
    x = origin + grid::grobWidth(left) + grid::unit(x * 16, "points"),
    y = grid::unit(0.5, "npc") + grid::unit((y - 0.325) * 16, "points"),
    id = rep(1:2, c(103, 25)), rule = "evenodd",
    gp = grid::gpar(fill = "black", col = NA))
  grid::grobTree(left, glyph, right)
}


# resample the same experiments across cohorts and designs
bootstrap_mse <- function(summary, loss, keys, primary, n) {
  required <- c(keys, "mse", "mcse_mse")
  if (!all(required %in% names(summary)) || !is.logical(primary) ||
      length(primary) != nrow(summary) || anyNA(primary) || !any(primary))
    stop("Missing plotted estimator or columns in the simulation summary.")
  if (!is.matrix(loss) || !is.numeric(loss) || n < 1L || nrow(loss) != n ||
      !identical(rownames(loss), as.character(seq_len(n))) ||
      any(!is.finite(loss)) || any(loss < 0))
    stop("Expected one finite nonnegative loss per replication and plotted setting.")

  cells <- summary[primary, , drop = FALSE]
  id <- do.call(paste, c(cells[keys], sep = "|"))
  if (anyNA(cells[keys]) || anyDuplicated(id) || anyDuplicated(colnames(loss)) ||
      !setequal(colnames(loss), id)) stop("Loss columns and plotted settings disagree.")
  loss <- loss[, id, drop = FALSE]
  agrees <- function(x, y) {
    all(is.finite(y)) && all(abs(x - y) <= 1e-12 + 1e-8 * pmax(abs(x), abs(y)))
  }
  if (!agrees(colMeans(loss), cells$mse) ||
      (n > 1L && !agrees(apply(loss, 2L, stats::sd) / sqrt(n), cells$mcse_mse)))
    stop("Individual losses do not reproduce the simulation MSE and MCSE.")

  if (n == 1L) return(NULL)
  set.seed(20261118L, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  bootstrap_means <- matrix(NA_real_, nrow = 1000L, ncol = ncol(loss))
  for (b in seq_len(nrow(bootstrap_means))) {
    draw <- sample.int(n, n, replace = TRUE)
    bootstrap_means[b, ] <- colMeans(loss[draw, , drop = FALSE])
  }
  bootstrap_means
}
percentile_limits <- function(x) {
  apply(x, 2L, stats::quantile, probs = c(.025, .975), names = FALSE, type = 7)
}

design_order <- c("Linear", "Equally spaced", "FF", "Efficient")
estimator_order <- c("AIPW", "AIPW-EXCH", "IPW", "OR")

expected_rows <- function() {
  settings <- expand.grid(cohort = c("patient", "caregiver"), J = 8L:12L,
                          ell = 5L:6L, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  estimates <- merge(settings, expand.grid(design = design_order, estimator = estimator_order,
                         KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE), by = NULL)
  estimates <- subset(estimates, estimator == "AIPW" | J == 11L)
  paired <- merge(settings, data.frame(benchmark = design_order[1:3]), by = NULL)
  list(moments = estimates, paired = paired)
}

align_batch <- function(data, expected, columns, per_job, filename) {
  keys <- names(expected)
  if (!is.data.frame(data) || !all(c(keys, columns) %in% names(data)))
    stop("Incomplete batch columns in ", filename)
  key <- function(x) do.call(paste, c(x[keys], sep = "|"))
  index <- match(key(expected), key(data))
  if (nrow(data) != nrow(expected) || anyNA(index) || anyDuplicated(index))
    stop("Missing or duplicated trial summaries in ", filename)
  values <- data[index, columns, drop = FALSE]
  if (!all(vapply(values, is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(values))) || any(values$n != per_job))
    stop("Invalid counts or moments in ", filename)
  for (column in intersect(c("sum_abs", "sum_sq", "sum_fourth", "sum_diff_sq"), columns)) {
    if (any(values[[column]] < 0)) stop("Negative squared or absolute losses in ", filename)
  }
  values
}

collect_batches <- function(files, per_job) {
  grid <- expected_rows()
  estimate_cols <- c("n", "sum_error", "sum_sq", "sum_abs", "sum_fourth")
  paired_cols <- c("n", "sum_diff", "sum_diff_sq")
  estimate_sum <- NULL
  paired_sum <- NULL
  keys <- c("cohort", "J", "ell", "design", "estimator")
  primary_grid <- grid$moments[grid$moments$estimator == "AIPW", keys, drop = FALSE]
  cells <- do.call(paste, c(primary_grid, sep = "|"))
  losses <- vector("list", length(files))
  signature <- unname(tools::md5sum(c("simulation.R", "utils_design.R",
                                      "utils_estimation.R", "trial_data_mobile.rds")))
  if (anyNA(signature)) stop("Run collection from the folder containing the scripts and data.")
  for (id in seq_along(files)) {
    filename <- files[id]
    if (!file.exists(filename)) stop("Missing batch ", filename)
    batch <- readRDS(filename)
    if (!isTRUE(batch$job_id == id) ||
        !isTRUE(batch$first_rep == 1 + (id - 1) * per_job) ||
        !isTRUE(batch$last_rep == id * per_job))
      stop("Unexpected replication range in ", filename)
    if (length(signature) != 4L || anyNA(signature) || !identical(batch$signature, signature))
      stop("Simulation inputs differ between batches: ", filename)
    m <- batch$loss
    if (!is.matrix(m) || !is.numeric(m) || !identical(rownames(m),
        as.character(seq.int(batch$first_rep, batch$last_rep))) ||
        anyDuplicated(colnames(m)) || !setequal(colnames(m), cells) ||
        any(!is.finite(m)) || any(m < 0))
      stop("Incomplete AIPW squared losses in ", filename)
    losses[[id]] <- m[, cells, drop = FALSE]
    a <- align_batch(batch$moments, grid$moments, estimate_cols, per_job, filename)
    b <- align_batch(batch$paired, grid$paired, paired_cols, per_job, filename)
    estimate_sum <- if (id == 1L) a else estimate_sum + a
    paired_sum <- if (id == 1L) b else paired_sum + b
  }

  mcse_mean <- function(sum_squares, average, n) {
    if (all(n == 1L)) return(rep(NA_real_, length(n)))
    sqrt(pmax(0, sum_squares - n * average^2) / (n * (n - 1)))
  }
  n <- estimate_sum$n
  bias <- estimate_sum$sum_error / n
  mse <- estimate_sum$sum_sq / n
  summary <- data.frame(grid$moments, n, bias, variance = pmax(0, mse - bias^2),
                        mse, mae = estimate_sum$sum_abs / n,
                        mcse_mse = mcse_mean(estimate_sum$sum_fourth, mse, n))
  summary <- summary[order(match(summary$cohort, c("patient", "caregiver")), summary$ell,
                           summary$J, match(summary$design, design_order),
                           match(summary$estimator, estimator_order)), ]

  is_primary <- summary$estimator == "AIPW"
  means <- bootstrap_mse(summary, do.call(rbind, losses), keys, is_primary, length(files) * per_job)
  summary$mse_boot_lower95 <- NA_real_
  summary$mse_boot_upper95 <- NA_real_
  if (!is.null(means)) {
    limits <- percentile_limits(means)
    summary$mse_boot_lower95[is_primary] <- limits[1L, ]
    summary$mse_boot_upper95[is_primary] <- limits[2L, ]
  }

  # a positive paired difference favors the efficient design
  n <- paired_sum$n
  difference <- paired_sum$sum_diff / n
  paired <- data.frame(grid$paired, n, difference,
                       paired_mcse = mcse_mean(paired_sum$sum_diff_sq, difference, n))
  primary <- subset(summary, estimator == "AIPW")
  mse_key <- function(cohort, J, ell, design) paste(cohort, J, ell, design, sep = "|")
  primary_key <- with(primary, mse_key(cohort, J, ell, design))
  bm <- with(paired, match(mse_key(cohort, J, ell, benchmark), primary_key))
  ef <- with(paired, match(mse_key(cohort, J, ell, "Efficient"), primary_key))
  benchmark_mse <- primary$mse[bm]
  efficient_mse <- primary$mse[ef]
  if (anyNA(bm) || anyNA(ef) ||
      any(abs(difference - (benchmark_mse - efficient_mse)) >
          1e-10 * pmax(1, benchmark_mse, efficient_mse)))
    stop("Paired comparisons disagree with the marginal AIPW MSEs.")
  paired$benchmark_mse <- benchmark_mse
  paired$efficient_mse <- efficient_mse
  paired$lower_95 <- NA_real_
  paired$upper_95 <- NA_real_
  if (!is.null(means)) {
    limits <- percentile_limits(means[, bm, drop = FALSE] - means[, ef, drop = FALSE])
    paired$lower_95 <- limits[1L, ]
    paired$upper_95 <- limits[2L, ]
  }
  paired$percent_mse_reduction <- ifelse(benchmark_mse > 0,
                                         100 * difference / benchmark_mse, NA_real_)
  paired <- paired[order(match(paired$cohort, c("patient", "caregiver")), paired$ell,
                         paired$J, match(paired$benchmark, design_order)), ]
  list(summary = summary, paired = paired)
}

publish_text <- function(filename, write_to_file) {
  temporary <- tempfile(pattern = ".collect-", tmpdir = dirname(filename))
  on.exit(unlink(temporary), add = TRUE)
  write_to_file(temporary)
  if (!file.rename(temporary, filename)) stop("Could not publish ", filename)
}

write_mobile_table <- function(data, filename) {
  design_tex <- c("linear", "equal", "ff", "efficient")
  labels <- c("AIPW-RI-AR(1)", "AIPW-EXCH", "IPW", "OR")
  fields <- c("bias", "variance", "mse", "mae")
  cohort <- unique(data$cohort)
  ell <- unique(data$ell)
  J <- unique(data$J)
  n <- unique(data$n)
  stopifnot(length(J) == 1L, length(ell) == 1L, length(cohort) == 1L, length(n) == 1L,
            nrow(data) == length(design_order) * length(estimator_order))
  caption <- sprintf(paste0("Results over $%s$ synthetic experiments in the %s cohort ",
    "when $I=40$, $J=%d$, $\\ell=%d$, and $\\tau^{\\mathrm{gte}}=\\tau_{%d}^{\\mathrm{cte}}=2$. ",
    "AIPW-RI-AR(1) uses a participant random intercept and AR(1) residuals. ",
    "AIPW-EXCH uses exchangeable working correlation. Both use one conjugate ",
    "gradient step for the projection adjustment when supported. Bold entries indicate the smallest ",
    "variance, mean squared error, or mean absolute error across designs for each estimator."),
    format(n, big.mark = "{,}", scientific = FALSE), cohort, J, ell, ell)
  estimate <- "\\widehat{\\tau}^{\\mathrm{GTE}}"
  truth <- "\\tau^{\\mathrm{GTE}}"
  header <- paste(c("Design", "Estimator", sprintf("$\\mathbb{E}[%s-%s]$", estimate, truth),
    sprintf("$\\operatorname{Var}(%s)$", estimate), sprintf("$\\mathbb{E}[(%s-%s)^2]$", estimate, truth),
    sprintf("$\\mathbb{E}[|%s-%s|]$", estimate, truth)), collapse = " & ")
  rows <- character()
  for (i in seq_along(design_order)) {
    for (k in seq_along(estimator_order)) {
      same_estimator <- data[data$estimator == estimator_order[k], , drop = FALSE]
      row <- same_estimator[same_estimator$design == design_order[i], , drop = FALSE]
      if (nrow(row) != 1L) stop("A baseline design and estimator is missing.")
      cells <- vapply(fields, function(field) {
        x <- row[[field]]
        number <- sprintf("%.4f", x)
        if (field != "bias" && x == min(same_estimator[[field]])) number <- paste0("\\bm{", number, "}")
        paste0("$", number, "$")
      }, character(1))
      design_label <- sprintf("$\\mathbf{Z}_{\\mathrm{%s}}$", design_tex[i])
      rows <- c(rows, paste0(paste(c(design_label, labels[k], cells), collapse = " & "), " \\\\"))
    }
    if (i < length(design_order)) rows <- c(rows, "\\midrule")
  }
  lines <- c("% Requires booktabs, bm, amsmath, and amssymb.",
    "\\begin{table}[t]", "\\centering", paste0("\\caption{", caption, "}"),
    sprintf("\\label{tab:mobile_%s_ell_%d}", cohort, ell), "\\small",
    "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{llcccc}", "\\toprule",
    paste0(header, " \\\\"), "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  publish_text(filename, function(path) writeLines(lines, path))
}

collect_mobile <- function(run_dir, n_jobs = 50L, per_job = 40L, figure_dir = "Revision_Figures") {
  if (any(!is.finite(c(n_jobs, per_job))) || n_jobs < 1L || per_job < 1L ||
      n_jobs != floor(n_jobs) || per_job != floor(per_job))
    stop("Collection requires positive integer batch settings.")
  if (!dir.exists(run_dir)) stop("Result folder does not exist: ", run_dir)
  work_dir <- file.path(run_dir, ".work")
  files <- file.path(work_dir, sprintf("batch_%02d.rds", seq_len(n_jobs)))
  summary_file <- file.path(run_dir, "summary.csv")
  paired_file <- file.path(run_dir, "paired_mse.csv")
  results <- collect_batches(files, per_job)
  data <- results$summary
  figure <- plot_empirical(data, figure_dir)
  for (cohort in c("patient", "caregiver")) for (ell in 5L:6L) {
    base <- data[data$cohort == cohort & data$J == 11L & data$ell == ell, , drop = FALSE]
    write_mobile_table(base, file.path(run_dir, sprintf("base_%s_ell_%d.tex", cohort, ell)))
  }
  publish_text(paired_file,
    function(path) utils::write.csv(results$paired, path, row.names = FALSE, na = ""))
  publish_text(summary_file,
    function(path) utils::write.csv(data, path, row.names = FALSE, na = ""))
  message("Saved ", figure, " and the tables and summaries in ", run_dir)
  invisible(data)
}

if (sys.nframe() == 0L) {
  run_dir <- Sys.getenv("MOBILE_RESULTS_DIR", "results")
  n_jobs <- as.integer(Sys.getenv("MOBILE_JOBS", "50"))
  per_job <- as.integer(Sys.getenv("MOBILE_PER_JOB", "40"))
  collect_mobile(run_dir, n_jobs, per_job, Sys.getenv("MOBILE_FIGURE_DIR", "Revision_Figures"))
}
