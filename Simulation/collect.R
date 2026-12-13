if (!requireNamespace("ggplot2", quietly = TRUE) ||
    !requireNamespace("RColorBrewer", quietly = TRUE))
  stop("Collection requires ggplot2 and RColorBrewer. Run the supplied shell script.")
library(ggplot2)

# resample the same replications across designs and targets to preserve pairing
attach_bootstrap_intervals <- function(summary, loss, keys, primary, n) {
  required <- c(keys, "mse", "mcse_mse")
  if (!all(required %in% names(summary)) || !is.logical(primary) ||
      length(primary) != nrow(summary) || anyNA(primary) || !any(primary))
    stop("Missing plotted estimator or columns in the simulation summary.")
  if (!is.matrix(loss) || !is.numeric(loss) || n < 2L || nrow(loss) != n ||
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
      !agrees(apply(loss, 2L, stats::sd) / sqrt(n), cells$mcse_mse))
    stop("Individual losses do not reproduce the simulation MSE and MCSE.")

  set.seed(20261118L, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  bootstrap_means <- matrix(NA_real_, nrow = 1000L, ncol = ncol(loss))
  for (b in seq_len(nrow(bootstrap_means))) {
    draw <- sample.int(n, n, replace = TRUE)
    bootstrap_means[b, ] <- colMeans(loss[draw, , drop = FALSE])
  }
  endpoints <- apply(bootstrap_means, 2L, stats::quantile,
                     probs = c(.025, .975), names = FALSE, type = 7)
  summary$mse_boot_lower95 <- NA_real_
  summary$mse_boot_upper95 <- NA_real_
  summary$mse_boot_lower95[primary] <- endpoints[1L, ]
  summary$mse_boot_upper95[primary] <- endpoints[2L, ]
  summary
}

collect_moments <- function(work_dir, plan) {
  config <- plan$configs
  methods <- c("AIPW-AR(1)", "AIPW-EXCH", "IPW", "OR")
  expected <- expand.grid(config_id = config$config_id, estimator = methods,
                          target = "GTE", stringsAsFactors = FALSE)
  multi <- unique(plan$reports$config_id[plan$reports$study == "Target estimand"])
  more <- expand.grid(config_id = multi, estimator = methods, target = c("CTE0", "Joint"),
                      stringsAsFactors = FALSE)
  expected <- rbind(expected, more)
  keys <- c("config_id", "estimator", "target")
  totals <- c("n", "sum_error", "sum_abs", "sum_sq", "sum_fourth")
  row_key <- function(a) do.call(paste, c(a[keys], sep = "|"))
  required_keys <- row_key(expected)
  plan_md5 <- unname(tools::md5sum(file.path(work_dir, "plan.rds")))
  batch_keys <- NULL
  sum_table <- NULL
  primary_ids <- row_key(expected[expected$estimator == "AIPW-AR(1)", ])
  loss_batches <- vector("list", plan$n_jobs)
  period_ids <- plan$reports$config_id[plan$reports$study == "Number of periods"]
  periods <- sort(unique(config$J[config$config_id %in% period_ids]))
  if (length(periods) < 2L || any(diff(periods) != 1L)) stop("Invalid adjacent-J grid.")
  changes <- data.frame(J_from = head(periods, -1L), J_to = tail(periods, -1L),
                        n = 0, sum_difference = 0, sum_difference_sq = 0)
  change_totals <- c("n", "sum_difference", "sum_difference_sq")
  for (id in seq_len(plan$n_jobs)) {
    file <- file.path(work_dir, sprintf("batch_%02d.rds", id))
    if (!file.exists(file)) stop("Missing simulation batch: ", file)
    batch <- readRDS(file)
    if (!identical(as.integer(batch$job_id), as.integer(id)) ||
        !identical(batch$plan_md5, plan_md5)) stop("Wrong job or design plan in ", file)
    loss <- batch$loss
    replications <- (id - 1L) * plan$per_job + seq_len(plan$per_job)
    if (!is.matrix(loss) || !is.numeric(loss) || any(!is.finite(loss)) || any(loss < 0) ||
        !identical(rownames(loss), as.character(replications)) ||
        anyDuplicated(colnames(loss)) || !setequal(colnames(loss), primary_ids))
      stop("Invalid AIPW replication losses in ", file)
    loss_batches[[id]] <- loss[, primary_ids, drop = FALSE]

    # compare adjacent period counts within the same replication
    delta <- batch$period_changes
    if (!is.data.frame(delta) || !all(names(changes) %in% names(delta)) ||
        nrow(delta) != nrow(changes) || anyDuplicated(delta$J_from))
      stop("Missing or duplicated adjacent-J comparisons in ", file)
    delta <- delta[match(changes$J_from, delta$J_from), names(changes), drop = FALSE]
    if (any(!is.finite(as.matrix(delta))) || any(delta$J_to != changes$J_to) ||
        any(delta$n != plan$per_job) || any(delta$sum_difference_sq < 0))
      stop("Invalid adjacent-J comparisons in ", file)
    changes[change_totals] <- changes[change_totals] + delta[change_totals]
    a <- batch$moments
    if (!all(c(keys, totals) %in% names(a))) stop("Incomplete batch schema in ", file)
    active <- a$target != "Joint"
    if (anyNA(a[keys]) || any(!is.finite(as.matrix(a[c("n", "sum_sq", "sum_fourth")]))) ||
        any(!is.finite(as.matrix(a[active, c("sum_error", "sum_abs")]))) ||
        any(a$n != plan$per_job) || any(a$sum_sq < 0 | a$sum_fourth < 0) ||
        any(a$sum_abs[active] < 0)) stop("Invalid batch moments in ", file)
    # signed and absolute errors apply only to individual targets
    a$sum_error[!active] <- a$sum_abs[!active] <- 0
    current_keys <- row_key(a)
    if (anyDuplicated(current_keys) || !setequal(required_keys, current_keys) ||
        any(!a$config_id %in% config$config_id) || any(!a$estimator %in% methods) ||
        any(!a$target %in% c("GTE", "CTE0", "Joint")))
      stop("Unexpected design, estimator, or target in ", file)
    if (is.null(sum_table)) {
      batch_keys <- current_keys
      sum_table <- a[, c(keys, totals)]
    } else {
      if (!setequal(current_keys, batch_keys)) stop("Inconsistent estimands in ", file)
      index <- match(batch_keys, current_keys)
      sum_table[totals] <- sum_table[totals] + a[index, totals]
    }
  }
  n <- sum_table$n
  bias <- sum_table$sum_error / n
  mse <- sum_table$sum_sq / n
  # the joint loss averages the two squared errors within each replication
  variance <- pmax(0, mse - bias^2)
  mcse <- ifelse(n > 1, sqrt(pmax(0, sum_table$sum_fourth - n * mse^2) / ((n - 1) * n)), NA_real_)
  a <- data.frame(sum_table[keys], bias = bias, variance = variance, mse = mse,
                  mae = sum_table$sum_abs / n, mcse_mse = mcse)
  a[a$target == "Joint", c("bias", "variance", "mae")] <- NA_real_
  summary <- merge(config, a, by = "config_id", sort = FALSE)

  summary <- attach_bootstrap_intervals(summary, do.call(rbind, loss_batches), keys,
                                        summary$estimator == "AIPW-AR(1)",
                                        plan$n_jobs * plan$per_job)

  n <- changes$n
  difference <- changes$sum_difference / n
  paired_mcse <- ifelse(n > 1L,
    sqrt(pmax(0, changes$sum_difference_sq - n * difference^2) / (n * (n - 1L))), NA_real_)
  correct <- summary[summary$config_id %in% period_ids & summary$design == "Efficient" &
    summary$target == "GTE" & summary$estimator == "AIPW-AR(1)" &
    !is.na(summary$plan_rho) & summary$plan_rho == summary$rho & summary$plan_ell == summary$ell, ]
  if (nrow(correct) != length(periods) || !setequal(correct$J, periods))
    stop("Expected one correctly planned AIPW-AR(1) result per J.")
  mse_change <- diff(correct$mse[match(periods, correct$J)])
  if (!isTRUE(all.equal(difference, mse_change, tolerance = 1e-10, check.attributes = FALSE)))
    stop("Paired adjacent-J changes disagree with the correctly planned GTE MSEs.")
  adjacent <- data.frame(I = plan$I, J_from = changes$J_from, J_to = changes$J_to,
                         difference = difference, paired_mcse = paired_mcse)
  list(summary = summary, adjacent = adjacent)
}

write_paper_table <- function(a, plan, filename) {
  designs <- c("Linear", "Equally spaced", "FF", "Efficient")
  design_tex <- c("linear", "equal", "ff", "efficient")
  methods <- c("AIPW-AR(1)", "AIPW-EXCH", "IPW", "OR")
  fields <- c("bias", "variance", "mse", "mae")
  number <- function(x, best) {
    value <- sprintf("%.4f", x)
    if (best) paste0("$\\bm{", value, "}$") else paste0("$", value, "$")
  }
  rows <- character()
  for (k in seq_along(designs)) {
    b <- a[a$design == designs[k], ]
    if (nrow(b) != length(methods) || !setequal(b$estimator, methods)) stop("Incomplete baseline table.")
    for (method in methods) {
      row <- b[b$estimator == method, ]
      candidates <- a[a$estimator == method, ]
      cells <- vapply(fields, function(field) {
        x <- row[[field]]
        if (!is.finite(x)) return("--")
        best <- field != "bias" && x == min(candidates[[field]], na.rm = TRUE)
        number(x, best)
      }, character(1L))
      design_label <- paste0("\\mathbf{Z}_{\\mathrm{", design_tex[k], "}}")
      if (designs[k] == "Efficient") {
        design_label <- paste0(design_label,
          sprintf("^{\\ell=%d,\\,\\rho=%g}", row$plan_ell, row$plan_rho))
      }
      rows <- c(rows, paste0(paste(c(paste0("$", design_label, "$"), method, cells),
                                  collapse = " & "), " \\\\"))
    }
    if (k < length(designs)) rows <- c(rows, "\\midrule")
  }
  tau <- "\\widehat{\\tau}^{\\mathrm{GTE}}"
  truth <- "\\tau^{\\mathrm{GTE}}"
  header <- paste(c("Design", "Estimator", sprintf("$\\mathbb{E}[%s-%s]$", tau, truth),
      sprintf("$\\operatorname{Var}(%s)$", tau), sprintf("$\\mathbb{E}[(%s-%s)^2]$", tau, truth),
      sprintf("$\\mathbb{E}[|%s-%s|]$", tau, truth)), collapse = " & ")
  caption <- sprintf(paste0("Results over $%s$ simulations when $I=%d$, $J=%d$, ",
    "$\\ell=%d$, $\\rho=%g$, $\\sigma_1^2=0$, and $\\tau^{\\mathrm{gte}}=\\tau_{%d}^{\\mathrm{cte}}=2$. ",
    "AIPW-AR(1) and AIPW-EXCH use AR(1) and exchangeable working correlation, respectively. ",
    "With two or more supported restrictions, AIPW uses the full projection if their sample ",
    "covariance matrix is positive definite and its estimated reciprocal condition number ",
    "exceeds the square root of machine epsilon. Otherwise it uses one conjugate gradient step. ",
    "With one supported restriction, AIPW uses the scalar projection when its sample variance ",
    "is positive. With zero variance or no supported restrictions, the adjustment is zero. ",
    "Bold entries indicate the smallest ",
    "variance, mean squared error, or mean absolute error across designs for each estimator."),
    format(plan$n_jobs * plan$per_job, big.mark = "{,}", scientific = FALSE), plan$I,
    unique(a$J), unique(a$ell), unique(a$rho), unique(a$ell))
  writeLines(c("% Requires booktabs, bm, amsmath, and amssymb.", "\\begin{table}[t]", "\\centering",
    paste0("\\caption{", caption, "}"), sprintf("\\label{tab:sim_base_gte_I%d}", plan$I), "\\small",
    "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{llcccc}", "\\toprule",
    paste0(header, " \\\\"), "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}"),
    filename)
}

FIGURE_WIDTH <- 6
WIDE_FIGURE_WIDTH <- 7
PANEL_HEIGHT <- 4
AXIS_TEXT_SIZE <- 18
DESIGN_TEXT_SIZE <- 18
AXIS_TITLE_SIZE <- 18
TITLE_TEXT_SIZE <- 20
LEGEND_TEXT_SIZE <- 20

palette <- rev(RColorBrewer::brewer.pal(6, "Set3"))
design_colors <- c(Linear = palette[1L], "Equally spaced" = palette[3L],
                   FF = palette[2L], Efficient = palette[4L])
benchmark_labels <- c(Linear = "bold(Z)[linear]", "Equally spaced" = "bold(Z)[equal]",
                      FF = "bold(Z)[ff]")
method_labels <- c(OR = "OR", IPW = "IPW", AIPW = "AIPW: AR(1)", AIPW_EX = "AIPW: EX")


# draw the script ell as an outline because the pdf font lacks the glyph
parse_display <- function(x) parse(text = gsub("\u2113", "l", x, fixed = TRUE))
label_display <- function(labels, multi_line = TRUE) {
  labels[] <- lapply(labels, function(x) gsub("\u2113", "l", x, fixed = TRUE))
  label_parsed(labels, multi_line = multi_line)
}
class(label_display) <- "labeller"
ell_outline <- local({
  controls <- matrix(c(
    240, 262, 297, 323, 329, 361, 352, 398,
    352, 398, 392, 462, 416, 532, 416, 585,
    416, 585, 416, 636, 390, 669, 349, 669,
    349, 669, 265, 669, 205, 541, 150, 253,
    150, 253, 118, 215, 111, 208, 95, 193,
    95, 193, 82, 180, 77, 173, 77, 166,
    77, 166, 77, 157, 85, 146, 91, 146,
    91, 146, 97, 146, 122, 166, 143, 189,
    143, 189, 137, 123, 136, 101, 136, 77,
    136, 77, 136, 15, 161, -18, 208, -18,
    208, -18, 239, -18, 266, 1, 290, 38,
    290, 38, 302, 59, 310, 79, 310, 92,
    310, 92, 310, 102, 304, 108, 296, 108,
    296, 108, 287, 108, 282, 103, 276, 89,
    276, 89, 257, 50, 245, 37, 229, 37,
    229, 37, 218, 37, 212, 46, 212, 62,
    212, 62, 212, 87, 224, 173, 240, 262,
    249, 320, 287, 550, 311, 621, 350, 621,
    350, 621, 364, 621, 374, 606, 374, 586,
    374, 586, 374, 559, 363, 513, 348, 474,
    348, 474, 326, 418, 297, 373, 249, 320), ncol = 8L, byrow = TRUE) / 1000
  t <- seq(0, 1, length.out = 9L)
  weights <- cbind((1-t)^3, 3*t*(1-t)^2, 3*t^2*(1-t), t^3)
  xy <- do.call(rbind, lapply(seq_len(nrow(controls)), function(k)
    weights %*% matrix(controls[k, ], ncol = 2L, byrow = TRUE)))
  list(x = xy[, 1L], y = xy[, 2L], id = rep(c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2), each = length(t)))
})
makeContent.ell_label <- function(x) {
  fs <- if (is.null(x$gp$fontsize)) 20 else x$gp$fontsize
  superscript <- is.call(x$label) && identical(x$label[[1L]], as.name("^"))
  if (superscript) {
    base <- grid::textGrob(x$label[[2L]], x = 0, y = 0,
      just = c("left", "bottom"), gp = x$gp)
    nucleus <- grid::textGrob(expression(bold(Z)), gp = x$gp)
    script_x <- grid::grobWidth(nucleus)
    script_fs <- .7 * fs
    script_gp <- x$gp
    script_gp$fontsize <- script_fs
    exponent <- x$label[[3L]]
    if (is.call(exponent) && identical(exponent[[1L]], as.name("{")))
      exponent <- exponent[[2L]]
    suffix <- paste0(" = ", as.character(exponent[[3L]]))
    after <- grid::textGrob(suffix,
      x = script_x + grid::unit(.47 * script_fs, "points"),
      y = grid::unit(.59 * fs, "points"), just = c("left", "bottom"), gp = script_gp)
    outline <- grid::pathGrob(
      x = script_x + grid::unit(ell_outline$x * script_fs, "points"),
      y = grid::unit(.59 * fs + (ell_outline$y + .1) * script_fs, "points"),
      id = ell_outline$id, rule = "winding", gp = grid::gpar(fill = "black", col = NA))
    width <- grid::unit.pmax(grid::grobWidth(base),
      script_x + grid::unit(.47 * script_fs, "points") + grid::grobWidth(after))
    height <- grid::unit(1.12 * fs, "points")
    content <- grid::gTree(children = grid::gList(base, outline, after),
      vp = grid::viewport(x = x$x, y = x$y, width = width, height = height,
        just = c(x$hjust, x$vjust), angle = x$rot))
    return(grid::setChildren(x, grid::gList(content)))
  }
  stacked <- is.call(x$label) && identical(x$label[[1L]], as.name("atop"))
  titled <- is.call(x$label) && identical(x$label[[1L]], as.name("paste"))
  bottom <- if (stacked || titled) x$label[[3L]] else x$label
  prefix <- if (titled) as.character(x$label[[2L]]) else ""
  suffix <- paste0(" = ", as.character(bottom[[3L]]))
  before <- grid::textGrob(prefix, x = 0, y = grid::unit(.43 * fs, "points"),
    just = c("left", "centre"), gp = x$gp)
  before_width <- grid::grobWidth(before)
  after <- grid::textGrob(suffix,
    x = before_width + grid::unit(.47 * fs, "points"),
    y = grid::unit(.43 * fs, "points"), just = c("left", "centre"), gp = x$gp)
  line_width <- before_width + grid::unit(.47 * fs, "points") + grid::grobWidth(after)
  outline <- grid::pathGrob(x = before_width + grid::unit(ell_outline$x * fs, "points"),
    y = grid::unit((ell_outline$y + .1) * fs, "points"), id = ell_outline$id,
    rule = "winding", gp = grid::gpar(fill = "black", col = NA))
  line <- grid::gTree(children = grid::gList(before, outline, after),
    vp = grid::viewport(x = .5, y = if (stacked) .25 else .5,
      width = line_width, height = grid::unit(fs, "points")))
  width <- line_width
  children <- grid::gList(line)
  if (stacked) {
    top <- grid::textGrob(x$label[[2L]], y = .75, gp = x$gp)
    width <- grid::unit.pmax(width, grid::grobWidth(top))
    children <- grid::gList(top, line)
  }
  content <- grid::gTree(children = children, vp = grid::viewport(
    x = x$x, y = x$y, width = width,
    height = grid::unit(fs * if (stacked) 1.8 else 1, "points"),
    just = c(x$hjust, x$vjust), angle = x$rot))
  grid::setChildren(x, grid::gList(content))
}
replace_ell_grobs <- function(grob) {
  if (inherits(grob, "text")) {
    labels <- if (is.call(grob$label)) list(grob$label) else as.list(grob$label)
    selected <- vapply(labels, function(x)
      grepl('plain\\("l"\\)', paste(deparse(x), collapse = "")), logical(1))
    if (any(selected)) {
      children <- lapply(seq_along(labels), function(k) {
        a <- grob
        a$label <- if (is.expression(grob$label)) as.expression(labels[k]) else labels[[k]]
        a$x <- grob$x[(k - 1L) %% length(grob$x) + 1L]
        a$y <- grob$y[(k - 1L) %% length(grob$y) + 1L]
        if (length(a$hjust) > 1L) a$hjust <- a$hjust[k]
        if (length(a$vjust) > 1L) a$vjust <- a$vjust[k]
        a$check.overlap <- FALSE
        a$name <- paste0(grob$name, ".", k)
        if (!selected[k]) return(a)
        grid::gTree(label = labels[[k]], x = a$x, y = a$y, rot = a$rot,
          hjust = if (is.null(a$hjust)) .5 else a$hjust,
          vjust = if (is.null(a$vjust)) .5 else a$vjust,
          gp = a$gp, cl = "ell_label")
      })
      return(grid::gTree(children = do.call(grid::gList, children), vp = grob$vp))
    }
  }
  if (!is.null(grob$grobs)) grob$grobs <- lapply(grob$grobs, replace_ell_grobs)
  if (!is.null(grob$children)) grob$children <- do.call(grid::gList,
    lapply(grob$children, replace_ell_grobs))
  grob
}

prepare_plot <- function(a, study) {
  if (!nrow(a)) stop("No results for study: ", study)
  efficient <- !is.na(a$plan_rho)
  if (any(!efficient & !a$design %in% names(benchmark_labels)))
    stop("Unexpected benchmark design.")
  a$design_key <- a$design
  a$pattern <- "none"
  a$fill_color <- unname(design_colors[a$design])
  labels <- benchmark_labels
  if (study %in% c("Base", "Number of periods")) {
    a$design_key[efficient] <- "Efficient"
    labels <- c(labels, Efficient = "bold(Z)[efficient]")
  } else if (study == "Duration") {
    a$design_key[efficient] <- paste0("Eff_", a$plan_ell[efficient])
    for (ell in sort(unique(a$plan_ell[efficient])))
      labels[paste0("Eff_", ell)] <- sprintf("bold(Z)[efficient]^{plain('%s')==%d}", "\u2113", ell)
    a$pattern[efficient & a$plan_ell != a$ell] <- "stripe"
  } else if (study == "Within-unit correlation") {
    a$design_key[efficient] <- paste0("Eff_", a$plan_rho[efficient])
    for (rho in sort(unique(a$plan_rho[efficient])))
      labels[paste0("Eff_", rho)] <- sprintf("bold(Z)[efficient]^{rho==%g}", rho)
    a$pattern[efficient & abs(a$plan_rho - a$rho) > 1e-10] <- "stripe"
  } else if (study == "Target estimand") {
    a$design_key[efficient] <- paste0("Eff_", a$objective[efficient])
    labels <- c(labels, Eff_CTE0 = "bold(Z)[efficient]^{tau[0]^{plain(CTE)}}",
                Eff_GTE = "bold(Z)[efficient]^{tau^{plain(GTE)}}",
                Eff_joint = "bold(Z)[efficient]^{tau[0]^{plain(CTE)} + tau^{plain(GTE)}}")
    objective <- c(CTE0 = "CTE0", GTE = "GTE", Joint = "joint")
    a$pattern[efficient & a$objective != unname(objective[a$estimand])] <- "stripe"
  } else stop("Unknown study: ", study)
  a$fill_color[efficient] <- design_colors[["Efficient"]]
  a$fill_color[a$pattern == "stripe"] <- "white"
  a$design_key <- factor(a$design_key, levels = names(labels))
  a$method <- factor(a$method, levels = names(method_labels)[names(method_labels) %in% a$method])
  if (study == "Within-unit correlation") {
    a$scenario <- sprintf("rho==%g", a$rho)
  } else if (study == "Duration") {
    a$scenario <- sprintf("plain('%s')==%d", "\u2113", a$ell)
  } else if (study == "Target estimand") {
    panels <- c(CTE0 = "tau[0]^{plain(CTE)}", GTE = "tau^{plain(GTE)}",
                Joint = "paste('(',tau[0]^{plain(CTE)},', ',tau^{plain(GTE)},')')")
    a$scenario <- unname(panels[a$estimand])
  } else a$scenario <- "tau^{plain(GTE)}"
  if (anyNA(a$design_key) || anyNA(a$scenario) || anyNA(a$fill_color) || anyNA(a$method))
    stop("Unrecognized plot labels.")
  if (anyDuplicated(a[c("design_key", "method", "scenario", "J")]))
    stop("Repeated results for a plotted design, estimator, and setting.")
  list(data = a, labels = labels)
}

theme_paper <- function(lines = FALSE, multiple_targets = FALSE) {
  theme_bw(base_family = "serif") + theme(
    aspect.ratio = NULL,
    panel.grid.minor = element_blank(),
    panel.grid.major = if (lines) element_line(linewidth = .3, colour = "gray90") else
      element_line(linewidth = .5, colour = "grey92"),
    panel.grid.major.x = if (lines) element_line(linewidth = .3, colour = "gray90") else element_blank(),
    axis.text = element_text(size = AXIS_TEXT_SIZE, colour = "black"),
    axis.text.x = element_text(size = if (lines) AXIS_TEXT_SIZE else DESIGN_TEXT_SIZE,
                              angle = 0, hjust = .5, vjust = if (lines) 1 else .5),
    axis.title = element_text(size = AXIS_TITLE_SIZE),
    plot.title = element_text(size = TITLE_TEXT_SIZE, hjust = .5, family = "serif"),
    strip.text = element_text(size = AXIS_TEXT_SIZE),
    plot.margin = if (lines) margin(20, 5, 5, 5, unit = "pt") else
      margin(10, 10, 10, if (multiple_targets) 18 else 10),
    legend.position = if (lines) "right" else "none",
    legend.title = element_blank(),
    legend.text = element_text(size = LEGEND_TEXT_SIZE, hjust = 0))
}

# titles give the true setting and design labels give the planning setting
plot_title <- function(a, study) {
  if (study == "Duration")
    return(parse_display(sprintf("paste('True Model: ', plain('%s')==%d)", "\u2113", unique(a$ell))))
  if (study == "Within-unit correlation")
    return(bquote("True Model:" ~ rho == .(unique(a$rho))))
  if (study == "Target estimand" && unique(a$estimand) == "CTE0")
    return(expression("Estimand:" ~ tau[0]^{plain(CTE)}))
  if (study == "Target estimand" && unique(a$estimand) == "Joint")
    return(expression("Estimands:" ~ tau[0]^{plain(CTE)} ~ "and" ~ tau^{plain(GTE)}))
  expression("Estimand:" ~ tau^{plain(GTE)})
}
mse_label <- function(a, study) {
  if (study != "Target estimand") return("MSE")
  if (unique(a$estimand) == "CTE0")
    return(expression("MSE for" ~ tau[0]^{plain(CTE)}))
  if (unique(a$estimand) == "Joint")
    return(expression("MSE for" ~ tau[0]^{plain(CTE)} ~ "and" ~ tau^{plain(GTE)}))
  expression("MSE for" ~ tau^{plain(GTE)})
}

mse_limit <- function(a) {
  upper <- c(a$mse, a$mse_boot_upper95)
  upper <- upper[is.finite(upper)]
  maximum <- if (length(upper)) max(upper) else 1
  if (maximum <= 0) maximum <- 1
  1.08 * maximum
}
# expand the reference axis only when an interval falls outside it
display_axis <- function(a, reference_ticks) {
  interval <- c(a$mse, a$mse_boot_lower95, a$mse_boot_upper95)
  bounds <- range(interval[is.finite(interval)])
  original <- range(reference_ticks)
  if (bounds[1L] >= original[1L] && bounds[2L] <= original[2L])
    return(list(limits = original, ticks = reference_ticks))
  extent <- range(c(original, bounds))
  pad <- .025 * diff(extent)
  if (bounds[1L] < original[1L]) extent[1L] <- max(0, extent[1L] - pad)
  if (bounds[2L] > original[2L]) extent[2L] <- extent[2L] + pad
  steps <- 10^floor(log10(diff(extent) / 4)) * c(1, 2, 2.5, 5, 10)
  tick_sets <- lapply(steps, function(step)
    step * seq(floor(extent[1L] / step), ceiling(extent[2L] / step)))
  ticks <- tick_sets[[which.min(abs(lengths(tick_sets) - 4.5))]]
  list(limits = range(ticks), ticks = ticks)
}

mse_scale <- function(a, study = NULL) {
  if (identical(study, "Within-unit correlation"))
    return(scale_y_continuous(breaks = display_axis(a, seq(0, .04, by = .01))$ticks,
                             expand = expansion(mult = c(0, 0))))
  scale_y_continuous(limits = c(0, mse_limit(a)),
                    expand = expansion(mult = c(0, 0)), n.breaks = 5)
}

stripe_segments <- function(a, scale_data) {
  striped <- a[a$pattern == "stripe" & is.finite(a$mse) & a$mse > 0, ]
  output <- data.frame(method = a$method[FALSE], scenario = character(),
                       x = numeric(), y = numeric(), xend = numeric(), yend = numeric())
  slope <- 2 * mse_limit(scale_data) / (nlevels(a$design_key) + .2)
  step <- .24 * slope
  for (i in seq_len(nrow(striped))) {
    height <- striped$mse[i]
    intercept <- seq(floor(-.7 * slope / step), ceiling(height / step)) * step
    left <- pmax(0, -intercept / slope)
    right <- pmin(.7, (height - intercept) / slope)
    keep <- right > left
    origin <- striped$plot_x[i] - .35
    output <- rbind(output, data.frame(method = striped$method[i], scenario = striped$scenario[i],
      x = origin + left[keep], y = pmax(0, slope * left[keep] + intercept[keep]),
      xend = origin + right[keep], yend = pmin(height, slope * right[keep] + intercept[keep])))
  }
  output
}

bar_plot <- function(a, labels, scale_data, study) {
  positions <- seq_along(labels)
  names(positions) <- names(labels)
  a$plot_x <- unname(positions[as.character(a$design_key)])
  reference <- a[is.finite(a$mse), ]
  reference <- if (nrow(reference)) aggregate(mse ~ method + scenario, reference, min) else
    data.frame(method = factor(), scenario = character(), mse = numeric())
  p <- ggplot(a, aes(x = plot_x, y = mse)) +
    geom_col(aes(fill = fill_color), colour = "black", width = .7, linewidth = .3, na.rm = TRUE) +
    geom_segment(data = stripe_segments(a, scale_data),
      aes(x = x, y = y, xend = xend, yend = yend),
      inherit.aes = FALSE, colour = "black", linewidth = .2) +
    geom_errorbar(aes(ymin = mse_boot_lower95, ymax = mse_boot_upper95), width = .2, linewidth = .4, na.rm = TRUE) +
    geom_hline(data = reference, aes(yintercept = mse), linetype = "dashed", linewidth = .5) +
    scale_fill_identity() +
    scale_x_continuous(breaks = unname(positions),
      labels = parse_display(unname(labels)),
      limits = range(positions) + c(-.6, .6), expand = expansion(mult = c(0, 0))) +
    mse_scale(scale_data, study) +
    labs(x = NULL, y = mse_label(a, study), title = plot_title(a, study)) +
    theme_paper(multiple_targets = study == "Target estimand")
  if (study == "Within-unit correlation")
    p <- p + coord_cartesian(ylim = display_axis(scale_data, seq(0, .04, by = .01))$limits, expand = FALSE)
  if (nlevels(a$method) > 1L)
    p + facet_grid(method ~ ., labeller = labeller(method = as_labeller(method_labels)))
  else p
}

draw_key_line_point <- function(data, params, size) {
  data$size <- 2
  data$shape <- 19
  data$stroke <- .2
  grid::grobTree(ggplot2::draw_key_path(data, params, size),
                 ggplot2::draw_key_point(data, params, size))
}

period_plot <- function(a, labels, scale_data) {
  colors <- design_colors[levels(a$design_key)]
  axis <- display_axis(scale_data, seq(.01, .025, by = .005))
  p <- ggplot(a, aes(x = J, y = mse, colour = design_key, fill = design_key, group = design_key)) +
    geom_ribbon(aes(ymin = mse_boot_lower95, ymax = mse_boot_upper95),
                alpha = .2, colour = NA, na.rm = TRUE, show.legend = FALSE) +
    geom_line(linewidth = 1, na.rm = TRUE, show.legend = TRUE,
              key_glyph = draw_key_line_point) +
    geom_point(size = 2, stroke = .2, na.rm = TRUE, show.legend = FALSE) +
    scale_color_manual(name = NULL, values = colors, drop = FALSE,
      labels = function(x) parse_display(unname(labels[x]))) +
    scale_fill_manual(name = NULL, values = colors, drop = FALSE, guide = "none") +
    guides(colour = guide_legend(ncol = 1, byrow = TRUE,
                                override.aes = list(linewidth = 1))) +
    scale_x_continuous(breaks = sort(unique(a$J))) +
    scale_y_continuous(breaks = axis$ticks,
                       expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = axis$limits) +
    labs(x = "J", y = "MSE") + theme_paper(TRUE)
  if (nlevels(a$method) > 1L)
    p + facet_wrap(~ method, ncol = 1, scales = "free_y", labeller = as_labeller(method_labels))
  else p
}

save_plot <- function(plot, filename, rows = 1L) {
  temporary <- tempfile(pattern = ".writing_", tmpdir = dirname(filename), fileext = ".pdf")
  on.exit(unlink(temporary), add = TRUE)
  width <- if (grepl("^(vary_ell_|multiple_)", basename(filename))) WIDE_FIGURE_WIDTH else FIGURE_WIDTH
  height <- PANEL_HEIGHT * rows
  # open the pdf before measuring text to avoid an extra graphics device
  grDevices::pdf(temporary, width = width, height = height, family = "Times",
                 useDingbats = FALSE, bg = "white")
  device <- grDevices::dev.cur()
  tryCatch({
    grid::grid.newpage()
    grid::grid.draw(replace_ell_grobs(ggplotGrob(plot)))
  }, finally = grDevices::dev.off(device))
  if (!file.exists(temporary) || !is.finite(file.info(temporary)$size) ||
      file.info(temporary)$size <= 0) stop("The PDF was not written: ", filename)
  if (!file.rename(temporary, filename)) stop("Could not publish ", filename)
  message("Saved ", filename)
}

write_figures <- function(reported, figure_dir,
                         studies = c("Duration", "Within-unit correlation", "Number of periods", "Target estimand")) {
  a <- reported[reported$estimator == "AIPW-AR(1)", ]
  a$method <- "AIPW"
  a$estimand <- a$target
  for (study in studies) {
    b <- a[a$study == study, ]
    if (study != "Target estimand") b <- b[b$estimand == "GTE", ]
    if (study == "Number of periods") {
      b <- b[b$design != "Efficient" | (b$plan_ell == b$ell & b$plan_rho == b$rho), ]
    }
    prepared <- prepare_plot(b, study)
    b <- prepared$data
    if (study == "Number of periods") {
      save_plot(period_plot(b, prepared$labels, b), file.path(figure_dir, "vary_J.pdf"), nlevels(b$method))
      next
    }
    subsets <- switch(study,
      Duration = setNames(lapply(sort(unique(b$ell)), function(x) b$ell == x),
                          paste0("vary_ell_", sort(unique(b$ell)))),
      "Within-unit correlation" = setNames(lapply(sort(unique(b$rho)), function(x) b$rho == x),
                                      paste0("vary_r_", sort(unique(b$rho)))),
      "Target estimand" = list(multiple_gte = b$estimand == "GTE", multiple_cte = b$estimand == "CTE0",
                               multiple_both = b$estimand == "Joint"))
    for (name in names(subsets)) {
      panel <- b[subsets[[name]], ]
      save_plot(bar_plot(panel, prepared$labels, b, study), file.path(figure_dir, paste0(name, ".pdf")),
                nlevels(panel$method))
    }
  }
}

remove_batches <- function(work_dir, plan_file) {
  if (!dir.exists(work_dir)) return(invisible(NULL))
  if (file.exists(plan_file)) {
    plan <- readRDS(plan_file)
    batches <- file.path(work_dir, sprintf("batch_%02d.rds", seq_len(plan$n_jobs)))
    if (unlink(batches) != 0L) stop("Could not remove all completed batch files.")
    if (unlink(plan_file) != 0L) stop("Could not remove the completed design plan.")
  }
  if (!length(list.files(work_dir, all.files = TRUE, no.. = TRUE)) && !file.remove(work_dir))
    stop("Could not remove the empty working directory.")
}

collect_results <- function(run_dir, period_plot_only = FALSE) {
  work_dir <- file.path(run_dir, ".work")
  plan_file <- file.path(work_dir, "plan.rds")
  summary_file <- file.path(run_dir, "summary.csv")
  # the published summary marks collection as complete
  if (file.exists(summary_file)) {
    saved <- read.csv(summary_file, stringsAsFactors = FALSE, na.strings = c("", "NA"))
    plotted <- saved$estimator == "AIPW-AR(1)"
    endpoints <- c("mse_boot_lower95", "mse_boot_upper95")
    if (!all(endpoints %in% names(saved)) || any(!is.finite(as.matrix(saved[plotted, endpoints]))) ||
        any(saved$mse_boot_lower95[plotted] < 0 | saved$mse_boot_upper95[plotted] < saved$mse_boot_lower95[plotted]))
      stop("The saved s4 summary lacks valid pointwise bootstrap endpoints.")
    source("simulation.R", local = TRUE)
    scenarios <- make_scenarios()
    if (!setequal(saved$config_id, scenarios$configs$config_id) ||
        !setequal(saved$target, c("GTE", "CTE0", "Joint")))
      stop("The saved summary does not match the current simulation scenarios and targets.")
    reported <- merge(scenarios$reports, saved, by = "config_id", sort = FALSE)
    if (period_plot_only) {
      write_figures(reported, run_dir, studies = "Number of periods")
    } else {
      write_figures(reported, run_dir)
      remove_batches(work_dir, plan_file)
      message("Regenerated all nine figures from the saved bootstrap endpoints.")
    }
    return(invisible(NULL))
  }
  plan <- readRDS(plan_file)
  if (length(plan$I) != 1L || !is.numeric(plan$I) || !is.finite(plan$I) ||
      plan$I < 2L || plan$I != floor(plan$I)) stop("Invalid sample size in the saved design plan.")
  if (!identical(plan$projection_rule, "full_if_stable_else_one_step"))
    stop("Select the run prepared with the adaptive projection rule.")
  collected <- collect_moments(work_dir, plan)
  summary <- collected$summary
  reported <- merge(plan$reports, summary, by = "config_id", sort = FALSE)
  if (period_plot_only) {
    write_figures(reported, run_dir, studies = "Number of periods")
    return(invisible(NULL))
  }
  base <- reported[reported$study == "Base" & reported$target == "GTE", ]

  period_ids <- plan$reports$config_id[plan$reports$study == "Number of periods"]
  summary$in_vary_J <- summary$config_id %in% period_ids & summary$target == "GTE"
  fields <- c("config_id", "J", "ell", "rho", "design", "plan_ell", "plan_rho",
              "objective", "estimator", "target", "bias", "variance", "mse", "mae", "mcse_mse", "mse_boot_lower95", "mse_boot_upper95", "in_vary_J")
  summary <- summary[order(summary$config_id, summary$target, summary$estimator), fields]
  write.csv(collected$adjacent, file.path(run_dir, "adjacent_J_MSE.csv"), row.names = FALSE)
  write_paper_table(base, plan, file.path(run_dir, "base_gte.tex"))
  write_figures(reported, run_dir)
  temporary <- tempfile(pattern = ".summary_", tmpdir = run_dir)
  on.exit(unlink(temporary), add = TRUE)
  write.csv(summary, temporary, row.names = FALSE, na = "")
  if (!file.rename(temporary, summary_file)) stop("Could not publish ", summary_file)
  remove_batches(work_dir, plan_file)
  message("Saved the results, table and nine figures in ", run_dir)
}
if (sys.nframe() == 0L) {
  script_arg <- grep("^--file=", commandArgs(), value = TRUE)[1L]
  script <- gsub("~+~", " ", sub("^--file=", "", script_arg), fixed = TRUE)
  setwd(dirname(normalizePath(script)))
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) && !identical(args, "vary_J")) stop("Use Rscript collect.R [vary_J].")
  run_dir <- Sys.getenv("SIM_RUN_DIR", unset = "results")
  collect_results(normalizePath(run_dir, mustWork = TRUE), period_plot_only = identical(args, "vary_J"))
}
