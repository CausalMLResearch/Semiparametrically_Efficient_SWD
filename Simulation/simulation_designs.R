write_baseline_designs <- function(counts, filename) {
  grDevices::pdf(filename, width = 9.36, height = 3, family = "Times", pointsize = 16)
  on.exit(grDevices::dev.off())
  par(mfrow = c(1, 4), cex = 1, mex = 1, mai = c(0.45, 0.12, 0.45, 0.12),
      mgp = c(1, 0.4, 0), tcl = -0.2)
  for (label in names(counts)) {
    units <- counts[[label]]
    j <- seq_len(length(units) - 1L)
    treated <- cumsum(units)[j] / sum(units)
    plot.new()
    plot.window(xlim = range(j) + c(-0.5, 0.5), ylim = c(0, 1), xaxs = "i", yaxs = "i")
    polygon(c(0.5, as.vector(rbind(j - 0.5, j + 0.5)), max(j) + 0.5),
            c(0, rep(treated, each = 2L), 0), col = "#7570B3", border = NA)
    axis(1, at = j, gap.axis = -1, cex.axis = 13 / 16, col.axis = "#555555", lwd = 0.8)
    box(lwd = 0.8)
    mtext(bquote(bold(Z)[plain(.(label))]), side = 3, line = 0.30)
  }
}

save_simulation_designs <- function(plan, directory = "Revision_Figures") {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  config <- plan$configs[match(plan$reports$config_id, plan$configs$config_id), , drop = FALSE]
  stopifnot(identical(config$config_id, plan$reports$config_id),
            all(config$config_id %in% names(plan$counts)))
  cases <- data.frame(study = plan$reports$study, config, row.names = NULL)
  base <- cases[cases$study == "Base", ]
  designs <- c(ff = "FF", equal = "Equally spaced", linear = "Linear", efficient = "Efficient")
  base_ids <- base$config_id[match(designs, base$design)]
  stopifnot(length(base_ids) == 4L, !anyNA(base_ids))
  write_baseline_designs(setNames(plan$counts[base_ids], names(designs)),
                         file.path(directory, "designs.pdf"))

  # all panels use the integer allocations used for randomization
  efficient <- cases[cases$design == "Efficient", ]
  keys <- with(efficient, paste(J, plan_ell, plan_rho, objective, sep = "/"))
  design_id <- match(keys, names(plan$allocations))
  stopifnot(!anyNA(design_id))
  rows <- lapply(seq_len(nrow(efficient)), function(i) {
    s <- efficient[i, ]
    pi <- plan$allocations[[design_id[i]]]
    n_z <- plan$counts[[s$config_id]]
    stopifnot(length(n_z) == s$J, length(pi) == s$J, sum(n_z) == plan$I, all(n_z >= 0L))
    data.frame(study = s$study, config_id = s$config_id, true_ell = s$ell, true_rho = s$rho,
               design_id = design_id[i], I = plan$I, J = s$J, plan_ell = s$plan_ell,
               plan_rho = s$plan_rho, objective = s$objective, z = seq_len(s$J), pi_opt = pi,
               cum_pi_opt = cumsum(pi), n_z, pi_trial = n_z / plan$I,
               treated_fraction = cumsum(n_z) / plan$I)
  })
  write.csv(do.call(rbind, rows), file.path(directory, "s4_efficient_designs.csv"), row.names = FALSE)
  curves <- efficient[efficient$plan_ell == efficient$ell & efficient$plan_rho == efficient$rho, ]

  colors <- c("#f07d00", "#009cc4", "#f4c100", "#3fa535", "#7b58a3")
  quartz_pdf <- identical(Sys.info()[["sysname"]], "Darwin") && isTRUE(capabilities("aqua", Xchk = FALSE))
  plot_rollout <- function(s, filename, labels, width = 3.2, columns = 1L) {
    stopifnot(nrow(s) == length(labels), nrow(s) > 0L)
    target <- s$study[1L] == "Target estimand"
    lty <- if (target) 1:3 else rep(1L, nrow(s))
    pch <- if (target) c(16, 17, 1) else rep(16L, nrow(s))
    family <- if (quartz_pdf) "Times New Roman" else "Times"
    file <- file.path(directory, filename)
    if (quartz_pdf) {
      grDevices::quartz(type = "pdf", file = file, width = width, height = 3.2,
                        pointsize = 16, family = family, bg = "white")
    } else {
      grDevices::pdf(file, width = width, height = 3.2, pointsize = 16,
                     family = family, useDingbats = FALSE, bg = "white")
    }
    on.exit(grDevices::dev.off())
    ticks <- seq_len(max(s$J) - 1L)
    par(family = family, las = 1, mai = c(0.80, 0.80, 0.15, 0.15),
        mgp = c(1.9, 0.45, 0), tcl = -0.2, pty = if (target) "s" else "m")
    plot(NA, xlim = range(ticks) + c(-0.15, 0.15), ylim = c(0, 1), axes = FALSE,
         xlab = expression("Period " * j), ylab = "Proportion of treated")
    abline(h = seq(0, 1, 0.1), v = ticks, col = "#e5e5e5", lwd = 0.6)
    axis(1, at = ticks, gap.axis = -1)
    axis(2, at = seq(0, 1, 0.2), labels = sprintf("%.1f", seq(0, 1, 0.2)))
    for (k in seq_len(nrow(s))) {
      j <- seq_len(s$J[k] - 1L)
      treated <- cumsum(plan$counts[[s$config_id[k]]]) / plan$I
      lines(j, treated[j], type = "o", col = colors[k], lwd = 2,
            lty = lty[k], pch = pch[k], cex = 0.65)
    }
    box(lwd = 0.8)
    text_width <- NULL
    if (s$study[1L] == "Duration" && !quartz_pdf) {
      par(family = "Korea1")
      text_width <- max(strwidth(labels, cex = 13 / 16)) + strwidth("0", cex = 13 / 16)
    }
    legend("topleft", inset = 0.01, legend = labels, col = colors[seq_len(nrow(s))],
           lty = lty, pch = pch, lwd = 2, pt.cex = 0.55, cex = if (target) 10 / 16 else 13 / 16,
           bg = "white", box.lwd = 0.6, seg.len = 0.8, x.intersp = 0.3,
           y.intersp = if (target) 1.2 else 0.7, ncol = columns, text.width = text_width)
  }
  plot_rollout(curves[curves$study == "Base", ], "rollout_baseline.pdf", expression(bold(Z)[efficient]))
  s <- curves[curves$study == "Number of periods", ]
  s <- s[order(s$J), ]
  plot_rollout(s, "rollout_vary_J.pdf", as.expression(lapply(s$J, function(x) bquote(J == .(x)))),
               width = 4.6, columns = 2L)
  s <- curves[curves$study == "Duration", ]
  s <- s[order(s$plan_ell), ]
  plot_rollout(s, "rollout_vary_ell.pdf", sprintf("\u2113 = %d", s$plan_ell))
  s <- curves[curves$study == "Within-unit correlation", ]
  s <- s[order(s$plan_rho), ]
  plot_rollout(s, "rollout_vary_rho.pdf", as.expression(lapply(s$plan_rho, function(x) bquote(rho == .(x)))))
  s <- curves[curves$study == "Target estimand", ]
  s <- s[match(c("GTE", "CTE0", "joint"), s$objective), ]
  plot_rollout(s, "rollout_target_estimand.pdf", expression(
    plain(Var)(hat(tau)^plain(gte)), plain(Var)(hat(tau)[0]^plain(cte)),
    plain(Var)(hat(tau)^plain(gte)) + plain(Var)(hat(tau)[0]^plain(cte))))
  invisible(directory)
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
  folder <- dirname(normalizePath(script))
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) && !(length(args) == 2L && args[1L] == "--export" && nzchar(args[2L]))) {
    stop("use Rscript simulation_designs.R [--export DIR]")
  }
  directory <- if (length(args)) args[2L] else file.path(folder, "Revision_Figures")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  directory <- normalizePath(directory)
  setwd(folder)
  source("utils_design.R")
  source("simulation.R")
  work <- file.path(Sys.getenv("SIM_RUN_DIR", unset = "results"), ".work")
  if (!file.exists(file.path(work, "plan.rds"))) work <- tempfile("rollout-plan-")
  save_simulation_designs(prepare_plan(work), directory)
}
