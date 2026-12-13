write_dyad_plot <- function(path, summary, j_values, ell_values, raster = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE) ||
      utils::packageVersion("ggplot2") < "3.4.0") {
    stop("The mobile figure requires ggplot2 version 3.4.0 or later.")
  }
  primary <- summary[summary$estimator == "AIPW", ]
  colors <- c("Linear" = "#FDB462", "Equally spaced" = "#80B1D3",
              "FF" = "#FB8072", "Efficient" = "#BEBADA")
  labels <- expression(bold(Z)[linear], bold(Z)[equal], bold(Z)[ff], bold(Z)[efficient])
  primary$design <- factor(primary$design, levels = names(colors))
  if (length(j_values) < 2L || length(ell_values) != 2L ||
      anyDuplicated(j_values) || anyDuplicated(ell_values)) {
    stop("Expected at least two distinct J values and exactly two distinct plateau durations.")
  }
  n <- unique(primary$n)
  if (length(n) != 1L || is.na(n) || n < 1L ||
      anyNA(primary$design) || nrow(primary) != length(colors) * length(j_values) * length(ell_values) ||
      anyDuplicated(primary[c("ell", "J", "design")]) ||
      !all(primary$J %in% j_values) || !all(primary$ell %in% ell_values) ||
      any(!is.finite(primary$mse)) || any(primary$mse < 0)) {
    stop("Expected one primary AIPW MSE for each rollout, J and ell.")
  }
  if (n > 1L && (any(!is.finite(primary$mse_boot_lower95)) ||
                  any(!is.finite(primary$mse_boot_upper95)) ||
                  any(primary$mse_boot_lower95 < 0) ||
                  any(primary$mse_boot_lower95 > primary$mse_boot_upper95))) {
    stop("Some primary AIPW bootstrap intervals are invalid.")
  }
  limits <- range(c(0, primary$mse, primary$mse_boot_lower95, primary$mse_boot_upper95), na.rm = TRUE)
  if (diff(limits) == 0) limits[2L] <- limits[1L] + 1
  limits[2L] <- limits[2L] + 0.04 * diff(limits)
  ticks <- pretty(limits, n = 5L)
  ticks <- ticks[ticks >= limits[1L] & ticks <= limits[2L]]

  # use the same panel and legend widths as the individual trials
  page_width <- 13 * (2 + 0.58) / (4 + 0.58)
  native <- identical(Sys.info()[["sysname"]], "Darwin")
  family <- if (native) "Times" else "Nimbus Roman"
  before <- grDevices::dev.cur()
  if (raster) {
    grDevices::png(path, width = ceiling(floor(page_width * 72) / 72 * 205),
                   height = 615L, res = 205L, type = if (native) "quartz" else "cairo", bg = "white")
    unicode <- TRUE
  } else {
    unicode <- !native && isTRUE(capabilities("cairo", Xchk = FALSE)) && tryCatch({
      suppressWarnings(grDevices::cairo_pdf(path, width = page_width, height = 3, family = family))
      grDevices::dev.cur() != before
    }, error = function(e) FALSE)
    if (!unicode) {
      if (grDevices::dev.cur() != before) grDevices::dev.off()
      family <- "Times"
      grDevices::pdf(path, width = page_width, height = 3, family = family, useDingbats = FALSE)
    }
  }
  on.exit(grDevices::dev.off())
  grid::grid.newpage()

  draw_panel <- function(ell) {
    panel <- primary[primary$ell == ell, ]
    p <- ggplot2::ggplot(panel, ggplot2::aes(x = J, y = mse, color = design, fill = design))
    if (n > 1L) {
      p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = mse_boot_lower95,
                                                  ymax = mse_boot_upper95),
                                   alpha = 0.2, linewidth = 0.25)
    }
    p + ggplot2::geom_line(linewidth = 1) + ggplot2::geom_point(size = 2, stroke = 0.2) +
      ggplot2::scale_color_manual(values = colors, breaks = names(colors), labels = labels,
                                  drop = FALSE, name = NULL) +
      ggplot2::scale_fill_manual(values = colors, breaks = names(colors), labels = labels,
                                 drop = FALSE, name = NULL) +
      ggplot2::scale_x_continuous(breaks = j_values, expand = ggplot2::expansion(mult = 0.06)) +
      ggplot2::scale_y_continuous(breaks = ticks, expand = c(0, 0)) +
      ggplot2::coord_cartesian(ylim = limits) +
      ggplot2::labs(x = "J", y = "MSE", title = paste0(if (unicode) "\u2113" else "ell",
                                                        " = ", ell)) +
      ggplot2::theme_bw(base_family = family) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                     panel.grid.major = ggplot2::element_line(linewidth = 0.3, color = "gray90"),
                     axis.text = ggplot2::element_text(size = 14),
                     axis.title = ggplot2::element_text(size = 16),
                     plot.title = ggplot2::element_text(size = 16, hjust = 0.5,
                                                        margin = ggplot2::margin(b = 3)),
                     plot.margin = ggplot2::margin(5, 5, 5, 5),
                     legend.position = "none", aspect.ratio = 1)
  }

  plots <- lapply(ell_values, draw_panel)
  legend_plot <- plots[[1L]] + ggplot2::labs(title = NULL) + ggplot2::theme(
    legend.position = "right", legend.title = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(size = 18, family = family),
    legend.key.width = grid::unit(0.25, "in"), legend.key.height = grid::unit(0.25, "in"),
    legend.margin = ggplot2::margin(0, 0, 0, 0))
  legend_table <- ggplot2::ggplotGrob(legend_plot)
  positions <- grep("^guide-box", legend_table$layout$name)
  positions <- positions[vapply(legend_table$grobs[positions], inherits, logical(1), "gtable")]
  if (length(positions) != 1L) stop("Could not construct the shared legend.")
  grobs <- lapply(plots, ggplot2::ggplotGrob)
  if (!unicode) {
    # draw the script ell as an outline in the standard pdf device
    draw_title <- function(ell, family) {
      x <- c(.24,.2665,.2893,.3088,.3254,.3397,.352,.3706,.3864,.399,.4083,.414,.416,.4139,.4077,.3979,.3846,.3682,.349,.3089,.2723,.2386,.2074,.178,.15,.1359,.1251,.1165,.1093,.1024,.095,.0892,.0846,.0811,.0788,.0774,.077,.0776,.0793,.0818,.0847,.0879,.091,.0955,.1025,.1114,.1215,.1323,.143,.1404,.1385,.1373,.1365,.1361,.136,.1381,.1442,.1544,.1684,.1863,.208,.2232,.2377,.2516,.265,.2777,.29,.2956,.3005,.3045,.3075,.3094,.31,.3095,.3081,.306,.3032,.2998,.296,.2918,.2881,.2849,.2819,.2789,.276,.267,.2589,.2514,.2441,.2367,.229,.2239,.2197,.2164,.214,.2125,.212,.213,.2157,.22,.2256,.2324,.24,
             .249,.267,.2834,.2991,.3149,.3316,.35,.3566,.3624,.3673,.3709,.3732,.374,.3731,.3706,.3666,.3614,.3551,.348,.3364,.3232,.3083,.2911,.2715,.249)
      y <- c(.262,.2907,.3161,.339,.3599,.3793,.398,.4304,.4631,.4956,.5272,.5572,.585,.6089,.6294,.6461,.6586,.6663,.669,.6582,.6251,.569,.4889,.3838,.253,.2364,.2239,.2144,.2068,.2,.193,.187,.1818,.1772,.1732,.1695,.166,.1614,.1568,.1526,.1492,.1469,.146,.1476,.152,.1589,.1676,.1778,.189,.1595,.136,.1172,.102,.089,.077,.0484,.0248,.0063,-.0071,-.0153,-.018,-.0164,-.0117,-.0039,.007,.021,.038,.0484,.0584,.068,.0769,.0849,.092,.0967,.1006,.1037,.1061,.1075,.108,.1076,.1062,.1037,.1001,.0953,.089,.0716,.0582,.0484,.0418,.0381,.037,.0377,.0399,.0435,.0484,.0546,.062,.0793,.1052,.138,.1761,.218,.262,
             .32,.4222,.5003,.5567,.5941,.6147,.621,.6198,.6164,.611,.604,.5955,.586,.571,.5536,.5345,.5144,.494,.474,.4468,.421,.3959,.371,.3459,.32)
      gp <- grid::gpar(fontfamily = family, fontsize = 16)
      right <- grid::textGrob(paste0(" = ", ell), just = "left", gp = gp)
      glyph_width <- grid::unit(0.479 * 16, "points")
      origin <- grid::unit(0.5, "npc") -
        (glyph_width + grid::grobWidth(right)) / 2
      right$x <- origin + glyph_width
      glyph <- grid::pathGrob(
        x = origin + grid::unit(x * 16, "points"),
        y = grid::unit(0.5, "npc") + grid::unit((y - 0.325) * 16, "points"),
        id = rep(1:2, c(103, 25)), rule = "evenodd",
        gp = grid::gpar(fill = "black", col = NA))
      grid::grobTree(glyph, right)
    }
    for (k in seq_along(grobs)) {
      index <- which(grobs[[k]]$layout$name == "title")
      grobs[[k]]$grobs[[index]] <- draw_title(ell_values[k], family)
    }
  }
  grobs <- c(grobs, legend_table$grobs[positions])
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 1L, ncol = 3L, widths = grid::unit(c(1, 1, .58), "null"))))
  for (k in seq_along(grobs)) {
    grid::pushViewport(grid::viewport(layout.pos.row = 1L, layout.pos.col = k))
    grid::grid.draw(grobs[[k]])
    grid::popViewport()
  }
  grid::popViewport()
  invisible(path)
}

