file <- file.choose()  # Select s4_efficient_designs.csv
base <- subset(read.csv(file), study == "Base")
base <- base[order(base$z), ]
I <- base$I[1]
J <- base$J[1]
j <- seq_len(J - 1)
stopifnot(nrow(base) == J, sum(base$n_z) == I)

treated <- cbind(
  ff        = rep(floor(I / 2 + 0.5) / I, length(j)),
  equal     = floor(I * j / J + 0.5) / I,
  linear    = floor(I * (2 * j + 1) / (2 * (J + 1)) + 0.5) / I,
  efficient = cumsum(base$n_z)[j] / I
)

pdf(file.path(dirname(file), "designs.pdf"), width = 10.2, height = 3.35,
    family = "Times", pointsize = 16)
par(mfrow = c(1, 4), cex = 1, mai = c(0.45, 0.12, 0.45, 0.12),
    omi = c(0.35, 0.84, 0, 0), mgp = c(1, 0.4, 0), tcl = -0.2)
for (design in colnames(treated)) {
  plot(NA, xlim = c(0.5, J - 0.5), ylim = c(0, 1), xaxs = "i", yaxs = "i",
       axes = FALSE, ann = FALSE)
  rect(j - 0.5, 0, j + 0.5, treated[, design], col = "#7570B3", border = NA)
  axis(1, at = j, cex.axis = 0.8, gap.axis = -1)
  if (design == "ff") axis(2, at = c(0, 0.5, 1), las = 1, cex.axis = 0.8)
  box()
  mtext(bquote(bold(Z)[plain(.(design))]), side = 3, line = 0.3)
}
mtext("Calendar period", side = 1, outer = TRUE, line = 0.15)
mtext("Proportion of units treated", side = 2, outer = TRUE, line = 1.6)
dev.off()