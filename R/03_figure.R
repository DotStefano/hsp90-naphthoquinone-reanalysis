# 03_figure.R -----------------------------------------------------------------
# The two-panel re-analysis figure. Base graphics only.
# Run from the repository root, after 01 and 02.

dir.create("figures", showWarnings = FALSE)

d  <- read.csv("data/fig15_viability.csv"); d$logc <- log10(d$conc)
ec <- read.csv("data/fig16_ec50.csv")

COL  <- c("MDA-MB-231" = "#534AB7", "HEK293A" = "#B0431F")
GREY <- "#9AA0A6"; META <- "#5F6368"

# Fitted curve plus a 95% confidence band by the delta method.
curve_for <- function(cell_line) {
  s <- d[d$line == cell_line & d$compound == "5" & !is.na(d$viability), ]
  f <- nls(viability ~ SSfpl(logc, A, B, xmid, scal), data = s)
  g <- seq(log10(0.3), log10(70), length.out = 200)
  p <- predict(f, data.frame(logc = g))
  J <- sapply(names(coef(f)), function(nm) {          # numeric gradient
    h <- pmax(abs(coef(f)[nm]) * 1e-6, 1e-8)
    cu <- cd <- coef(f); cu[nm] <- cu[nm] + h; cd[nm] <- cd[nm] - h
    mk <- function(cc) cc["A"] + (cc["B"] - cc["A"]) / (1 + exp((cc["xmid"] - g) / cc["scal"]))
    (mk(cu) - mk(cd)) / (2 * h)
  })
  se <- sqrt(pmax(rowSums((J %*% vcov(f)) * J), 0))
  tq <- qt(0.975, df.residual(f))
  list(g = g, p = p, lo = p - tq * se, hi = p + tq * se)
}
cells <- c("MDA-MB-231", "HEK293A")
FITS  <- setNames(lapply(cells, curve_for), cells)

# Methods:
# 1. Viability points read off Figure 15 of the thesis by pixel analysis, with the axes
#    calibrated on the 1, 10 and 100 uM ticks and on 0 and 150 % viability.
# 2. Panel a: four-parameter log-logistic fit (nls, SSfpl) to the eight concentrations
#    of compound 5; the band is a 95 % confidence band by the delta method.
# 3. Compound 9 is drawn without a fit: it never reaches 50 % inhibition.
# 4. Panel b: the three EC50 values per line recovered from Figure 16; the bar marks the
#    geometric mean. The ratio and its 95 % CI come from a Welch t-test on log(EC50).
png("figures/reanalysis_hsp90.png", width = 7.2, height = 3.5, units = "in", res = 400)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 3.2, 1.2), mgp = c(2.4, 0.6, 0),
    tcl = -0.25, las = 1, ps = 9, family = "sans")

## panel a -- dose-response
plot(NA, xlim = log10(c(0.3, 95)), ylim = c(-5, 112), xaxt = "n", bty = "n",
     xlab = expression("Concentration ("*mu*"M)"), ylab = "Viability (%)", cex.axis = 7/9)
axis(1, at = log10(c(0.4, 1, 10, 50)), labels = c("0.4", "1", "10", "50"), cex.axis = 7/9)
abline(h = 50, col = GREY, lty = 3, lwd = 0.8)
for (cl in cells) with(FITS[[cl]], polygon(c(g, rev(g)), c(lo, rev(hi)),
                                           col = adjustcolor(COL[cl], 0.18), border = NA))
for (cl in cells) {
  s9 <- d[d$line == cl & d$compound == "9" & !is.na(d$viability), ]
  points(s9$logc, s9$viability, pch = 1, col = GREY, cex = 0.7, lwd = 0.9)
}
for (cl in cells) {
  with(FITS[[cl]], lines(g, p, col = COL[cl], lwd = 1.8))
  s <- d[d$line == cl & d$compound == "5" & !is.na(d$viability), ]
  points(s$logc, s$viability, pch = 21, bg = COL[cl], col = "white", cex = 1.0, lwd = 0.6)
}
text(log10(95), 74, "compound 9\n(inactive)", col = META, cex = 8/9, adj = 1)
text(log10(0.92), 23, "MDA-MB-231\n(tumour)", col = COL[1], cex = 8/9, adj = 0, font = 2)
text(log10(0.32), 3,  "HEK293A (non-tumour)", col = COL[2], cex = 8/9, adj = 0, font = 2)
mtext("Compound 5 inhibits both lines equally", 3, line = 1.6, adj = 0, cex = 1)
mtext("curves refitted; band = 95 % CI", 3, line = 0.5, adj = 0, cex = 8/9, col = META)
mtext("a", 3, line = 1.6, adj = -0.19, font = 2, cex = 10/9)

## panel b -- EC50 per replicate
gm <- tapply(ec$ec50, ec$line, function(x) exp(mean(log(x))))
xs <- c("MDA-MB-231" = 1, "HEK293A" = 2)
plot(NA, xlim = c(0.6, 2.4), ylim = c(0, 15.5), xaxt = "n", yaxt = "n", bty = "n",
     xlab = "", ylab = expression(EC[50]~"("*mu*"M)"))
axis(2, at = seq(0, 12, 3), cex.axis = 7/9)
axis(1, at = 1:2, labels = c("MDA-MB-231\n(tumour)", "HEK293A\n(non-tumour)"),
     padj = 0.6, tick = FALSE, cex.axis = 7/9)
set.seed(1)
for (cl in names(xs)) {
  v <- ec$ec50[ec$line == cl]
  segments(xs[cl] - 0.18, gm[cl], xs[cl] + 0.18, gm[cl], col = COL[cl], lwd = 2.4)
  points(jitter(rep(xs[cl], length(v)), amount = 0.05), v,
         pch = 21, bg = adjustcolor(COL[cl], 0.55), col = "white", cex = 1.1, lwd = 0.6)
}
segments(1, 12.6, 2, 12.6, col = META, lwd = 0.9)
segments(c(1, 2), 12.2, c(1, 2), 12.6, col = META, lwd = 0.9)
text(1.5, 13.1, "SI = 0.58   95 % CI 0.27-1.25   p = 0.12", col = META, cex = 8/9, adj = 0.5)
mtext("But with n = 3 the difference is inconclusive", 3, line = 1.6, adj = 0, cex = 1)
mtext("bar = geometric mean of n = 3", 3, line = 0.5, adj = 0, cex = 8/9, col = META)
mtext("b", 3, line = 1.6, adj = -0.19, font = 2, cex = 10/9)
invisible(dev.off())

cat("\nWrote figures/reanalysis_hsp90.png\n")
