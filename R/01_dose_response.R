# 01_dose_response.R ----------------------------------------------------------
# Four-parameter log-logistic fits to the viability data recovered from Figure 15.
# Run from the repository root.

dir.create("results", showWarnings = FALSE)

d <- read.csv("data/fig15_viability.csv")
d$logc <- log10(d$conc)

# Fit one curve: viability ~ 4PL in log10(concentration).
# SSfpl is base R's self-starting four-parameter logistic, so no package is needed.
#   A    lower asymptote      B     upper asymptote
#   xmid log10(EC50)          scal  1 / Hill slope
fit_one <- function(cell_line, cmp = "5") {
  s <- d[d$line == cell_line & d$compound == cmp & !is.na(d$viability), ]
  if (nrow(s) < 5) return(NULL)
  nls(viability ~ SSfpl(logc, A, B, xmid, scal), data = s)
}

cells <- c("MDA-MB-231", "HEK293A")
fits  <- setNames(lapply(cells, fit_one), cells)

ec50_table <- do.call(rbind, lapply(cells, function(cl) {
  f  <- fits[[cl]]
  ci <- suppressMessages(confint(f))          # profile likelihood
  data.frame(line    = cl,
             ec50    = unname(10^coef(f)["xmid"]),
             ci_low  = unname(10^ci["xmid", 1]),
             ci_high = unname(10^ci["xmid", 2]),
             top     = unname(coef(f)["B"]),
             bottom  = unname(coef(f)["A"]),
             hill    = unname(1 / coef(f)["scal"]))
}))

# Compound 9 never reaches 50% inhibition, so only a lower bound can be given.
cmp9 <- do.call(rbind, lapply(cells, function(cl) {
  s <- d[d$line == cl & d$compound == "9" & !is.na(d$viability), ]
  data.frame(line = cl, min_viability = min(s$viability),
             at_conc = s$conc[which.min(s$viability)], ec50 = ">50")
}))

cat("\n== Compound 5: four-parameter log-logistic fit ==\n")
print(format(ec50_table, digits = 3), row.names = FALSE)
cat("\n== Compound 9: no EC50 within the tested range ==\n")
print(cmp9, row.names = FALSE)

write.csv(ec50_table, "results/ec50_fits.csv", row.names = FALSE)
saveRDS(fits, "results/fits.rds")
