# 02_selectivity.R ------------------------------------------------------------
# Is compound 5 selective for the tumour line? The thesis asserted it was not,
# without a test. Here: a ratio with a confidence interval, a sensitivity check on
# the unknown pairing, and the power the design actually had.
# Run from the repository root.

dir.create("results", showWarnings = FALSE)

ec    <- read.csv("data/fig16_ec50.csv")
tum   <- ec$ec50[ec$line == "MDA-MB-231"]   # tumour
norm_ <- ec$ec50[ec$line == "HEK293A"]      # non-tumour

# --- selectivity index --------------------------------------------------------
# SI = EC50(non-tumour) / EC50(tumour).  SI > 1 favours the tumour cell.
# EC50s are ratio-scale, so everything is done on the log scale and back-transformed.
tt <- t.test(log(norm_), log(tum), var.equal = FALSE)
SI <- exp(mean(log(norm_)) - mean(log(tum)))
ci <- exp(tt$conf.int)

cat("\n== Selectivity ==\n")
cat(sprintf("EC50 geometric mean, tumour     : %.2f uM (n = %d)\n", exp(mean(log(tum))), length(tum)))
cat(sprintf("EC50 geometric mean, non-tumour : %.2f uM (n = %d)\n", exp(mean(log(norm_))), length(norm_)))
cat(sprintf("Selectivity index               : %.2f   95%% CI %.2f - %.2f   p = %.3f\n",
            SI, ci[1], ci[2], tt$p.value))
cat(sprintf("  -> %.1f-fold MORE potent against the non-tumour line\n", 1/SI))
cat(sprintf("  -> the interval %s 1, so the direction is %s\n",
            if (ci[1] < 1 && ci[2] > 1) "includes" else "excludes",
            if (ci[1] < 1 && ci[2] > 1) "unresolved" else "resolved"))

# --- would pairing help? ------------------------------------------------------
# The thesis implies both lines were run on the same day within each biological
# replicate, which would licence a paired test. The figure does not say which point
# pairs with which, so all 3! = 6 pairings are evaluated.
perms <- list(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))
paired <- do.call(rbind, lapply(perms, function(p) {
  dif <- log(norm_[p]) - log(tum)
  t   <- t.test(dif)
  data.frame(pairing = paste(p, collapse = "-"), SI = exp(mean(dif)),
             ci_low = exp(t$conf.int[1]), ci_high = exp(t$conf.int[2]), p = t$p.value)
}))
paired <- paired[order(paired$p), ]

cat("\n== Pairing sensitivity (all six possible pairings) ==\n")
print(format(paired, digits = 3), row.names = FALSE)
cat(sprintf("p ranges %.4f to %.4f; %d of 6 pairings would be significant.\n",
            min(paired$p), max(paired$p), sum(paired$p < 0.05)))

# --- power --------------------------------------------------------------------
delta <- abs(mean(log(norm_)) - mean(log(tum)))
sd_p  <- sqrt((var(log(norm_)) + var(log(tum))) / 2)
pw    <- power.t.test(n = length(tum), delta = delta, sd = sd_p, sig.level = 0.05)
need  <- power.t.test(delta = delta, sd = sd_p, sig.level = 0.05, power = 0.80)

cat("\n== Power ==\n")
cat(sprintf("Observed effect on the log scale : %.3f  (Cohen's d = %.2f)\n", delta, delta/sd_p))
cat(sprintf("Power of the design (n = %d)      : %.0f%%\n", length(tum), 100*pw$power))
cat(sprintf("n needed for 80%% power            : %d per group\n", ceiling(need$n)))

write.csv(data.frame(
  si = SI, ci_low = ci[1], ci_high = ci[2], p = tt$p.value,
  cohens_d = delta/sd_p, power_n3 = pw$power, n_for_80 = ceiling(need$n)),
  "results/selectivity.csv", row.names = FALSE)
write.csv(paired, "results/pairing_sensitivity.csv", row.names = FALSE)
