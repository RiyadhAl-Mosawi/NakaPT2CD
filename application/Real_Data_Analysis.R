## =============================================================================
## Real_Data_Analysis.R : analysis of the conductor failure data
## Needs the package NakaPT2CD (version >= 2.0.0). Creates in the working folder:
## RealData_Results.txt, QQ_plot.pdf and MCMC_plots.pdf
## =============================================================================
library(NakaPT2CD)
stopifnot(packageVersion("NakaPT2CD") >= "2.0.0")

## ---- Settings ---------------------------------------------------------------
spec  <- c(L = 0.4, U = 10.4, T = 5.4, gamma = 1)  # T = (L + U)/2
m     <- 20                                        # number of observed failures
q_val <- -0.5                                      # GL constant (as in the simulation)
c_val <- 0.5                                       # LL constant (as in the simulation)
M     <- 110000; burn <- 10000                     # RAM iterations and burn-in
seed  <- 2024

y <- c(6.545,9.289,7.543,6.956,6.492,5.459,8.120,4.706,8.687,2.997,
       8.591,6.129,11.038,5.381,6.958,4.288,6.522,4.137,7.459,7.495,
       6.573,6.538,5.589,6.087,5.807,6.725,8.532,9.663,6.369,7.024,
       8.336,9.218,7.945,6.869,6.352,4.700,6.948,9.254,5.009,7.489,
       7.398,6.033,10.092,7.496,4.531,7.974,8.799,7.683,7.224,7.365,
       6.923,5.640,5.434,7.937,6.515,6.476,6.071,10.491,5.923)
n <- length(y)

## ---- Progressive type-II censored samples -----------------------------------
## The removed units are chosen AT RANDOM among the surviving units
pt2c <- function(y, r) {
  y <- sort(y); x <- numeric(length(r))
  for (i in seq_along(r)) {
    x[i] <- y[1]; y <- y[-1]
    if (r[i] > 0) y <- y[-sample.int(length(y), r[i])]
  }
  x
}
R <- list(R1 = c(rep(0, m - 1), n - m),
          R2 = c(n - m, rep(0, m - 1)),
          R3 = c(rep(0, m/2 - 1), n - m, rep(0, m/2)))
set.seed(seed)
X <- lapply(R, function(r) pt2c(y, r))

## ---- Estimation -------------------------------------------------------------
lossn <- c("SL", "GL", "LL"); par_n <- c("nu", "xi", "S")
fit_all <- function(x, r) {
  P <- I <- NULL; ch <- list(); d <- NULL
  for (ty in c("LK", "PS")) {
    f <- em_fit(x, r, ty, spec); e <- if (ty == "LK") "MLE" else "MPSE"
    P <- rbind(P, matrix(f$est, 1, dimnames = list(e, par_n)))
    I[[e]] <- cbind(f$est - 1.96 * f$se, f$est + 1.96 * f$se)
    tk <- t(tk_fit(x, r, ty, f$est[1:2], spec, q_val, c_val))
    g <- lapply(1:4, function(k) ram_mcmc(x, r, ty, f$est[1:2] * c(1, .8, 1.25, 1)[k],
                                          f$vcov, spec, M, burn))
    s <- mcmc_summary(g[[1]]$chain, q_val, c_val); mc <- t(s$est)
    dimnames(tk) <- list(paste0("TK(", ty, ")-", lossn), par_n)
    dimnames(mc) <- list(paste0("MCMC(", ty, ")-", lossn), par_n)
    P <- rbind(P, tk, mc); I[[paste0("MCMC(", ty, ")")]] <- s$hpd
    ## Gelman-Rubin statistic from four chains
    mu <- sapply(g, function(z) colMeans(z$chain)); v <- sapply(g, function(z) apply(z$chain, 2, var))
    W <- rowMeans(v); Rh <- sqrt(1 + apply(mu, 1, var) / W)
    d <- rbind(d, c(accept = g[[1]]$accept, min.ESS = min(s$ess), max.Rhat = max(Rh)))
    ch[[ty]] <- g[[1]]$chain[, 3]
  }
  rownames(d) <- c("LK", "PS")
  list(P = P, I = I, d = d, ch = ch)
}
full <- em_fit(sort(y), rep(0, n), "LK", spec)
out  <- Map(fit_all, X, R)

sink("RealData_Results.txt")
cat("spec:", spec, " q =", q_val, " c =", c_val, " M =", M, " burn-in =", burn, " seed =", seed, "\n")
cat("Complete sample, MLE (nu, xi, S):", format(full$est, digits = 5), "\n")
for (k in names(R)) {
  cat("\n==== ", k, " ====\nSample:", format(X[[k]], nsmall = 3), "\n\n")
  print(round(out[[k]]$P, 4)); cat("\n95% intervals (lower, upper, length)\n")
  for (e in names(out[[k]]$I)) { a <- out[[k]]$I[[e]]; b <- cbind(a, a[, 2] - a[, 1])
    dimnames(b) <- list(paste(e, par_n), c("lower", "upper", "length")); print(round(b, 4)) }
  print(round(out[[k]]$d, 4))
}
sink()
saveRDS(list(X = X, R = R, out = out, full = full), "RealData_Results.rds")

## ---- Figures ----------------------------------------------------------------
blue <- "#2a78d6"; orange <- "#eb6834"; ink <- "#333333"; mute <- "#777777"
pdf("QQ_plot.pdf", 5, 5)
par(mar = c(4, 4, 1, 1), las = 1, bty = "l", col.axis = ink, fg = mute)
p <- (seq_len(n) - 0.5) / n
q <- sqrt(qgamma(p, full$est[1], scale = full$est[2] / full$est[1]))
plot(q, sort(y), pch = 21, bg = blue, col = "white", cex = 1.3, xlim = c(2.5, 11.5), ylim = c(2.5, 11.5),
     xlab = "Theoretical quantiles", ylab = "Sample quantiles")
abline(0, 1, col = mute, lty = 2)
dev.off()

pdf("MCMC_plots.pdf", 9, 7.5)
par(mfrow = c(3, 3), mar = c(4, 4.4, 2, 0.8), mgp = c(2.7, 0.7, 0), las = 1, bty = "l", col.axis = ink, fg = mute)
yl <- range(sapply(out, function(o) range(sapply(o$ch, range))))
for (k in names(R)) {
  id <- seq(1, M - burn, by = 50)
  for (ty in c("LK", "PS"))
    plot(id / 1000, out[[k]]$ch[[ty]][id], type = "l", lwd = 0.5, col = if (ty == "LK") blue else orange,
         ylim = yl, xlab = "Iteration (thousands)", ylab = expression(paste(italic(S), "'")[pmk]),
         main = bquote(italic(R)[.(substr(k, 2, 2))] * ": trace, " * .(ty)), font.main = 1, cex.main = 1.1)
  d1 <- density(out[[k]]$ch$LK, adjust = 1.3); d2 <- density(out[[k]]$ch$PS, adjust = 1.3)
  plot(d1, lwd = 2, col = blue, xlim = yl, ylim = c(0, 1.05 * max(d1$y, d2$y)), xlab = expression(paste(italic(S), "'")[pmk]),
       main = bquote(italic(R)[.(substr(k, 2, 2))] * ": posterior density"), font.main = 1, cex.main = 1.1)
  lines(d2, lwd = 2, col = orange, lty = 2)
  legend("topright", c("LK", "PS"), col = c(blue, orange), lty = 1:2, lwd = 2, bty = "n", text.col = ink)
}
dev.off()
