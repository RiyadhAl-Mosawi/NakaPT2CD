## =============================================================================
## Optimal_Schemes.R : comparison of progressive type-II censoring schemes by
## information-based, quantile-based and Bayesian criteria (package NakaPT2CD)
## Writes classical_criteria.csv, optimal_position.csv and bayesian_criteria.csv
## =============================================================================
library(NakaPT2CD); library(parallel)
stopifnot(packageVersion("NakaPT2CD") >= "2.0.0")

## ---- 1. Settings ------------------------------------------------------------
if (!exists("planning")) planning <- list(c(1.75, 1.25), c(0.75, 2.00))       # planning values of (nu, xi)
if (!exists("spec")) spec <- c(L = 0.4, U = 10.4, T = 1, gamma = 1)
if (!exists("n_set")) n_set <- c(30, 50, 100)
if (!exists("prop_set")) prop_set <- c(0.4, 0.8)            # m/n
if (!exists("prefix")) prefix <- ""                     # prefix of the output files
p_set <- c(0.1, 0.5)                                 # quantiles of interest
if (!exists("B")) B <- 1000                          # samples for the Bayesian criteria
M <- 11000; burn <- 1000; thin <- 10; seed <- 2024
n_cores <- detectCores()

## ---- 2. Expected information ------------------------------------------------
## Gauss-Legendre nodes on (0, 1)
gl <- function(N) { i <- 1:(N - 1); b <- i / sqrt(4 * i^2 - 1); A <- matrix(0, N, N)
  A[cbind(i, i + 1)] <- b; A[cbind(i + 1, i)] <- b; e <- eigen(A, symmetric = TRUE)
  list(x = (e$values + 1) / 2, w = e$vectors[1, ]^2) }
g <- gl(100)
## Information of one unit censored at y, as a function of S(y) = s:
## covariance matrix of the score (log W - W/nu, W/xi), W ~ Gamma(nu, 1) | W > w(y)
info_z <- function(s, nu, xi) {
  v <- g$x^4; wt <- g$w * 4 * g$x^3                  # finer near the upper tail
  W <- qgamma(s * v, nu, lower.tail = FALSE); a <- log(W) - W / nu; b <- W / xi
  ma <- sum(wt * a); mb <- sum(wt * b)
  c(sum(wt * (a - ma)^2), sum(wt * (a - ma) * (b - mb)), sum(wt * (b - mb)^2))
}
## One-step scheme: all n - m units removed at the j-th failure. Then Y_j is the j-th
## ordinary order statistic of a sample of size n, so S(Y_j) ~ Beta(n - j + 1, j).
info_onestep <- function(n, m, j, nu, xi) {
  s <- qbeta(g$x, n - j + 1, j)
  z <- colSums(g$w * t(sapply(s, info_z, nu = nu, xi = xi)))
  I <- c(n * (trigamma(nu) - 1 / nu), 0, n * nu / xi^2) - (n - m) * z
  matrix(I[c(1, 2, 2, 3)], 2)
}

## ---- 3. Criteria ------------------------------------------------------------
logTp <- function(p, nu, xi) 0.5 * (log(xi) - log(nu) + log(qgamma(p, nu)))
grad_logTp <- function(p, nu, xi) { h <- 1e-4 * nu
  c((logTp(p, nu + h, xi) - logTp(p, nu - h, xi)) / (2 * h), 1 / (2 * xi)) }
gp <- gl(40)                                         # nodes for the integral over p
classical <- function(I, nu, xi) {
  V <- solve(I); v <- function(a) drop(t(a) %*% V %*% a)
  c(D = det(I), A = sum(diag(V)), E = max(eigen(V)$values), S = v(spmk_grad(c(nu, xi), spec)),
    sapply(setNames(p_set, paste0("Q", p_set)), function(p) v(grad_logTp(p, nu, xi))),
    W = sum(gp$w * sapply(gp$x, function(p) v(grad_logTp(p, nu, xi)))))
}
pos <- function(m) c(R1 = m, R2 = 1, R3 = m / 2)     # position of the removal
cl_tab <- op_tab <- NULL
for (l in planning) for (n in n_set) for (pr in prop_set) {
  m <- round(n * pr)
  C <- t(sapply(1:m, function(j) classical(info_onestep(n, m, j, l[1], l[2]), l[1], l[2])))
  key <- data.frame(nu = l[1], xi = l[2], n = n, m = m)
  cl_tab <- rbind(cl_tab, cbind(key, scheme = names(pos(m)), C[pos(m), ]))
  best <- c(D = which.max(C[, "D"]), apply(C[, -1], 2, which.min))
  op_tab <- rbind(op_tab, cbind(key, t(best)))
  C_best <- C[cbind(best, seq_along(best))]            # values at the optimal positions
}
write.csv(cl_tab, paste0(prefix, "classical_criteria.csv"), row.names = FALSE)
write.csv(op_tab, paste0(prefix, "optimal_position.csv"), row.names = FALSE)
print(cl_tab, digits = 3); print(op_tab)

## ---- 4. Bayesian criteria: average posterior variances ------------------------
gb <- gl(12)
one <- function(sd, r, l) {
  set.seed(sd); y <- rpt2c_naka(l[1], l[2], r); f <- em_fit(y, r, "LK", spec)
  ch <- ram_mcmc(y, r, "LK", f$est[1:2], f$vcov, spec, M, burn)$chain
  id <- seq(1, nrow(ch), by = thin); nu <- ch[id, 1]; xi <- ch[id, 2]
  c(D = det(cov(ch[, 1:2])), S = var(ch[, 3]), sapply(setNames(p_set, paste0("Q", p_set)), function(p) var(logTp(p, nu, xi))),
    W = sum(gb$w * sapply(gb$x, function(p) var(logTp(p, nu, xi)))))
}
set.seed(seed); seeds <- sample.int(.Machine$integer.max, B)
cl <- makeCluster(n_cores)
clusterCall(cl, .libPaths, .libPaths()); invisible(clusterEvalQ(cl, library(NakaPT2CD)))
clusterExport(cl, c("spec", "M", "burn", "thin", "p_set", "logTp", "gb"))
by_tab <- NULL
for (l in planning) for (n in n_set) for (pr in prop_set) { m <- round(n * pr)
  X <- lapply(pos(m), function(j) { r <- numeric(m); r[j] <- n - m; do.call(rbind, parLapply(cl, seeds, one, r = r, l = l)) })
  for (k in names(X)) by_tab <- rbind(by_tab, cbind(data.frame(nu = l[1], xi = l[2], n = n, m = m, scheme = k),
        t(colMeans(X[[k]])), t(setNames(apply(X[[k]], 2, sd) / sqrt(B), paste0("se.", colnames(X[[k]]))))))
  cat("done nu =", l[1], "n =", n, "m =", m, "\n")
}
stopCluster(cl)
write.csv(by_tab, paste0(prefix, "bayesian_criteria.csv"), row.names = FALSE)
