## =============================================================================
## Nakagami_Simulation.R  (needs the package NakaPT2CD, version >= 2.0.0)
## Monte Carlo study for the paper: classical and Bayesian inference of the
## capability index S'_pmk for the Nakagami distribution under progressive
## type-II censoring (ML, MPS, TK and RAM-MCMC; LK and PS functions).
## =============================================================================
library(parallel)
library(NakaPT2CD)
if (packageVersion("NakaPT2CD") < "2.0.0")     # versions before 2.0.0 use a wrong index
  stop("An old version of NakaPT2CD is installed. Install version 2.0.0 and restart R.")

## ---- 1. Settings ------------------------------------------------------------
## All results are saved in out_dir. After a disconnection, run the script again:
## settings whose raw_*.rds file is still in out_dir/raw are not recomputed.
if (!exists("out_dir")) out_dir <- "SimulationResults"
para     <- c(nu = 1.75, xi = 1.25)              # true parameter values
spec     <- c(L = 0.4, U = 10.4, T = 1, gamma = 1)   # specification limits, target, gamma
n_set    <- c(30, 50, 100)                       # sample sizes
prop_set <- c(0.4, 0.8)                          # failure proportions m/n
if (!exists("B")) B <- 1000                        # Monte Carlo replications
M        <- 11000                                # RAM iterations
burn     <- 1000                                 # burn-in period
target   <- 0.234                                # target acceptance rate alpha*
kap      <- 2/3                                  # step size kappa_i = i^(-kap)
q_val    <- -0.5                                 # GL constant
c_val    <- 0.5                                  # LL constant
level    <- 0.95                                 # confidence / credible level
seed     <- 2024
cp_digits <- 2                                   # decimals of CP in the printed tables
n_cores  <- detectCores()                        # use all cores of the Colab machine

## ---- 2. Helper functions ----------------------------------------------------
## Censoring schemes, numbered as in the paper
make_scheme <- function(n, m, id) {
  r <- numeric(m)
  r[switch(id, m, 1, m / 2)] <- n - m   # R1: last, R2: first, R3: middle failure
  r
}

point_names <- c("MLE", "MPS",
                 paste("TK", rep(c("LK", "PS"), each = 3), c("SL", "GL", "LL"), sep = "."),
                 paste("MC", rep(c("LK", "PS"), each = 3), c("SL", "GL", "LL"), sep = "."))
int_names   <- c("ACI.MLE", "ACI.MPS", "HPD.LK", "HPD.PS")
quantities  <- c("nu", "xi", "Spmk")

## One replication. Nothing is discarded: a method that fails returns NA.
one_rep <- function(seed_b, r, para, spec, M, burn, target, kap, q_val, c_val, level) {
  set.seed(seed_b)
  y   <- rpt2c_naka(para[1], para[2], r)
  est <- matrix(NA_real_, 14, 3)
  int <- array(NA_real_, c(4, 3, 2))
  dia <- c(boundary.ML = NA, boundary.MPS = NA, conv.ML = NA, conv.MPS = NA,
           acc.LK = NA, acc.PS = NA, ess.LK = NA, ess.PS = NA)
  z <- qnorm(1 - (1 - level) / 2)
  for (j in 1:2) {
    type <- c("LK", "PS")[j]
    fit  <- em_fit(y, r, type, spec)
    est[j, ]   <- fit$est
    int[j, , ] <- cbind(fit$est - z * fit$se, fit$est + z * fit$se)
    dia[j] <- fit$boundary; dia[2 + j] <- fit$conv
    start  <- fit$est[1:2]
    est[2 + 3 * (j - 1) + 1:3, ] <- t(tk_fit(y, r, type, start, spec, q_val, c_val))
    ram <- ram_mcmc(y, r, type, start, fit$vcov, spec, M, burn, target, kap)
    s   <- mcmc_summary(ram$chain, q_val, c_val, level)
    est[8 + 3 * (j - 1) + 1:3, ] <- t(s$est)
    int[2 + j, , ] <- s$hpd
    dia[4 + j] <- ram$accept; dia[6 + j] <- min(s$ess)
  }
  list(est = est, int = int, dia = dia)
}

## Summary of one setting: AE, AB = |AE - theta|, MSE; AL and CP
summarize <- function(res, true) {
  est <- simplify2array(lapply(res, `[[`, "est"))      # method x quantity x rep
  int <- simplify2array(lapply(res, `[[`, "int"))      # method x quantity x limit x rep
  dia <- sapply(res, `[[`, "dia")
  th  <- array(true[rep(1:3, each = 14)], dim(est))
  AE  <- apply(est, 1:2, mean, na.rm = TRUE)
  MSE <- apply((est - th)^2, 1:2, mean, na.rm = TRUE)
  AB  <- abs(AE - matrix(true, 14, 3, byrow = TRUE))
  lo <- int[, , 1, ]; up <- int[, , 2, ]
  ti <- array(true[rep(1:3, each = 4)], dim(lo))
  AL <- apply(up - lo, 1:2, mean, na.rm = TRUE)
  CP <- apply(lo <= ti & ti <= up, 1:2, mean, na.rm = TRUE)
  tab <- function(...) {                               # columns nu.*, xi.*, S.*
    a <- list(...); k <- names(a)
    do.call(cbind, lapply(1:3, function(j) {
      x <- sapply(a, function(u) u[, j]); colnames(x) <- paste(quantities[j], k, sep = "."); x }))
  }
  list(point    = data.frame(method = point_names, tab(AE = AE, AB = AB, MSE = MSE),
                             failed = rowSums(apply(is.na(est), c(1, 3), any))),
       interval = data.frame(method = int_names, tab(AL = AL, CP = CP),
                             failed = rowSums(apply(is.na(lo), c(1, 3), any))),
       diag     = rowMeans(dia, na.rm = TRUE))
}

## ---- 3. Simulation ----------------------------------------------------------
## verbose = TRUE : print all tables on the screen
## verbose = FALSE: print only one progress line for each setting
## block          : the progress line is updated after every 'block' iterations
## The full tables are always written to Simulation_Results.txt and the csv files.
run_simulation <- function(verbose = FALSE, block = 50) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  raw_dir  <- file.path(out_dir, "raw")
  dir.create(raw_dir, showWarnings = FALSE)
  txt_file <- file.path(out_dir, "Simulation_Results.txt")
  say <- function(..., screen = verbose) {     # always to the file, optionally to the screen
    x <- capture.output(...)
    cat(x, sep = "\n", file = txt_file, append = TRUE)
    if (screen) { cat(x, sep = "\n"); flush.console() }
  }
  hms <- function(s) sprintf("%02d:%02d:%02d", s %/% 3600, (s %/% 60) %% 60, s %% 60)
  old <- options(width = 200)
  on.exit(options(old))
  cat("", file = txt_file)                     # start a new text file
  true <- c(para, S = spmk_fun(para, spec))
  say(cat("Simulation results: S'pmk for the Nakagami distribution, progressive type-II censoring\n"),
      cat(sprintf("True values: nu = %.3f, xi = %.3f, S'pmk = %.4f\n", true[1], true[2], true[3])),
      cat(sprintf("L = %g, U = %g, T = %g, gamma = %g; B = %d, M = %d, burn-in = %d, q = %g, c = %g\n",
                  spec[1], spec[2], spec[3], spec[4], B, M, burn, q_val, c_val)),
      screen = TRUE)
  set.seed(seed)
  seeds <- sample.int(.Machine$integer.max, B)   # one seed per replication, so the
                                                 # results do not depend on n_cores or block
  blocks <- split(seq_len(B), (seq_len(B) - 1) %/% block)
  cl <- if (n_cores > 1) makeCluster(n_cores) else NULL
  if (!is.null(cl)) {
    on.exit(stopCluster(cl), add = TRUE)
    clusterCall(cl, .libPaths, .libPaths())      # same package library as this session
    clusterEvalQ(cl, library(NakaPT2CD))         # each worker loads the package
  }
  point <- interval <- diagn <- NULL
  n_set_all <- length(n_set) * length(prop_set) * 3
  k <- 0; start <- proc.time()[3]
  for (n in n_set) for (prop in prop_set) for (id in 1:3) {
    k <- k + 1
    m <- round(n * prop); r <- make_scheme(n, m, id)
    arg <- list(r = r, para = para, spec = spec, M = M, burn = burn, target = target,
                kap = kap, q_val = q_val, c_val = c_val, level = level)
    t0  <- proc.time()[3]
    ## One line: setting, iteration, running means of the MLEs and elapsed time
    progress <- function(res, note = "") {
      est <- rowMeans(sapply(res, function(z) z$est[1, ]), na.rm = TRUE)
      cat(sprintf("\r[%2d/%d] n=%d m=%d R%d | iter %d/%d | MLE: nu=%.3f xi=%.3f Spmk=%.3f | time %s%s   ",
                  k, n_set_all, n, m, id, length(res), B, est[1], est[2], est[3],
                  hms(round(proc.time()[3] - t0)), note))
      flush.console()
    }
    raw_file <- file.path(raw_dir, sprintf("raw_n%d_m%d_R%d.rds", n, m, id))
    id_run   <- c(arg, list(B = B, seed = seed)) # identifies the settings of a saved run
    saved    <- if (file.exists(raw_file)) tryCatch(readRDS(raw_file), error = function(e) NULL)
    if (!is.null(saved) && identical(saved$id_run, id_run)) {
      res <- saved$res
      progress(res, " (loaded)")
    } else {
      res <- list()
      for (b in blocks) {
        res <- c(res, if (is.null(cl)) lapply(seeds[b], function(s) do.call(one_rep, c(s, arg)))
                      else do.call(parLapply, c(list(cl, seeds[b], one_rep), arg)))
        progress(res)
      }
      saveRDS(list(id_run = id_run, res = res), raw_file)
    }
    cat("\n")
    s   <- summarize(res, true)
    key <- data.frame(n = n, m = m, scheme = paste0("R", id))
    point    <- rbind(point,    cbind(key, s$point))
    interval <- rbind(interval, cbind(key, s$interval))
    diagn    <- rbind(diagn,    cbind(key, t(s$diag)))
    write.csv(point,    file.path(out_dir, "point_estimates.csv"),    row.names = FALSE)
    write.csv(interval, file.path(out_dir, "interval_estimates.csv"), row.names = FALSE)
    write.csv(diagn,    file.path(out_dir, "diagnostics.csv"),        row.names = FALSE)
    tab_int <- s$interval                        # CP with a fixed number of decimals
    cp <- grep("CP$", names(tab_int))
    tab_int[cp] <- lapply(tab_int[cp], function(x) sprintf("%.*f", cp_digits, x))
    say(cat(sprintf("\n==== n = %d, m = %d, scheme R%d ====\n", n, m, id)),
        cat("\nPoint estimation\n"),    print(s$point, digits = 3, row.names = FALSE),
        cat("\nInterval estimation\n"), print(tab_int, digits = 3, row.names = FALSE),
        cat("\nDiagnostics\n"),         print(round(s$diag, 3)))
  }
  say(cat(sprintf("\nFINISHED (total time %s)\n", hms(round(proc.time()[3] - start)))), screen = TRUE)
  invisible(list(point = point, interval = interval, diagnostics = diagn))
}

## ---- 4. Run -----------------------------------------------------------------
if (!exists("verbose")) verbose <- FALSE         # TRUE: print all tables on the screen
results <- run_simulation(verbose = verbose, block = 50)
