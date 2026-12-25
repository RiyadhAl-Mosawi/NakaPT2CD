## =============================================================================
## Optimal_RealData.R : optimal censoring for the conductor data (n = 59, m = 20)
## Put Optimal_Schemes.R in the same folder. Output files start with "realdata_".
## =============================================================================
library(NakaPT2CD)
y <- c(6.545,9.289,7.543,6.956,6.492,5.459,8.120,4.706,8.687,2.997,
       8.591,6.129,11.038,5.381,6.958,4.288,6.522,4.137,7.459,7.495,
       6.573,6.538,5.589,6.087,5.807,6.725,8.532,9.663,6.369,7.024,
       8.336,9.218,7.945,6.869,6.352,4.700,6.948,9.254,5.009,7.489,
       7.398,6.033,10.092,7.496,4.531,7.974,8.799,7.683,7.224,7.365,
       6.923,5.640,5.434,7.937,6.515,6.476,6.071,10.491,5.923)
spec     <- c(L = 0.4, U = 10.4, T = 5.4, gamma = 1)       # as in the application section
planning <- list(em_fit(sort(y), rep(0, 59), "LK", spec)$est[1:2])   # complete-sample MLEs
n_set    <- 59; prop_set <- 20 / 59; prefix <- "realdata_"
source("Optimal_Schemes.R")
cat("Criteria at the optimal positions:\n"); print(signif(setNames(C_best, colnames(C)), 5))
