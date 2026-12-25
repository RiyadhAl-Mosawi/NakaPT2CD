# NakaPT2CD

R package and simulation code for classical and Bayesian inference of the loss-based
process capability index S'pmk for the Nakagami distribution under progressive
type-II censoring: maximum likelihood and maximum product of spacings (EM algorithm),
Tierney-Kadane approximation and robust adaptive Metropolis sampling.

## Installation
Needs R, a C++ compiler (Rtools on Windows) and the package `Rcpp`.

```r
install.packages("remotes")
remotes::install_github("https://github.com/RiyadhAl-Mosawi/NakagamiPTIIC-PCI")
```

Or install `dist/NakaPT2CD_2.0.0.tar.gz` with
`install.packages("NakaPT2CD_2.0.0.tar.gz", repos = NULL, type = "source")`.

## Example
```r
library(NakaPT2CD)
set.seed(1)
spec <- c(L = 0.4, U = 10.4, T = 1, gamma = 1)
r <- c(rep(0, 23), 6)                 # censoring scheme, n = 30, m = 24
y <- rpt2c_naka(1.75, 1.25, r)
em_fit(y, r, "LK", spec)$est          # MLE of nu, xi and S'pmk
em_fit(y, r, "PS", spec)$est          # MPSE
```

## Reproducing the results of the paper
Install the package first. Each script writes its output to the working folder.

| Folder | Script | Content |
|---|---|---|
| `simulation` | `Nakagami_Simulation.R` | Simulation study (output in `SimulationResults`) |
| `simulation` | `Nakagami_Colab.ipynb` | The same study in Google Colab (R runtime) |
| `optimal_censoring` | `Optimal_Schemes.R` | Information-based, quantile-based and Bayesian criteria |
| `optimal_censoring` | `Optimal_RealData.R` | The criteria for the conductor data (calls `Optimal_Schemes.R`) |
| `application` | `Goodness_of_Fit.R` | Fitted distributions, CDF plot and contour plot |
| `application` | `Real_Data_Analysis.R` | Estimates, intervals, Q-Q plot and MCMC plots |

The simulation script uses the first parameter set by default. For the second one, change the
line in Section 1 to `para <- c(nu = 0.75, xi = 2)`, set another folder, e.g.
`out_dir <- "Results_Set2"`, before running the script.

The C++ code is in `src/NakagamiPT2C.cpp`. The outputs reported in the paper are in `results/`.

## License
GPL (>= 3)
