\name{NakaPT2CD}
\alias{NakaPT2CD}
\alias{rpt2c_naka}
\alias{logU}
\alias{spmk_fun}
\alias{spmk_grad}
\alias{E12}
\alias{em_fit}
\alias{tk_fit}
\alias{ram_mcmc}
\alias{mcmc_summary}
\title{Nakagami distribution under progressive type-II censoring}
\description{Functions for classical and Bayesian inference of (nu, xi) and of the index S'pmk.}
\usage{
rpt2c_naka(nu, xi, r)
logU(par, y, r, type)
spmk_fun(par, spec)
spmk_grad(par, spec)
E12(c1, c2, nu, xi)
em_fit(y, r, type, spec, tol = 1e-08, maxit = 5000L)
tk_fit(y, r, type, start, spec, q, c)
ram_mcmc(y, r, type, start, V0, spec, M, burn, target = 0.234,
  kap = 2/3, kap0 = 1)
mcmc_summary(ch, q, c, level = 0.95)
}
\arguments{
\item{nu, xi}{shape and scale parameters.}
\item{par}{the vector \code{c(nu, xi)}.}
\item{y}{ordered failure times.}
\item{r}{censoring scheme, of the same length as \code{y}.}
\item{type}{\code{"LK"} for the likelihood or \code{"PS"} for the product of spacings function.}
\item{spec}{the vector \code{c(L, U, T, gamma)}.}
\item{c1, c2}{truncation limits; \code{c2} may be \code{Inf}.}
\item{tol, maxit}{tolerance and maximum number of EM iterations.}
\item{start}{starting value \code{c(nu, xi)}.}
\item{q, c}{constants of the general entropy and LINEX loss functions.}
\item{V0}{variance-covariance matrix used for the initial proposal.}
\item{M, burn}{number of iterations and burn-in period.}
\item{target}{target acceptance rate.}
\item{kap, kap0}{step size \code{min(1, kap0 * i^(-kap))}.}
\item{ch}{matrix of draws, the element \code{chain} returned by \code{ram_mcmc}.}
\item{level}{credible level.}
}
\value{
\code{em_fit} returns a list with the estimates and standard errors of
(nu, xi, S'pmk), the information and covariance matrices and convergence
information. \code{tk_fit} returns a 3 x 3 matrix (rows nu, xi, S'pmk; columns
squared error, general entropy and LINEX loss). \code{ram_mcmc} returns the
retained draws and the acceptance rate, and \code{mcmc_summary} the Bayes
estimates, HPD intervals and effective sample sizes.
}
\examples{
set.seed(1)
spec <- c(0.4, 10.4, 1, 1)
r <- c(rep(0, 23), 6)
y <- rpt2c_naka(1.75, 1.25, r)
em_fit(y, r, "LK", spec)$est
em_fit(y, r, "PS", spec)$est
}
