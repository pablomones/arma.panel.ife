\name{select_model_order_gmm}
\alias{select_model_order_gmm}
\title{Joint Model Order Selection by a GMM Information Criterion}
\description{Jointly select AR order, MA order, and factor count using a penalized fitted loss.}
\usage{
select_model_order_gmm(Y, p_range = NULL, q_range = NULL, r_range = NULL, candidates = NULL, 
    kappa = 1, heteroskedastic = TRUE, W = NULL, n_starts = 15L, maxit = 3000L, 
    factr = 1e7, seed = NULL, verbose = TRUE, stationary = TRUE, invertible = TRUE, 
    phi_bound = 5, theta_bound = 5, ndeps = 1e-05, start_factr = 1e7, X = NULL, 
    AR_dynamics = "y")
}
\arguments{
\item{X}{Optional strictly exogenous regressors: a finite numeric
\eqn{N \times T} matrix for one regressor or an \eqn{N \times T \times k}
array for \eqn{k} regressors. Individual and time dimensions must match
\code{Y}. \code{NULL} selects a model without regressors.}
\item{Y}{Required finite numeric N by T matrix: individuals in rows, dates in columns. No missing values.}
\item{p_range}{Inclusive integer pair c(min, max) for AR orders; NULL searches feasible orders.}
\item{q_range}{Inclusive integer pair for MA orders; NULL searches feasible orders.}
\item{r_range}{Inclusive integer pair for factor counts; NULL searches feasible orders.}
\item{candidates}{Optional nonempty list of nonnegative integer triples \code{c(p, q, r)}. Named triples must have exactly the names \code{p}, \code{q}, and \code{r}. Overrides the three ranges. Explicit infeasible triples generate warnings but are still attempted.}
\item{kappa}{Positive penalty scalar or vector. Each candidate is fitted once for all penalties.}
\item{heteroskedastic}{Logical. If true, estimate \eqn{T-p+q} innovation variances; otherwise estimate one common innovation variance. Default is true.}
\item{W}{Optional finite symmetric positive-definite weighting matrix. Without regressors its dimension is \eqn{m \times m}, where \eqn{m=T(T+1)/2}. With regressors, \eqn{m=T(T+1)/2+kT^2}. \code{NULL} uses the identity matrix. In model selection one weight is shared by all candidates.}
\item{n_starts}{Positive integer number of optimization starts per candidate. Default is \code{15L}.}
\item{maxit}{Maximum optimizer iterations per run.}
\item{factr}{L-BFGS-B convergence tolerance factor. Default is \code{1e7}.}
\item{seed}{Optional random seed. Selection derives a seed per candidate. Calls may change the random-number state.}
\item{verbose}{Print progress. Default is \code{TRUE}.}
\item{stationary}{Logical. If \code{TRUE}, constrain AR reflection
coefficients to [-0.9999, 0.9999]. Use \code{FALSE} to allow unit and explosive
AR roots, subject to \code{phi_bound}.}
\item{invertible}{Logical. If \code{TRUE}, constrain MA reflection
coefficients to [-0.9999, 0.9999]. Otherwise use physical MA coefficients
subject to \code{theta_bound}, allowing noninvertible dynamics.}
\item{phi_bound}{Positive AR coefficient bound when stationary is FALSE.}
\item{theta_bound}{Positive MA coefficient bound when invertible is FALSE.}
\item{ndeps}{Positive numerical-gradient step used in optimization.}
\item{AR_dynamics}{Autoregressive specification: \code{"y"} (default)
places AR dynamics in the outcome; \code{"u"} places ARMA dynamics in the
idiosyncratic disturbance. See Details for the two equations.}
\item{start_factr}{Positive optimizer tolerance factor for MA starting values. Default is \code{1e7}.}
}
\details{
Only \code{Y} is required; restrict the search with \code{candidates} or order
ranges. The same \code{X} and \code{AR_dynamics} specification is passed to
every fitted candidate. The two model equations, initial conditions, and
regressor projections are described in \code{\link{estimate_qmle}}.
Without regressors, both representations use the same covariance search.
Automatic candidates satisfy \eqn{T \ge 2(p+q+r+1)-\min(p,q)}.

The information criterion is
\deqn{\mathrm{IC}_N=\widehat Q_N+\kappa d_X(p,q,r)\log(N)/N.}
Without regressors, \eqn{d_X=d(p,q,r)} is the covariance parameter count.
With \eqn{k} regressors,
\deqn{d_X(p,q,r)=d(p,q,r)+k+(p+r)kT.}
The additional parameters are \eqn{k} slopes, \eqn{pkT} initial-condition
projection coefficients and \eqn{rkT} loading projection coefficients.
This count applies to both dynamic specifications. The \eqn{T} profiled
time effects are common across candidates and excluded from the penalty.

Regressor history and fitted mean-design rank checks are candidate-specific.
Failed, nonconverged, rank-deficient, or covariance-invalid fits receive
infinite IC. If all candidates fail, the function stops.
Each candidate is fitted once for all \code{kappa} values; standard errors
are not computed.
The loss is the minimized GMM criterion. One common identity (default) or
supplied positive-definite weight is used for all candidates. Its dimension
is \eqn{m=T(T+1)/2} without regressors or \eqn{m=T(T+1)/2+kT^2} with regressors.
An efficient weight is not constructed automatically.
}
\value{For scalar kappa, a list with \code{p_hat}, \code{q_hat}, \code{r_hat},
\code{IC_min}, \code{d_selected}, \code{results} (orders, parameter counts, loss,
IC, and convergence), and \code{fit_diagnostics} (eligibility, seeds, optimizer
codes, covariance validity, warnings, bounds, and timings). For vector kappa,
a named list of these results, one per penalty.
 Additional fields are \code{Q_hat_min} and \code{weight_diagnostics}.
With regressors, additional fields are \code{has_regressors}, \code{k},
and \code{AR_dynamics}; both \code{results} and \code{fit_diagnostics}
include \code{d_cov} and \code{d_regressors}.
}


\examples{
set.seed(47)
X <- matrix(rnorm(320), nrow = 80, ncol = 4)
Y <- X + matrix(rnorm(320), nrow = 80, ncol = 4)
orders <- list(c(0, 0, 0), c(1, 0, 0))
selected <- select_model_order_gmm(Y, X = X, AR_dynamics = "u",
    candidates = orders, heteroskedastic = FALSE,
    kappa = 1, n_starts = 1, seed = 123, verbose = FALSE)
c(p = selected$p_hat, q = selected$q_hat, r = selected$r_hat)
selected$results
}
