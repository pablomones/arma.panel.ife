\name{arma.panel.ife-package}
\alias{arma.panel.ife-package}
\alias{arma.panel.ife}
\docType{package}
\title{ARMA Dynamics in Panel Models with Interactive Effects}
\description{Estimation, inference, and joint selection of autoregressive order,
moving-average order, and factor count for short panels with interactive effects.}
\details{The estimators and selectors support strictly exogenous regressors and
either autoregressive dynamics in the outcome (\code{AR_dynamics = "y"}, the
default) or ARMA dynamics in the idiosyncratic disturbance
(\code{AR_dynamics = "u"}). The package implements methods developed in Bai
and Mones (2026), \emph{Likelihood and Order Selection for ARMA Dynamics in
Panel Models with Interactive Effects}. Use \code{citation("arma.panel.ife")}
for the reference.}
\seealso{\code{\link{estimate_qmle}}, \code{\link{estimate_gmm}},
\code{\link{estimate_gmm_efficient}}, \code{\link{select_model_order_qmle}},
\code{\link{select_model_order_gmm}}}
\keyword{package}
