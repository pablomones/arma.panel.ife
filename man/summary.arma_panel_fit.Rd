\name{summary.arma_panel_fit}
\alias{summary.arma_panel_fit}
\alias{print.arma_panel_fit}
\alias{print.summary.arma_panel_fit}
\title{Display Estimates and Inference for an ARMA Panel Fit}
\description{Summarize or print a fitted ARMA panel model.}
\usage{
\method{summary}{arma_panel_fit}(object, ...)
\method{print}{arma_panel_fit}(x, ...)
\method{print}{summary.arma_panel_fit}(x,
  digits = max(3L, getOption("digits") - 3L), ...)
}
\arguments{
\item{object}{An object returned by an ARMA panel estimator.}
\item{x}{A fitted object or its summary, as appropriate.}
\item{digits}{Number of significant digits used for display.}
\item{...}{Additional arguments; passed to the summary print method when printing a fit.}
}
\value{The summary method returns an object of class
\code{summary.arma_panel_fit} with \code{coefficients} for the AR, MA and
regressor slopes, \code{all_coefficients} for the full reported vector,
convergence information, objective value, and an eligible Hansen test if
available. Print methods display the result and return their input invisibly.}
\details{Coefficient tables report estimates, standard errors, normal test
statistics and p-values when inference is available. Consult the fit's
\code{inference_diagnostics} when standard errors are missing.
For disturbance dynamics, the additional factor quantities in levels are
available separately through \code{fit$levels}.}
\seealso{\code{\link{estimate_qmle}}, \code{\link{estimate_gmm}},
\code{\link{estimate_gmm_efficient}}}
