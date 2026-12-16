# arma.panel.ife

<img src="man/figures/logo.png" align="right" width="140" alt="arma.panel.ife logo" />

`arma.panel.ife` provides estimation, inference and joint order selection for
short ARMA panels with interactive effects. It implements the methods in
*Likelihood and Order Selection for ARMA Dynamics in Panel Models with
Interactive Effects* by Jushan Bai and Pablo Mones (2026).

Version **0.2.0** supports strictly exogenous regressors in estimation and
model selection, with autoregressive dynamics in either the outcome or the
idiosyncratic disturbance.

## Installation

```r
install.packages("remotes")  # Once, if needed
remotes::install_github("pablomones/arma.panel.ife")
library(arma.panel.ife)
packageVersion("arma.panel.ife")
```

The required dependencies are installed automatically. After upgrading an
already loaded package, restart R before loading the new version.

## Functions

| Function | Purpose |
| --- | --- |
| `estimate_qmle()` | Gaussian quasi-maximum likelihood estimation and inference |
| `estimate_gmm()` | GMM with a supplied positive-definite weight or identity weight |
| `estimate_gmm_efficient()` | GMM with a constructed efficient weight |
| `select_model_order_qmle()` | Joint selection of AR order, MA order and factor count by QMLE |
| `select_model_order_gmm()` | Joint selection by GMM with a common weight across candidates |

All five functions accept `AR_dynamics = "y"` or `"u"` and optional `X`.
`Y` is an `N` by `T` matrix, with individuals in rows and dates in columns.
For one regressor, `X` can be an `N` by `T` matrix. For `k` regressors, supply
an `N` by `T` by `k` array. The functions require finite data without missing
values.

## Choosing the dynamic specification

For `AR_dynamics = "y"` (the default), the equation from date `p + 1` is

$$
y_{it}=\sum_{s=1}^p\phi_s y_{i,t-s}+\delta_t+\lambda_i'f_t+
x_{it}'\beta+\varepsilon_{it}+\sum_{s=1}^q\theta_s\varepsilon_{i,t-s}.
$$

For `AR_dynamics = "u"`, the decomposition is

$$
y_{it}=\widetilde\delta_t+\lambda_i'\widetilde f_t+x_{it}'\beta+
\widetilde u_{it},\qquad
\widetilde u_{it}=\sum_{s=1}^p\phi_s\widetilde u_{i,t-s}+
\varepsilon_{it}+\sum_{s=1}^q\theta_s\varepsilon_{i,t-s}.
$$

The MA convention uses a plus sign. Initial observations are retained in
estimation. Regressor histories enter the initial-condition and loading
projections. Under `"u"`, the direct regressor effect is included at every
observed date. See `?estimate_qmle` for the parameterization and initial conditions.

## Example: disturbance dynamics with a regressor

This small example has ARMA(1,1) disturbances and no factors (`r = 0`).
Positive values of `r` include interactive effects.

```r
set.seed(47)
N <- 200L
TT <- 7L
burn <- 200L
phi <- -0.5
theta <- -0.75

X <- matrix(rnorm(N * TT), N, TT)
eps <- matrix(rnorm(N * (burn + TT)), N, burn + TT)
u <- matrix(0, N, burn + TT)
for (tt in 2:ncol(u)) {
    u[, tt] <- phi * u[, tt - 1L] + eps[, tt] + theta * eps[, tt - 1L]
}
Y <- X + u[, burn + seq_len(TT)]

fit <- estimate_qmle(
    Y, X = X, p = 1, q = 1, r = 0, AR_dynamics = "u",
    n_starts = 2, seed = 123, verbose = FALSE
)
summary(fit)
fit$coef$beta
fit$inference_diagnostics
```

For outcome dynamics, pass `AR_dynamics = "y"` to the same estimator with
data appropriate to that equation. Omitting `X` fits a model without regressors.

The main reported factor quantities use the normalized stacked system.
For disturbance dynamics, `fit$levels` contains normalized factors and loading
quantities in levels, their covariance and standard errors when available,
and time-effect point estimates. `fit$V_hat` is an asymptotic covariance;
the estimator covariance is `fit$V_hat / N`.

## Model selection

Each candidate is a triple `(p, q, r)`. A small comparison using the same data is:

```r
selected <- select_model_order_qmle(
    Y, X = X, AR_dynamics = "u",
    candidates = list(c(1, 0, 0), c(1, 1, 0)),
    kappa = 1, n_starts = 2, seed = 123, verbose = FALSE
)
c(p = selected$p_hat, q = selected$q_hat, r = selected$r_hat)
selected$results
```

The criterion is fitted loss plus `kappa * d * log(N) / N`. Without
regressors, `d` is the covariance parameter count. With `k` regressors,

$$
d_X(p,q,r)=d(p,q,r)+k+(p+r)kT.
$$

The additional terms count slopes and complete-history projections for
initial conditions and loadings. The same count applies to `"y"` and `"u"`.
The `T` profiled time effects are common to candidates and are omitted from
the penalty. With regressors, `results` also reports `d_cov` and `d_regressors`.

## GMM and compatibility

Use `estimate_gmm()` for a supplied or identity weight, and
`estimate_gmm_efficient()` to construct the efficient weight. Version 0.2.0
removes the public `efficient_weight` argument from `estimate_gmm()`.

Efficient GMM requires `N > m`, where `m = T * (T + 1) / 2` without
regressors and `m = T * (T + 1) / 2 + k * T^2` with regressors, as well as
the required rank and positive-definiteness checks. A Hansen test is reported
only when its conditions hold. GMM selection uses a common identity or supplied
weight across candidates; it does not automatically construct an efficient weight.

By default, `stationary = TRUE` constrains the AR dynamics. Use
`stationary = FALSE` to allow unit or explosive roots within `phi_bound`.
`invertible` similarly controls the MA restriction through `theta_bound`.
Optimization uses numerical gradients; QMLE inference uses analytical derivatives.
The defaults are `factr = 1e7` for estimation and model selection and
`start_factr = 1e7` for MA initialization. QMLE defaults to
`hessian_type = "obs"`; `"info"` and `"both"` remain available.
Multiple starts and convergence and inference diagnostics remain relevant.

## Help and citation

```r
?estimate_qmle
?select_model_order_qmle
citation("arma.panel.ife")
```

Changes are recorded in [NEWS.md](NEWS.md). Report issues through the
[issue tracker](https://github.com/pablomones/arma.panel.ife/issues).

License: GPL-3 (GNU General Public License version 3).
