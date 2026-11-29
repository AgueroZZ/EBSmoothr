# EBSmoothr

`EBSmoothr` provides empirical Bayes smoothers for Gaussian observations with
L-GP, Matern SPDE, binary Markov, scale-mixture-of-exponentials, and
shape-constrained B-spline priors. It supports known observation standard errors
through `ebnm`-compatible interfaces for `flashier` as well as a lightweight
`eb_smoother()` wrapper that can estimate one common scalar noise standard
deviation when `s = NULL`.

## Installation

```r
install.packages("pak")
pak::pak("AgueroZZ/EBSmoothr")
```

To install a specific release tag:

```r
pak::pak("AgueroZZ/EBSmoothr@v0.6.2")
```

## Continuous smoothers

- `ebnm_LGP_generator()` for one-dimensional local Gaussian-process smoothing
  (global polynomial coefficients estimated by empirical Bayes by default;
  exact closed-form inference under `link = "identity"`).
- `ebnm_Matern_generator()` for one- or two-dimensional Matern SPDE smoothing
  via `fmesher` (zero-mean prior `intercept = FALSE` by default across all
  links; set `intercept = TRUE` to estimate a scalar intercept by empirical
  Bayes). Supports `link = "identity"` (`exact`, `laplace`), `"softplus"`, and
  `"log"` (`fisher_pql`, `laplace`).
- `eb_smoother()` as a lightweight front-end that delegates to the `ebnm`
  generators when `s` is supplied and estimates one common scalar noise SD when
  `s = NULL`.
- `krige_GP()`, `krige_flash()`, and `flash_ebnm_data()` for prediction and
  uncertainty quantification at new locations, and `flash_greedy_init_smooth()`
  for initialized rank-one greedy factors in `flashier`.

## Binary Markov and non-negative priors

- `ebnm_binary_markov()` fits an ordered stationary two-state Markov chain prior
  (`BinaryMarkov(flip_prob, pi1)`) with exact forward-backward inference and an
  exact `ebnm` interface.
- `ebnm_scale_exponential()` fits a point-mass plus scale-mixture-of-exponentials
  non-negative `ebnm` prior.

## Variational empirical Bayes regression and shape-constrained splines

- `veb_reg()` and `veb_reg_generator()` fit empirical Bayes linear regression
  `x = Phi %*% theta + eps` (`eps_i ~ N(0, s_i^2)`) across `ebnm` coefficient
  prior families (`"point_normal"`, `"normal"`, `"scale_normal"` / `"ash"`,
  `"point_exponential"`, and `"scale_exponential"`) via exact variational EM (Kim et al.,
  2024), returning curve-level `posterior` moments alongside coefficient-level
  `coef` moments.
- `ebnm_bspline_nn()` / `ebnm_bspline_nn_generator()` fit smooth non-negative
  B-spline curves via `veb_reg(x, s, Phi = bspline_basis(t, df))`.
- `ebnm_bspline_unimodal_ms()` / `ebnm_bspline_unimodal_ms_generator()` fit
  smooth, non-negative, strictly unimodal B-spline curves via multiscale
  step-cone dictionaries (`unimodal_step_matrix()`) and `veb_reg()`.

## Development

```r
devtools::load_all()
devtools::test()
```
