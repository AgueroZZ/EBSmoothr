# EBSmoothr

`EBSmoothr` provides empirical Bayes smoothers for Gaussian observations with
L-GP, Matern SPDE, binary Markov, and scale-mixture-of-exponentials priors. It
supports known observation standard errors through `ebnm`-compatible interfaces
for `flashier` as well as a lightweight `eb_smoother()` wrapper that can
estimate one common scalar noise standard deviation when `s = NULL`.

## Installation

```r
install.packages("pak")
pak::pak("AgueroZZ/EBSmoothr")
```

To install a specific release tag:

```r
pak::pak("AgueroZZ/EBSmoothr@v0.5.0")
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

## Development

```r
devtools::load_all()
devtools::test()
```
