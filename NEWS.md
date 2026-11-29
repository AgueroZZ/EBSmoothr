# EBSmoothr 0.6.2

## Changes and bug fixes

- `veb_reg()`: streamlined `prior_family` to the five prior families with exact
  closed-form coordinate CAVI E-steps and exact closed-form variational-EM
  M-steps following Kim, Wang, Carbonetto & Stephens (2024)—`"point_normal"`,
  `"normal"`, `"normal_scale_mixture"` (aliases `"scale_normal"`, `"ash"`),
  `"point_exponential"`, and `"scale_exponential"`—removing the heuristic
  black-box pseudo-data fallback.
- `veb_reg()` and `ebnm_scale_exponential()`: replaced large-`t` inverse-CDF
  `qnorm()` truncated-normal draws with Robert (1995)'s exact exponential
  accept-reject sampler, eliminating catastrophic cancellation when a basis
  column has tiny positive observation weight near a missing boundary.
- `veb_reg()` and `ebnm_scale_exponential()`: eliminated floating-point
  cancellation in posterior variances, log-likelihoods, and orthogonal-design
  log-likelihood conversions at very small `s` (e.g. `s = 1e-8`), computed exact
  sign `lfsr` for shifted `scale_exponential` (`mode != 0`), and canonicalized
  `normalmix` component ordering (`g_init`) on entry.

# EBSmoothr 0.6.1

## Bug fixes

- `veb_reg()`: `posterior_sampler` now draws unobserved coordinates (`G_{jj} = 0`,
  such as B-spline basis functions wholly inside a missing-data gap) directly
  from the fitted prior `g` rather than a normal moment match, preserving
  non-negativity and exact prior support.
- `veb_reg()`: replaced the global-max diagonal Gram check (`1e-12 * max(diag(G))`)
  and hardcoded active-column / scale floors (`1e-12`, `1e-6`) with pairwise
  cosine orthogonality (`|G_{jk}| <= 1e-12 * sqrt(G_{jj} G_{kk})`) and
  scale-equivariant `g_diag > 0` checks.
- `veb_reg()`: removed the unconditional all-zero override in the generic `ebnm`
  backend so fits always stay inside `prior_family` (e.g. `point_mass` with
  non-zero `mode`, `flat`) and match `fix_g = TRUE` round-trips; added `"npmle"`
  and automatic `mode`/`scale` signature handling for `"flat"`, `"point_mass"`,
  and `"generalized_binary"`.
- `veb_reg()`: computed exact curve-level `posterior$lfsr` on single-column rows
  (including `Phi = I` and diagonal designs) and non-negative/one-sided basis
  expansions, accepted 1-component `gammamix` priors, and aligned the final
  variational E-step with `fitted_g` so `posterior_sampler` matches
  `posterior$mean` even when stopped early (e.g. `maxiter = 1`).

# EBSmoothr 0.6.0

## New features

- `veb_reg()` and `veb_reg_generator()`: general variational empirical Bayes
  linear regression engine (following Kim, Wang, Carbonetto & Stephens, 2024)
  with an `ebnm`-compatible interface (`x`, `s`, `Phi`, `prior_family`,
  `mode`, `scale`, `g_init`, `fix_g`, `output`). Supports native closed-form
  variational EM for `"point_normal"`, `"normal"`, `"normal_scale_mixture"`
  (aliases `"scale_normal"`, `"ash"`), `"point_exponential"`, and
  `"scale_exponential"`, as well as a generic colored-CAVI backend for any
  other `ebnm` prior family or custom `ebnm`-style function. Handles missing
  observations (`s = Inf`) natively and returns both curve-level `posterior`
  moments on `Phi %*% theta` and coefficient-level `coef` moments on `theta`.
- `bspline_basis()`, `ebnm_bspline_nn()`, and `ebnm_bspline_nn_generator()`:
  non-negative B-spline structured-EBNM solver implemented as a direct one-line
  call to `veb_reg(x, s, Phi = B, prior_family = "point_exponential")`.
- `unimodal_step_matrix()`, `ebnm_bspline_unimodal_ms()`, and
  `ebnm_bspline_unimodal_ms_generator()`: strictly unimodal non-negative
  B-spline structured-EBNM solver that evaluates `veb_reg()` across dyadic
  multiscale step-spline dictionaries `Phi_{m0}^{ms} = B %*% T_{m0}^{ms}`
  (`m0 = 1..M`) under a uniform mode prior `p(m0) = 1 / M`.

# EBSmoothr 0.5.0

Major refactor, dependency cleanup, and tighter defaults.

## Breaking changes

- Removed obsolete `INLA` and `inlabru` backends (`backend = "inla"`,
  `"inla_pc"`, `"inlabru"`), `INLA::inla.qinv` selected-inverse calls,
  `Additional_repositories`, and `INLA`/`inlabru` from `Suggests`.
- Removed `LaplacesDemon` from `Imports`; posterior sampling now draws
  directly from the cached sparse CHOLMOD Cholesky precision factor.
- Removed PC-prior regularization (`pc.penalty`) across Matern, L-GP, and TMB.
- Removed random/flat priors on fixed effects (`beta_prec`, `betaprec >= 0`).
  Only two `beta` modes remain: `"fixed"` and `"empirical_bayes"`.
  `LGP_setup()` now defaults to `betaprec = -1` (empirical-Bayes `beta`) and
  errors cleanly on `betaprec >= 0`.
- For Matern smoothers (`ebnm_Matern_generator()`, `eb_smoother(family = "matern")`),
  the default across all links (`identity`, `softplus`, `log`) is now a zero-mean
  prior (`intercept = FALSE`, i.e., `beta = 0` fixed). Pass `intercept = TRUE`
  to estimate the scalar intercept by empirical Bayes, or `beta_fixed` to fix
  it to a custom value.
- Supported links are now `c("identity", "softplus", "log")` only (`"logit"`
  and `"probit"` removed). Matern backends are `c("auto", "exact", "fisher_pql", "laplace")`
  only (`"laplace_fisher"`, `"laplace_r"`, and `"laplace_tmb"` removed).
- Removed `Constant()`, point-mass reference wrappers, `matern_objective_breakdown()`,
  `spatial_scores()`, `spatial_scores_permutation()`, `spatial_select()`, and
  dead 0.3.x log-space binary Markov helpers. Replaced the monolithic
  `eb_smoother()` implementation with a lightweight wrapper delegating to the
  `ebnm` generators (or learning one common noise SD when `s = NULL`).

## Improvements

- `ebnm_LGP_generator()` with `link = "identity"` (and `eb_smoother(family = "lgp", link = "identity")`)
  now uses an exact closed-form Gaussian solver with internal scale
  normalization, profiled generalized least squares for `beta`, analytical
  marginal-likelihood gradient wrt `theta`, and dense Cholesky conditional
  inference/sampling without TMB `MakeADFun` or iterative Step B optimization.
- Matern `fisher_pql` now defaults to `pql_inner_iter = 20L` (early-stopping at
  `max|delta_eta| <= 1e-4`) and threads `range_max` into its internal exact
  Gaussian Step A subproblems.

# EBSmoothr 0.4.2

## New features

- `flash_greedy_init_smooth()` gains `basis = "wavelet"`, for loadings with
  jumps or narrow features (e.g. 0/1 loadings) that a few splines cannot
  follow. It starts from the unrestricted rank-one alternating least squares
  (flashier's default algorithm, with the function's own seed and starts) and
  then alternates a wavelet-denoised loading step
  (`smashr::smash.gaus()` on the least-squares values of the loading, with
  their standard errors) with the least-squares score step, for up to
  `wavelet_maxiter = 10` iterations or until the scaled loading changes by at
  most `wavelet_tol = 1e-3`. Needs the smashr package (Suggests).

# EBSmoothr 0.4.1

## Breaking changes

- `ebnm_binary_markov()` now estimates the marginal probability `pi1` of
  state one by default, together with the switching probability `flip_prob`.
  The previous behaviour (symmetric prior, only `flip_prob` estimated) is
  `ebnm_binary_markov(x, s, pi1 = 0.5)`.

## New features

- The binary Markov prior is now a stationary two-state chain with marginal
  probability `pi1` and switching probability `flip_prob`
  (`BinaryMarkov(flip_prob, pi1 = 0.5)`); transition probabilities are
  `p01 = flip_prob / (2 * (1 - pi1))` and `p10 = flip_prob / (2 * pi1)`, so
  state zero and state one can have different frequencies and run lengths.
  `pi1 = 0.5` recovers the previous symmetric prior and `flip_prob = 0.5` the
  iid model. `BinaryMarkov()` objects also report `p01`, `p10` and the
  expected run length of each state; `flip_prob` keeps its meaning,
  `P(theta_i != theta_{i-1})`.
- With both parameters free, the search uses L-BFGS-B from several starts,
  including the symmetric empirical-Bayes fit, so the marginal likelihood is
  never below the symmetric fit's. A single free parameter (`flip_prob` or
  `pi1`) uses `optimize()` with the interval endpoints checked, as before.
- `ebnm_binary_markov()` gains `g_init`, `fix_g` and `output`, and can be
  passed directly to flashier as an `ebnm_fn`. `s = Inf` (for example a time
  point with no observations) is an uninformative observation and `s = 0` an
  observed state. `output` restricts the returned components; `lfsr` is the
  posterior probability of state zero.
- Inference uses a scaled forward-backward recursion in probability space,
  several times faster than the previous log-space version. The posterior
  transition table and the posterior sampler are vectorized.
- `ebnm_scale_exponential()`: a non-negative `ebnm` solver whose prior is a
  point mass plus a mixture of exponentials on a grid of scales (weights fit
  by `mixsqp`), the non-negative analogue of
  `ebnm::ebnm_normal_scale_mixture()`. It nests `ebnm_point_exponential()` and
  can be used as `ebnm_fn` in flashier for non-negative or semi-non-negative
  factorizations. Likelihoods and posterior moments use a Mills-ratio
  continued fraction, so they stay accurate when the noise is much larger than
  the prior scale, where `ebnm_point_exponential()` loses precision. `mixsqp`
  is a new import.

# EBSmoothr 0.3.6

## Bug fixes

- `ebnm_Matern_generator()`: the exact Gaussian backend (`link = "identity"`) now bounds
  the range it searches, by default at 20 times the diameter of the locations (new
  argument `range_max`; `Inf` restores the old unbounded search). Far beyond the domain
  the field is numerically constant, the marginal likelihood is flat in the range, and the
  SPDE precision becomes numerically singular: the log-likelihood could no longer be
  evaluated reliably (the Cholesky factorization failed or returned values that changed by
  tens of nats with a 0.05% change in sigma), and BFGS stopped there. Inside flashier the
  next update warm-started from that point, so the factor stayed trapped. On a
  sparse heart-valve LVMI matrix (130 months x 256 patients, zero-mean Matern mean factor)
  this cost 106 nats of ELBO; with the bound the fit reaches the optimum found from other
  starts. With a finite bound the optimizer is L-BFGS-B, and starts beyond the bound are
  moved onto it. Fits whose optimum lies inside the bound are unchanged (checked on the
  MACS CD4 and PBC bilirubin fits).
- New argument `restart` (default `FALSE`): when `g_init` supplies a range or sigma, also
  optimize from the default start and keep the larger log marginal likelihood. With the
  range bound it made no difference in the cases checked, and it doubles the cost of each
  call.

# EBSmoothr 0.3.5

## New features

- `flash_greedy_init_smooth()` gains `sign_constraints`, for non-negative (or
  non-positive) priors such as `ebnm::ebnm_point_exponential()` scores in a
  semi-non-negative factorization. It takes one value per dimension of the data (rows,
  then columns; `1` non-negative, `-1` non-positive, `0` free), as in flashier's
  `flash_greedy_init_default()`. flashier derives these from `ebnm_fn` but passes them
  only to its own default initialization, so they must be given explicitly, e.g.
  `function(f) flash_greedy_init_smooth(f, x = t, sign_constraints = c(0, 1))`. As in
  flashier, each update's entries of the wrong sign are set to zero. On the non-smooth
  dimension this is the exact constrained least-squares step, and each random start is
  tried with both signs of its curve. On the smooth dimension the curve is clipped after
  each step, which leaves the basis and can increase the RSS; the start then keeps its
  best iterate. With constraints the returned vectors are not sign-normalized. Without
  them (`NULL`, the default, or `c(0, 0)`), the output is identical to 0.3.4.
  Unconstrained starts can have the wrong sign for such a prior, which sets them to
  zero and stops greedy early: on a 16 x 16,319 gene-expression matrix with
  point-exponential scores, greedy stopped at 2 factors without the constraint and
  reached the requested 10 with it.

# EBSmoothr 0.3.4

## New features

- `flash_greedy_init_smooth()` is an initialization function for
  `flashier::flash_greedy()` (pass it as `init_fn`) for sparse, irregularly sampled
  data. It starts each new greedy factor from the rank-one alternating least-squares fit
  to the observed entries of the current residuals, like flashier's default
  `flash_greedy_init_default()`, but with the loading (or, with `smooth_dim = 2`, the
  factor) restricted to a low-dimensional basis: natural splines (`basis = "ns"`,
  `df = 4` basis functions including the constant, by default), intercept and slope
  (`"linear"`) or a constant (`"constant"`, solved in closed form), from 10 random
  starts (`nstarts`), keeping the one with the smallest RSS. It uses no prior,
  noise variance or penalty, and leaves missing entries out. The basis restricts only
  the starting values; flashier then updates the factor with the priors in `ebnm_fn` as
  usual. With the unrestricted default, a column observed once is fit exactly whatever
  the loading, and on sparse data the start can put almost all of the factor on a few
  such columns. The restriction makes this less likely but does not rule it out. Nothing
  changes unless the function is passed as `init_fn`.
- `splines` (a base R package) is now in Imports.

# EBSmoothr 0.3.3

## Bug fixes

- The L-GP fits (`ebnm_LGP_generator()` on its TMB path, and
  `eb_smoother(family = "lgp")`) now take the posterior precision of the
  coefficients from TMB's automatic-differentiation Hessian (`ff$he()`) instead of
  a finite-difference one (`numDeriv::hessian()`). The finite-difference Hessian of
  this quadratic objective could come out indefinite, and the Cholesky
  factorization then failed with "leading principal minor of order k is not
  positive". This happened when a coefficient's mode sat just above numDeriv's
  zero tolerance: its step shrank to about 1e-6 and the second difference was lost
  to rounding. It was hit in a flashier greedy step on the MACS CD4 data. The AD
  Hessian is exact and about 70 times faster, so L-GP fits with many knots are
  faster too. Posterior means and fitted hyperparameters are unchanged. Posterior
  variances change only by the old finite-difference error, and so does the
  log-likelihood reported with `fix_g = TRUE`, which is computed from the same
  Hessian.
- `numDeriv` is no longer a dependency.

# EBSmoothr 0.3.2

## New features

- `krige_GP()` evaluates a fitted L-GP or Matern smoother at new locations and
  returns the posterior mean, SD and a pointwise credible interval (optionally the
  full covariance). The fitted hyperparameters are plugged in, and the prior's fixed
  effects (the Matern intercept `beta0`, the L-GP global polynomial) are included:
  held at their fitted value under empirical Bayes, integrated over when
  `beta_prec` is set. Two methods:
  - `method = "analytical"` krige with the continuous process the prior
    approximates (Matern covariance with `nu = alpha - d/2` and
    `kappa = sqrt(8 nu) / range`; for the L-GP a p-fold integrated Wiener process
    with diffusion variance `exp(-theta)`), conditioned on the fitted posterior at
    the observed locations;
  - `method = "fem"` evaluate the prior's own finite representation (Matern finite
    elements, L-GP local polynomial basis).
  Both reproduce the fit at the observed locations. As the L-GP knots, or the Matern
  mesh, get denser the two methods agree. Identity link with known standard errors only.
- In 1-d the analytical Matern uses, by default, the Matern with Neumann boundary
  conditions at the ends of the mesh (`boundary = "neumann"`, computed by the method of
  images, or its cosine series for very long ranges). This is the process EBSmoothr's
  1-d finite elements converge to, since their natural boundary conditions are Neumann;
  the stationary Matern (`boundary = "stationary"`, the only option in 2-d) differs from
  it within about one range of the ends.
- `krige_flash()` is a lightweight wrapper for flashier fits: from a flash object,
  the setup and the new locations it returns the posterior mean of every factor there,
  optionally normalized to match `flashier::ldf()`.
- `flash_ebnm_data()` rebuilds the data `x`, standard errors `s` and fitted prior `g`
  of one factor of a (backfitted) flash object, for use with `krige_GP()`.
- `LGP_setup()` now attaches its locations, knots and `p` as attribute
  `"lgp_design"`. Setups created with earlier versions still fit, but `krige_GP()`
  and `krige_flash()` need the attribute.

# EBSmoothr 0.3.1

## Bug Fixes

- The TMB hyperparameter fits in `ebnm_LGP_generator()` carried `log_noise` as a
  free outer parameter even though those fits set `learn_noise = 0L`, so the
  objective did not depend on it: the gradient in that coordinate was exactly
  zero and the objective exactly flat. A singular direction of that kind is
  hostile to BFGS, whose curvature update is skipped whenever `y' s = 0`, and it
  left the line search free to wander. Both calls now pass
  `map = list(log_noise = factor(NA))`, matching what the fixed-beta branch
  already did. The equivalent calls in `.fit_lgp_unknown_noise()` are
  deliberately untouched: that path sets `learn_noise = 1L`, where `log_noise`
  is a real parameter and is read back as the fitted noise SD.

- The inner hyperparameter optimizer moved from `optim(method = "BFGS")` to
  `nlminb()` in `ebnm_LGP_generator()` and `.fit_lgp_unknown_noise()` (six call
  sites). BFGS was both slower and unreliable on these objectives. On the
  Canadian-weather L-GP problem, across five data scales and two `betaprec`
  conventions, BFGS returned a point 7.4e3 nats short of the optimum at one
  scale and missed the optimum at 3 of 5 scales under `betaprec = -1`; supplying
  a warm start did not rescue it (5 of 9 warm-start configurations were still
  wrong, by up to 1.9 nats). `nlminb` found the optimum in all 24 configurations
  tested, with 1.7-2.3x fewer objective evaluations and 2.7-3.5x lower wall
  time per call.

- The inner optimizer's return code was previously discarded. A non-converged
  inner solve now raises a warning naming the `nlminb` code and message.

- `ebnm_Matern_generator(setup = )` and `eb_smoother(setup = )` rejected any
  setup whose `alpha` differed from the argument default of 2, so a setup built
  with `Matern_setup(alpha = 3)` could only be used by repeating `alpha = 3` at
  the call site. `alpha` is now inherited from the setup whenever the caller
  does not supply it; an explicitly supplied `alpha` that contradicts the setup
  is still an error. This was latent before 0.3.0, when `alpha = 2` was the only
  order the native backends accepted.

## Behaviour Changes

- The cold-start value for the L-GP log-precision `theta` is now keyed to the
  scale of the data, `-2 * log(sd(x))`, instead of being fixed at 0. `theta` is
  a log precision, so the optimum moves by `-2 * log c` when the data are
  rescaled by `c`; a fixed start left the optimizer a distance to cover that
  grew like `2 * log c`. Only the identity link is affected, and only when no
  `g_init` is supplied -- an explicit `g_init$scale`, and therefore every
  warm-started call such as `flash_backfit(warmstart = TRUE)`, is unchanged.
  Cold-start fits of the same data may now land on a slightly different (never
  worse) optimum than in 0.3.0.

## Notes

- These changes were prompted by a diagnosis of non-convergence in
  `flashier` + `ebnm_LGP_generator()` EBFPCA fits. The dominant cause of that
  non-convergence is separate and is *not* addressed here: with
  `LGP_setup(betaprec = 0)` the improper flat prior on the `pX` fixed effects
  makes the L-GP marginal likelihood non-equivariant under rescaling,
  `logL(c x, c s) = logL(x, s) - (n - pX) log c`, so inflating a loading's gauge
  (`l -> c l`, `f -> f / c`, which leaves `L F'` exactly unchanged) raises the
  EBMF ELBO by `pX * log c` without bound. Use `LGP_setup(betaprec = -1)`, which
  profiles the fixed effects out by maximizing the marginal likelihood rather
  than integrating them under an improper prior, to make the ELBO gauge-flat.

# EBSmoothr 0.3.0

## New Features

- Matern mesh construction, the observation projector, and the SPDE FEM
  matrices now come from `fmesher` instead of `INLA`. `INLA` moved from
  `Imports` to `Suggests` and is needed only for the cross-checking
  `backend = "inla"` and `backend = "inlabru"` fits, which now fail with an
  actionable message when it is absent. All native backends (`"exact"`,
  `"laplace"`, `"laplace_fisher"`, `"fisher_pql"`) run with no `INLA`
  installation at all. Meshes, projectors and precisions are bit-identical to
  the ones the previous `INLA`-built setups produced.

- `alpha` is no longer restricted to 2. The FEM precision is assembled natively
  for any integer `alpha > d / 2` (up to 8) from the binomial expansion of the
  Lindgren-Rue-Lindstrom recursion,

      Q = tau^2 * sum_{k=0}^{alpha} choose(alpha, k) kappa^(2 (alpha - k)) G_k,

  with `G_0 = C`, `G_1 = G` and `G_k = G C^{-1} G_{k-1}`. This covers the exact,
  Laplace, Fisher and PQL backends, including the TMB objective, which
  previously accepted `alpha = 2` only. `INLA`'s own `spde2` model supports
  `alpha <= 2`, so `alpha >= 3` is not available through the `"inla"` backend.
  Fractional `alpha` is rejected explicitly rather than silently mis-handled: it
  would need a rational SPDE approximation, which is not implemented.

## Bug Fixes

- The exact learned-noise Matern fit could walk into a hyperparameter corner
  where `kappa -> 0` makes the FEM precision numerically rank deficient. The
  implied prior is then improper and the marginal likelihood unbounded, while
  `1 / noise_sd^2` grows large enough to destroy every significant digit of the
  sufficient statistics; the optimizer chased the resulting garbage and returned
  a nonsensical fit with `noise_sd` underflowed to ~1e-69. Objective evaluations
  are now checked against the rigorous bound
  `loglik <= -n/2 log(2 pi) - sum(log(s))`, which follows from
  `A Q^{-1} A' + D >= D`, and rejected when they exceed it. Previously this was
  caught only by accident, when the Cholesky factorization happened to fail
  first.

## Internal

- Removed `.matern_spde_direct_ctx()`, `.matern_spde_precision_direct()` and
  `.matern_spde_template_with_direct_ctx()`. `Matern_setup()` now stores a
  `matern_fem` object (also exposed as `setup$fem`); `setup$spde_template` keeps
  the old name for compatibility and holds the same object. Setups saved by
  earlier versions are upgraded in place by `.validate_matern_setup()`.

- `.with_quiet_inla_defaults()`, which monkey-patches the `INLA` namespace, is
  no longer called from `Matern_setup()`, `.build_mesh_A()` or the per-iteration
  exact objective; it is confined to the `inla` and `inlabru` fit functions.

# EBSmoothr 0.2.6

## New Features

- Added `BinaryMarkov()` and `ebnm_binary_markov()` for an exact ordered
  intron/exon model with symmetric state transitions. The solver supports a
  fixed transition probability or empirical-Bayes numerical search using exact
  marginal-likelihood evaluations, and returns forward-backward state
  marginals, pairwise transition posteriors, a Viterbi path, and exact posterior
  samples. Because the likelihood need not be concave, the numerical search is
  not guaranteed to find the global maximizer. A flip probability of `0.5`
  reduces exactly to the iid Bernoulli(0.5) binary baseline, so the same solver
  covers both the symmetric Markov model and its equal-probability iid limit.
- Added opt-in PC prior support for L-GP smoothers through
  `pc.penalty = list(scale = c(anchor, alpha))` or the explicit alias
  `pc.penalty = list(latent_scale = c(anchor, alpha))`. The prior is placed on
  the latent process standard deviation `sigma_u = exp(-theta / 2)` with
  `P(sigma_u > anchor) = alpha`; omitting `alpha` defaults to `0.5`.
- The L-GP PC prior is available through both `ebnm_LGP_generator()` and
  `eb_smoother(family = "lgp")`, including fixed-noise and learned-noise L-GP
  fits. The prior contributes to the optimized L-GP objective and returned fits
  include `pc_penalty`, `log_likelihood_pc_prior_theta`, and PC-specific
  `prior_family` labels.

## Validation

- Added L-GP tests confirming that the PC prior affects fitted latent scale and
  posterior smoothness in the expected direction across anchor and alpha
  choices, and that `ebnm_LGP_generator()` and `eb_smoother()` agree for the
  same prior specification.

# EBSmoothr 0.2.5

## Performance

- Sped up the sparse SPD factorization used across Matern and L-GP Laplace
  objectives. `.factorize_spd()` now lets CHOLMOD choose supernodal
  factorization (several times faster than the previous simplicial-only path
  on 2D meshes), reuses cached symbolic analyses through numeric-only
  refactorization when the sparsity pattern repeats across hyperparameter
  evaluations, and computes log-determinants directly from the factor instead
  of materializing the triangular factor with `Matrix::expand()`. The cache
  size is controlled by `options(EBSmoothr.spd_factor_cache_max = 30L)`.
- Stationary Matern SPDE precisions are now assembled directly from the
  template's `M0`/`M1`/`M2` matrices with a precomputed aligned sparsity
  pattern instead of calling `INLA::inla.spde2.precision()` on every
  hyperparameter evaluation (~75x faster per precision build). Non-stationary
  or non-standard templates automatically fall back to INLA.
- Exact Gaussian Matern objectives now precompute the data-side sufficient
  statistics (`A'WA`, `A'Wx`, `A'W1`, and scalar moments) once per
  hyperparameter optimization instead of once per objective evaluation.
  Learned-noise fits cache unit-noise statistics and rescale them per
  evaluation.
- The Fisher-PQL loop now stops early when the linear predictor change drops
  below `pql_tol` instead of always running `pql_inner_iter` passes.
  `fisher_pql_diagnostics$inner_iterations` now reports the number of passes
  actually executed and the new `max_inner_iter` field reports the cap.

## Validation

- Added regression tests asserting the direct SPDE precision assembly matches
  `INLA::inla.spde2.precision()` and that the factorization cache returns
  correct log-determinants and solves across repeated and distinct sparsity
  patterns.
- Updated stale test expectations that still assumed non-identity
  `backend = "auto"` resolves to `laplace_fisher`; since 0.2.4 the auto policy
  routes log and softplus links to `fisher_pql` (these tests were failing
  before the 0.2.5 changes).
- Benchmarked the fisher_pql path against TMB `laplace_fisher` on 2D log and
  softplus problems; fisher_pql remains several times faster at all tested
  sizes, so the auto backend policy is unchanged.

# EBSmoothr 0.2.4

## Improvements

- Changed non-identity Matern `backend = "auto"` to use `backend =
  "fisher_pql"` for log and softplus links.
- Exposed the public `pql_inner_iter` argument for Matern Fisher-PQL fits in
  both `ebnm_Matern_generator()` and `eb_smoother()`. The default remains
  three pseudo-Gaussian exact Step A updates.
- Fixed non-identity initialization for Matern and L-GP fits so log and
  softplus links initialize beta by matching the response-scale mean, keep
  latent prior scales on the linear-predictor scale, and initialize learned
  observation noise on the raw response scale.
- Made the experimental softplus Matern `backend = "inlabru"` use explicit
  prior semantics: known-noise fits no longer synthesize a PC prior when
  `pc.penalty = NULL`, while learned-noise fits require an explicit
  `pc.penalty` with `range`, `sigma`, and `noise` entries.
- Changed inlabru primary `log_likelihood` reporting to the package's manual
  Laplace objective evaluated at the inlabru fitted parameters, retaining raw
  inlabru/INLA marginal likelihood as a diagnostic field.
- Added internal exact-Gaussian learned-noise Matérn support for fixed
  per-observation noise scales, enabling future Fisher-PQL pseudo-response
  fits with `s_i = noise_sd * noise_scale_i`.
- Added non-identity Matern `backend = "fisher_pql"`, which uses three
  Fisher/PQL pseudo-Gaussian exact Matern Step A updates by default and reports
  a Fisher/Laplace score evaluated at the final PQL mode. This score is an
  approximate PQL-mode diagnostic, not a true re-optimized original-model
  Laplace marginal likelihood.
- Added latent linear-predictor posterior summaries as `posterior_eta` for
  Matern Laplace-style fits, enabling direct diagnostics on the latent
  `eta` scale.

## Validation

- Added targeted tests for no-PC known-noise inlabru fits, explicit PC-prior
  handling, learned-noise prior validation, and comparable likelihood
  reporting.
- Added regression tests for the exact learned-noise noise-scale path,
  including unit-scale equivalence and heteroskedastic objective checks.
- Added Fisher-PQL backend tests covering pseudo-response construction,
  known-noise and learned-noise dispatch, Step A mode checks against an R
  sparse reference solve, PQL-mode likelihood reporting, and small-case
  agreement with Laplace backends.

# EBSmoothr 0.2.1

## Improvements

- Added a selected-inverse posterior variance path for large sparse Matérn
  precision matrices when the required sparsity pattern is covered.
- Made Matérn Laplace public backends TMB-or-error: `backend = "laplace"` and
  `backend = "laplace_fisher"` no longer silently fall back to the internal R
  reference implementation.
- Made Matérn log-link Step A multistart construction strictly respect
  `matern_n_starts`, including known-noise fits where `matern_n_starts = 1`
  now means exactly one start.

## Validation

- Added targeted tests for Matérn TMB-or-error backend semantics, internal
  `laplace_r` validation access, sparse selected-inverse posterior variance,
  and strict `matern_n_starts` behavior.

# EBSmoothr 0.2.0

## New Features

- Added softplus response-link support for L-GP and Matern smoothers on the
  Laplace backends.
- Added deterministic softplus posterior response moments under the marginal
  Gaussian Laplace approximation. These moments use fixed Gauss-Hermite
  quadrature and are designed to agree with `posterior_sampler()` in
  expectation without storing Monte Carlo noise.
- Added point-mass reference families to `eb_smoother()` and spatial scoring
  workflows, including `point_exponential`, `point_normal`, and
  `point_laplace`.

## Improvements

- Updated `eb_smoother()` and spatial scoring outputs to use reference-family
  terminology instead of the older nonspatial terminology where multiple
  reference families are supported.
- Added `loglik_reference` and `reference_fits` outputs while retaining
  `loglik_nonspatial` and `nonspatial_fits` as compatibility aliases.
- Added softplus backend selection support for observed and Fisher Laplace
  curvature where applicable.
- Updated package documentation and internal workflow vignettes for the new
  backend and reference-family semantics.

## Fixes

- Fixed softplus posterior variance reporting by replacing first-order
  delta-method approximations with deterministic Gaussian-transform moments.
- Fixed softplus Matern Laplace observation terms so the R implementation uses
  the softplus mean, gradient, and curvature instead of log-link formulas.
- Fixed the TMB softplus implementation to use an AD-safe stable expression.
- Added tests comparing softplus Gaussian moments against high-accuracy
  numerical integration and posterior sampler estimates.
