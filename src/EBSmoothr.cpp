#include <TMB.hpp>

// List of sparse matrices, used to pass the FEM basis G_0 = C, G_1, ..., G_alpha
// for an arbitrary integer SPDE smoothness order.
template<class Type>
struct LOSM_t : vector<Eigen::SparseMatrix<Type> > {
  LOSM_t(SEXP x) {
    (*this).resize(LENGTH(x));
    for (int i = 0; i < LENGTH(x); i++) {
      SEXP sm = VECTOR_ELT(x, i);
      (*this)(i) = tmbutils::asSparseMatrix<Type>(sm);
    }
  }
};

template<class Type>
Type softplus(Type x)
{
  return logspace_add(Type(0), x);
}

template<class Type>
Type objective_function<Type>::operator() ()
{
  DATA_INTEGER(model_id);          // 0: L-GP, 1: Matern

  if (model_id == 0) {
    // --------------------
    // data
    // --------------------
    DATA_VECTOR(x);                // observed
    DATA_VECTOR(s);                // known sd (length n)
    DATA_SPARSE_MATRIX(X);         // global design (n x pX)
    DATA_SPARSE_MATRIX(B);         // local design  (n x pB)
    DATA_SPARSE_MATRIX(P);         // penalty precision (pB x pB), SPD
    DATA_SCALAR(logPdet);          // log det(P), precomputed
    DATA_INTEGER(link_id);         // 0: identity, 1: exp-link, 2: softplus-link
    DATA_INTEGER(learn_noise);     // 0: use known s, 1: learn one common noise SD

    // --------------------
    // parameters
    // --------------------
    PARAMETER(theta);              // scalar; controls U prior scale
    PARAMETER_VECTOR(U);           // length pB
    PARAMETER_VECTOR(beta);        // length pX
    PARAMETER(log_noise);          // scalar log common noise SD when learn_noise = 1

    // --------------------
    // linear predictor
    // --------------------
    vector<Type> eta = X * beta + B * U;

    // apply link
    vector<Type> mu = eta;
    if (link_id == 1) {
      mu = exp(eta);
    } else if (link_id == 2) {
      for (int i = 0; i < eta.size(); i++) {
        mu(i) = softplus(eta(i));
      }
    }

    vector<Type> noise_sd = s;
    if (learn_noise == 1) {
      noise_sd.setConstant(exp(log_noise));
    }

    // --------------------
    // likelihood: x ~ N(mu, s^2)
    // --------------------
    Type ll = sum(dnorm(x, mu, noise_sd, true));

    // --------------------
    // prior on U: Gaussian with precision exp(theta) * P
    // --------------------
    Type lp = Type(0);

    int pB = P.cols();
    if (pB > 0) {
      vector<Type> PU = P * U;
      Type UPU = (U * PU).sum();

      lp += -Type(0.5) * exp(theta) * UPU;
      lp += Type(0.5) * (Type(pB) * theta + logPdet) -
        Type(0.5) * Type(pB) * log(Type(2.0) * M_PI);
    }

    return -(ll + lp);
  }

  if (model_id == 1) {
    // --------------------
    // data
    // --------------------
    DATA_VECTOR(x);                // observed
    DATA_VECTOR(s);                // known sd (length n)
    DATA_SPARSE_MATRIX(A);         // observation projector (n x n_spde)
    DATA_STRUCT(G, LOSM_t);        // FEM basis: G(0) = C, G(1) = G, ..., G(alpha)
    DATA_VECTOR(fem_binom);        // choose(alpha, k) for k = 0, ..., alpha
    DATA_SCALAR(matern_alpha);     // integer SPDE smoothness order, alpha > d/2
    DATA_INTEGER(matern_d);        // spatial dimension
    DATA_INTEGER(link_id);         // 0: identity, 1: exp-link, 2: softplus-link
    DATA_INTEGER(learn_noise);     // 0: use known s, 1: learn one common noise SD

    // --------------------
    // parameters
    // --------------------
    PARAMETER(log_range);
    PARAMETER(log_sigma);
    PARAMETER_VECTOR(w);           // latent SPDE weights
    PARAMETER_VECTOR(beta);        // scalar intercept, kept as vector for mapping
    PARAMETER(log_noise);          // scalar log common noise SD when learn_noise = 1

    Type nll = Type(0);

    // --------------------
    // Matern SPDE precision for integer alpha:
    // Q = tau^2 * sum_{k=0}^{alpha} choose(alpha, k) kappa^(2 (alpha - k)) G_k
    // --------------------
    int alpha_int = G.size() - 1;
    Type d_type = Type(matern_d);
    Type nu = matern_alpha - d_type / Type(2.0);
    Type log_kappa = Type(0.5) * log(Type(8.0) * nu) - log_range;
    Type log_tau =
      Type(0.5) * (
        lgamma(nu) -
        lgamma(matern_alpha) -
        (d_type / Type(2.0)) * log(Type(4.0) * M_PI) -
        Type(2.0) * nu * log_kappa -
        Type(2.0) * log_sigma
      );
    Type tau2 = exp(Type(2.0) * log_tau);

    Eigen::SparseMatrix<Type> Q =
      G(0) * (fem_binom(0) * exp(Type(2.0 * alpha_int) * log_kappa));
    for (int k = 1; k <= alpha_int; k++) {
      Q += G(k) * (fem_binom(k) * exp(Type(2.0 * (alpha_int - k)) * log_kappa));
    }
    Q *= tau2;

    // --------------------
    // likelihood: x ~ N(mu, s^2)
    // --------------------
    vector<Type> eta = A * w;
    for (int i = 0; i < eta.size(); i++) {
      eta(i) += beta(0);
    }

    vector<Type> mu = eta;
    if (link_id == 1) {
      mu = exp(eta);
    } else if (link_id == 2) {
      for (int i = 0; i < eta.size(); i++) {
        mu(i) = softplus(eta(i));
      }
    }
    vector<Type> noise_sd = s;
    if (learn_noise == 1) {
      noise_sd.setConstant(exp(log_noise));
    }
    nll -= sum(dnorm(x, mu, noise_sd, true));

    // --------------------
    // latent GMRF prior
    // --------------------
    nll += density::GMRF(Q)(w);

    return nll;
  }

  Rf_error("Unsupported model_id in the EBSmoothr TMB objective.");
  return Type(0);
}
