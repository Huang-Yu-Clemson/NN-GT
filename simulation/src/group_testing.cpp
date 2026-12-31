// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp14)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace Rcpp;

// ==========================================================
// Exact posterior E-step
// ==========================================================

namespace {
int checked_integer(double value, int lower, int upper, const char* label) {
  if (!std::isfinite(value) || std::floor(value) != value ||
      value < lower || value > upper) {
    stop("%s contains an invalid size, value, or one-based index", label);
  }
  return static_cast<int>(value);
}

void check_probabilities(const NumericVector& values, const char* label) {
  for (double value : values) {
    if (!std::isfinite(value) || value < 0.0 || value > 1.0) {
      stop("%s must contain finite probabilities in [0, 1]", label);
    }
  }
}

struct Test {
  unsigned int members;
  double log_if_positive;
  double log_if_negative;
};
} // namespace

// Exact binary posterior for independent testing components.
// C: [component size, individual IDs ...].
// B: [number of tests, test row IDs ...].
// Z: [observed 0/1 result, test size, assay ID, individual IDs ...].
// se/sp: accuracy for each assay (stage), indexed by Z[, 3].
// Components must partition all individuals; every test belongs to one component.
// Return Ei[i] = P(Y_i = 1 | all observed tests in i's component, p, se, sp).
// This does not sample, change Y, consume RNG state, or store a Gibbs history.
// [[Rcpp::export]]
NumericVector EnumeratePosteriorEi(int N,
                                  NumericVector p,
                                  NumericMatrix C,
                                  NumericMatrix B,
                                  NumericMatrix Z,
                                  NumericVector se,
                                  NumericVector sp) {
  if (N <= 0 || p.size() != N) stop("p must contain N probabilities, with N > 0");
  if (C.nrow() == 0 || C.nrow() != B.nrow() || C.ncol() < 2 || B.ncol() < 2) {
    stop("C and B must have matching nonzero row counts and at least two columns");
  }
  if (Z.nrow() == 0 || Z.ncol() < 4 || se.size() == 0 || se.size() != sp.size()) {
    stop("Z, se, and sp have incompatible dimensions");
  }
  check_probabilities(p, "p");
  check_probabilities(se, "se");
  check_probabilities(sp, "sp");

  NumericVector Ei(N);
  std::vector<bool> individual_seen(N, false);
  std::vector<bool> test_seen(Z.nrow(), false);

  for (int r = 0; r < C.nrow(); ++r) {
    if (r % 256 == 0) checkUserInterrupt();
    const int ci = checked_integer(C(r, 0), 1, C.ncol() - 1, "C");
    const int bi = checked_integer(B(r, 0), 1, B.ncol() - 1, "B");
    // Enumeration grows exponentially. Current Dorfman components have ci = 4.
    if (ci > 20) stop("Exact enumeration is limited to 20 individuals per component");

    std::vector<int> ids(ci);
    std::vector<double> log_p(ci), log_q(ci);
    for (int j = 0; j < ci; ++j) {
      ids[j] = checked_integer(C(r, j + 1), 1, N, "C") - 1;
      if (individual_seen[ids[j]]) stop("Each individual must appear exactly once in C");
      individual_seen[ids[j]] = true;
      log_p[j] = std::log(p[ids[j]]);
      log_q[j] = std::log1p(-p[ids[j]]);
    }

    // Resolve test membership once per component, not once per configuration.
    std::vector<Test> tests;
    tests.reserve(bi);
    for (int t = 0; t < bi; ++t) {
      const int ti = checked_integer(B(r, t + 1), 1, Z.nrow(), "B") - 1;
      if (test_seen[ti]) stop("Each test must appear exactly once in B");
      test_seen[ti] = true;
      const int observed = checked_integer(Z(ti, 0), 0, 1, "Z result");
      const int size = checked_integer(Z(ti, 1), 1, Z.ncol() - 3, "Z test size");
      const int assay = checked_integer(Z(ti, 2), 1, se.size(), "Z assay") - 1;
      unsigned int mask = 0;
      for (int s = 0; s < size; ++s) {
        const int id = checked_integer(Z(ti, s + 3), 1, N, "Z individual") - 1;
        const auto found = std::find(ids.begin(), ids.end(), id);
        if (found == ids.end()) stop("A test contains an individual outside its C component");
        const unsigned int bit = 1u << std::distance(ids.begin(), found);
        if (mask & bit) stop("A test contains a repeated individual");
        mask |= bit;
      }
      const double log_pos = observed ? std::log(se[assay]) : std::log1p(-se[assay]);
      const double log_neg = observed ? std::log1p(-sp[assay]) : std::log(sp[assay]);
      tests.push_back(Test{mask, log_pos, log_neg});
    }

    const unsigned int combinations = 1u << ci;
    std::vector<double> log_weights(combinations);
    double max_log_weight = -std::numeric_limits<double>::infinity();
    for (unsigned int state = 0; state < combinations; ++state) {
      if (ci > 16 && state % 65536 == 0) checkUserInterrupt();
      double log_weight = 0.0;
      for (int j = 0; j < ci; ++j) {
        log_weight += (state & (1u << j)) ? log_p[j] : log_q[j];
      }
      for (const Test& test : tests) {
        log_weight += (state & test.members) ? test.log_if_positive : test.log_if_negative;
      }
      log_weights[state] = log_weight;
      max_log_weight = std::max(max_log_weight, log_weight);
    }
    if (!std::isfinite(max_log_weight)) {
      stop("Observed tests have zero probability under p, se, sp in component %d", r + 1);
    }

    // Log-sum-exp normalization also handles p = 0/1 and perfect assays.
    std::vector<double> positive_weight(ci, 0.0);
    double total_weight = 0.0;
    for (unsigned int state = 0; state < combinations; ++state) {
      const double weight = std::exp(log_weights[state] - max_log_weight);
      total_weight += weight;
      for (int j = 0; j < ci; ++j) {
        if (state & (1u << j)) positive_weight[j] += weight;
      }
    }
    for (int j = 0; j < ci; ++j) Ei[ids[j]] = positive_weight[j] / total_weight;
  }

  if (std::find(individual_seen.begin(), individual_seen.end(), false) != individual_seen.end()) {
    stop("C must include every individual exactly once");
  }
  if (std::find(test_seen.begin(), test_seen.end(), false) != test_seen.end()) {
    stop("B must include every test exactly once");
  }
  return Ei;
}

// ==========================================================
// Observed-data log-likelihood
// ==========================================================

// [[Rcpp::export]]
double loglik_cpp(NumericMatrix C,
                     NumericMatrix B,
                     NumericMatrix Z,
                     NumericVector p,
                     NumericVector Se,
                     NumericVector Sp,
                     IntegerVector k_test) {

  if (C.nrow() != B.nrow() || Se.size() != Sp.size()) stop("Invalid design");
  check_probabilities(p, "p");
  NumericVector prob_Z(k_test.size(), NA_REAL);
  for(int k_idx = 0; k_idx < k_test.size(); ++k_idx) {
    int k0 = k_test[k_idx] - 1;
    if (k0 < 0 || k0 >= C.nrow()) stop("Invalid component index");
    int group_size = checked_integer(C(k0, 0), 1, std::min(20, C.ncol()-1), "C");
    std::vector<int> ind(group_size);
    for (int i = 0; i < group_size; ++i) ind[i] = checked_integer(C(k0, i+1), 1, p.size(), "C") - 1;

    // ptemp
    std::vector<double> ptemp(group_size);
    for(int i = 0; i < group_size; ++i) ptemp[i] = p[ind[i]];

    int cj = group_size;
    int num_comb = 1 << cj;

    std::vector<double> prod_pi(num_comb, 1.0), SeSp(num_comb, 1.0);
    // prod_pi
    for(int i = 0; i < num_comb; ++i) {
      double pr = 1.0;
      for(int j = 0; j < cj; ++j)
        pr *= ((i>>j)&1) ? ptemp[j] : (1-ptemp[j]);
      prod_pi[i] = pr;
    }

    // SeSp
    int Bk = checked_integer(B(k0,0), 1, B.ncol()-1, "B");
    for(int t = 0; t < Bk; ++t) {
      int test_idx = checked_integer(B(k0,t+1), 1, Z.nrow(), "B") - 1;
      int Zd       = Z(test_idx,0);
      int Yid_size = checked_integer(Z(test_idx,1), 1, Z.ncol()-3, "Z");

      std::vector<int> Yid(Yid_size);
      for(int i=0;i<Yid_size;i++) Yid[i] = Z(test_idx, i+3)-1;

      // check the ind of Yid
      std::vector<int> id(Yid_size);
      for(int i=0;i<Yid_size;i++)
        id[i] = std::distance(ind.begin(),
                              std::find(ind.begin(), ind.end(), Yid[i]));

      if (std::find(id.begin(), id.end(), group_size) != id.end()) stop("Test outside its component");
      int spi = checked_integer(Z(test_idx,2), 1, Se.size(), "assay") - 1;
      for(int i = 0; i < num_comb; ++i) {
        bool Zt = false;
        for(int j : id) if((i>>j)&1) { Zt = true; break; }

        double factor;
        if(Zt)      factor = Zd ? Se[spi] : (1-Se[spi]);
        else        factor = Zd ? (1-Sp[spi]) : Sp[spi];

        SeSp[i] *= factor;
      }
    }

    double sum_p = 0.0;
    for(int i = 0; i < num_comb; ++i)
      sum_p += SeSp[i] * prod_pi[i];
    prob_Z[k_idx] = sum_p;
  }

  double out = 0.0;
  for (double v : prob_Z) out += std::log(v);
  return out;
}

// initialize_parameters translated from R to C++
static void initialize_parameters_cpp(
    int input_size,
    const IntegerVector& nodes,
    int layers,
    arma::field<arma::mat>& Ws,
    arma::field<arma::rowvec>& Bs) {
  Ws = arma::field<arma::mat>(layers);
  Bs = arma::field<arma::rowvec>(layers);

  // first layer: normal(sd = sqrt(1 / nodes[0]))
  Ws(0) = arma::randn(input_size, nodes[0]) * std::sqrt(1.0 / nodes[0]);
  Bs(0) = arma::rowvec(nodes[0], arma::fill::zeros);

  // subsequent layers: normal(sd = sqrt(2 / nodes[i-1]))
  for (int i = 1; i < layers; ++i) {
    Ws(i) = arma::randn(nodes[i-1], nodes[i]) * std::sqrt(2.0 / nodes[i-1]);
    Bs(i) = arma::rowvec(nodes[i], arma::fill::zeros);
  }
}

// Stable, unweighted H evaluated on the training logits, even for weighted updates.
static double objective(const arma::vec& logits, const arma::vec& target) {
  double h = 0.0;
  for (arma::uword i = 0; i < target.n_elem; ++i) {
    double z = logits[i];
    h += target[i] * z - std::max(z, 0.0) - std::log1p(std::exp(-std::abs(z)));
  }
  return h;
}

// [[Rcpp::export]]
List train_network(const arma::mat& X, const arma::vec& target,
                   const arma::vec& weights, const arma::mat& Xval,
                   NumericMatrix C, NumericMatrix B, NumericMatrix Z,
                   NumericVector se, NumericVector sp, IntegerVector nodes,
                   double rate, int epochs, List initial, bool screen) {
  const int layers = nodes.size();
  if (layers < 2 || nodes[layers-1] != 1 || target.n_elem != X.n_rows ||
      weights.n_elem != X.n_rows || X.n_cols != Xval.n_cols || epochs < 1)
    stop("Invalid network or training dimensions");
  arma::field<arma::mat> W(layers), A(layers+1), eta(layers), delta(layers);
  arma::field<arma::rowvec> b(layers);
  if (initial.size()) {
    W = as<arma::field<arma::mat>>(initial["weights"]);
    b = as<arma::field<arma::rowvec>>(initial["biases"]);
  } else {
    initialize_parameters_cpp(X.n_cols, nodes, layers, W, b);
  }
  auto best_W = W;
  auto best_b = b;
  IntegerVector groups = seq_len(B.nrow());
  double best_val = R_NegInf, h0 = 0, best_h = 0;
  int best_epoch = 0;
  A(0) = X;

  // Epoch zero is always eligible. The next forward pass evaluates the
  // preceding update, so screening requires no extra pass per epoch.
  for (int epoch = 0; epoch <= epochs; ++epoch) {
    if (epoch % 50 == 0) checkUserInterrupt();
    for (int j = 0; j < layers; ++j) {
      eta(j) = A(j) * W(j);
      eta(j).each_row() += b(j);
      if (j == layers-1) A(j+1) = 1.0 / (1.0 + arma::exp(-eta(j)));
      else A(j+1) = arma::clamp(eta(j), 0.0, arma::datum::inf);
    }
    const double h = objective(eta(layers-1).col(0), target);
    if (!std::isfinite(h)) stop("Non-finite training objective");
    if (epoch == 0) h0 = h;
    if (epoch == 0 || !screen || h > h0) {
      arma::mat val = Xval;
      for (int j = 0; j < layers; ++j) {
        val = val * W(j);
        val.each_row() += b(j);
        if (j == layers-1) val = 1.0 / (1.0 + arma::exp(-val));
        else val = arma::clamp(val, 0.0, arma::datum::inf);
      }
      NumericVector p(val.begin(), val.end());
      double score = loglik_cpp(C, B, Z, p, se, sp, groups);
      if (!std::isfinite(score)) stop("Non-finite validation likelihood");
      if (score > best_val) {
        best_epoch = epoch;
        best_val = score;
        best_h = h;
        best_W = W;
        best_b = b;
      }
    }
    if (epoch == epochs) break;
    // Full-batch cross-entropy gradient, including the sigmoid derivative.
    arma::vec p = A(layers).col(0);
    arma::vec q = arma::clamp(p, 1e-15, 1.0 - 1e-15);
    arma::vec grad = -(target % (1.0/q) - (1.0-target) % (1.0/(1.0-q)));
    delta(layers-1) = (grad % weights / X.n_rows) % (p % (1.0-p));
    for (int j = layers-2; j >= 0; --j) {
      delta(j) = (delta(j+1) * W(j+1).t()) % arma::conv_to<arma::mat>::from(eta(j) > 0);
    }
    for (int j = 0; j < layers; ++j) {
      W(j) -= A(j).t() * delta(j) * rate;
      b(j) -= arma::sum(delta(j), 0) * rate;
    }
  }
  return List::create(_["weights"] = best_W, _["biases"] = best_b,
                      _["epoch"] = best_epoch, _["validation"] = best_val,
                      _["initial_H"] = h0, _["selected_H"] = best_h);
}
