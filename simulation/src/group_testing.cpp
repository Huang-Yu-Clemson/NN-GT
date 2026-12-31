// ============================================================================
// Neural Network Models for Group Testing Data
// File: group_testing.cpp
// Last updated: December 31, 2026
//
// Description:
//   checked_integer(): Validates one-based indices and matrix dimensions.
//
//   check_probabilities(): Checks that all supplied probabilities are finite
//                          and in [0, 1].
//
//   EnumeratePosteriorEi(): Enumerates infection configurations to compute the
//                           exact posterior mean of each individual infection
//                           status.
//
//   loglik_cpp(): Evaluates the observed-data log-likelihood over the requested
//                 testing components.
// ============================================================================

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
// This calculation is deterministic and leaves the RNG state unchanged.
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

    std::vector<double> ptemp(group_size);
    for(int i = 0; i < group_size; ++i) ptemp[i] = p[ind[i]];

    int cj = group_size;
    int num_comb = 1 << cj;

    std::vector<double> prod_pi(num_comb, 1.0), SeSp(num_comb, 1.0);
    // Prior probability of each infection configuration.
    for(int i = 0; i < num_comb; ++i) {
      double pr = 1.0;
      for(int j = 0; j < cj; ++j)
        pr *= ((i>>j)&1) ? ptemp[j] : (1-ptemp[j]);
      prod_pi[i] = pr;
    }

    // Likelihood of all assay results given each configuration.
    int Bk = checked_integer(B(k0,0), 1, B.ncol()-1, "B");
    for(int t = 0; t < Bk; ++t) {
      int test_idx = checked_integer(B(k0,t+1), 1, Z.nrow(), "B") - 1;
      int Zd       = Z(test_idx,0);
      int Yid_size = checked_integer(Z(test_idx,1), 1, Z.ncol()-3, "Z");

      std::vector<int> Yid(Yid_size);
      for(int i=0;i<Yid_size;i++) Yid[i] = Z(test_idx, i+3)-1;

      // Convert individual IDs to positions within this component.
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
