// ============================================================================
// Neural Network Models for Group Testing Data
// File: neural_network.cpp
// Last updated: December 31, 2026
//
// Description:
//   initialize_parameters_cpp(): Draws the network weights and initializes
//                                biases to zero.
//
//   objective(): Computes the unweighted training objective H used to screen
//                candidate updates.
//
//   train_network(): Runs full-batch gradient updates and selects the eligible
//                    network with the highest validation log-likelihood.
// ============================================================================

// load_core() compiles this file with group_testing.cpp for loglik_cpp().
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
                   double rate, int epochs, List initial) {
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
    if (epoch == 0 || h > h0) {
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
