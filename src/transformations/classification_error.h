// Row k gives the assignment probabilities conditional on latent class k.
class classification_error: public transformations {

public:

  bool modal;
  arma::vec weights, denominator;
  arma::mat posterior, assigned, weighted, weighted_assigned, D;
  arma::mat dposterior, dD;
  arma::vec ddenominator;

  void evaluate(const arma::mat& probabilities) {
    posterior = probabilities;
    assigned = posterior;
    if(modal) {
      assigned.zeros();
      for(arma::uword s=0; s < posterior.n_rows; ++s) {
        assigned(s, posterior.row(s).index_max()) = 1.0;
      }
    }
    weighted = posterior.each_col() % weights;
    if(modal) weighted_assigned = assigned.each_col() % weights;
    denominator = arma::sum(weighted, 0).t();
    D = weighted.t() * assigned;
    D.each_col() /= denominator;
  }

  void transform(arguments_optim& x) {
    evaluate(arma::reshape(x.transparameters.elem(indices_in), weights.n_elem,
                           indices_in.n_elem / weights.n_elem));
    x.transparameters.elem(indices_out) = arma::vectorise(D);
  }

  void directional(const arma::mat& dp) {
    // Both factors in the cross-product vary for proportional assignment.
    // The modal assignment is locally constant within each response pattern.
    ddenominator = dp.t() * weights;
    if(modal) {
      dD = dp.t() * weighted_assigned;
    } else {
      arma::mat half = weighted.t() * dp;
      dD = half + half.t();
    }
    dD -= D.each_col() % ddenominator;
    dD.each_col() /= denominator;
  }

  void dtransform(arguments_optim& x) {
    dposterior = arma::reshape(x.dtransparameters.elem(indices_in),
                               posterior.n_rows, posterior.n_cols);
    directional(dposterior);
    x.dtransparameters.elem(indices_out) = arma::vectorise(dD);
  }

  arma::mat input_gradient(const arma::mat& T) const {
    arma::mat G = assigned * T.t();
    G.each_row() -= arma::sum(T % D, 1).t();
    if(!modal) G += posterior * T;
    return G;
  }

  void update_grad(arguments_optim& x) {
    arma::mat T = arma::reshape(x.grad.elem(indices_out), D.n_rows, D.n_cols);
    T.each_col() /= denominator;
    arma::mat G = input_gradient(T);
    G.each_col() %= weights;
    x.grad.elem(indices_in) += arma::vectorise(G);
  }

  void update_dgrad(arguments_optim& x) {
    arma::mat T = arma::reshape(x.grad.elem(indices_out), D.n_rows, D.n_cols);
    T.each_col() /= denominator;
    arma::mat dT = arma::reshape(x.dgrad.elem(indices_out), D.n_rows, D.n_cols);
    dT -= T.each_col() % ddenominator;
    dT.each_col() /= denominator;
    arma::mat dG = input_gradient(dT);
    dG.each_row() -= arma::sum(T % dD, 1).t();
    if(!modal) dG += dposterior * (T.t() + T);
    dG.each_col() %= weights;
    x.dgrad.elem(indices_in) += arma::vectorise(dG);
  }

  void jacobian(arguments_optim& x) {
    const arma::uword S = posterior.n_rows, K = posterior.n_cols;
    jacob.zeros(K*K, S*K);
    for(arma::uword c=0; c < K; ++c) {
      for(arma::uword k=0; k < K; ++k) {
        jacob.submat(k+c*K, k*S, k+c*K, (k+1)*S-1) =
          ((assigned.col(c) - D(k,c)) % weights / denominator(k)).t();
        if(!modal) {
          jacob.submat(k+c*K, c*S, k+c*K, (c+1)*S-1) +=
            weighted.col(k).t() / denominator(k);
        }
      }
    }
  }

  // Change per extra observation of each pattern, holding parameters fixed.
  arma::mat frequency_derivatives() const {
    const arma::uword K = posterior.n_cols;
    arma::mat result(posterior.n_rows, K*K);
    for(arma::uword c=0; c < K; ++c) {
      for(arma::uword k=0; k < K; ++k) {
        result.col(k+c*K) = posterior.col(k) % (assigned.col(c) - D(k,c)) /
          denominator(k);
      }
    }
    return result;
  }

  void outcomes(arguments_optim& x) {
    matrices = {D};
    names_matrices = {"classification_error"};
  }

};

classification_error* choose_classification_error(const Rcpp::List& setup) {
  std::vector<arma::uvec> inputs = setup["indices_in"], outputs = setup["indices_out"];
  arma::vec weights = setup["weights"];
  if(inputs.size() != 1 || outputs.size() != 1 || weights.is_empty() ||
     inputs[0].is_empty() || inputs[0].n_elem % weights.n_elem != 0 ||
     !weights.is_finite() || arma::any(weights < 0)) {
    Rcpp::stop("Invalid classification-error transformation inputs.");
  }
  const arma::uword K = inputs[0].n_elem / weights.n_elem;
  if(outputs[0].n_elem != K*K) Rcpp::stop("Invalid classification matrix dimensions.");
  std::unique_ptr<classification_error> transform(new classification_error());
  transform->indices_in = inputs[0];
  transform->indices_out = outputs[0];
  transform->weights = weights;
  transform->modal = Rcpp::as<bool>(setup["modal"]);
  return transform.release();
}
