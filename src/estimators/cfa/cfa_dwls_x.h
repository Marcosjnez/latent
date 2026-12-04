/*
 * Conditional diagonally weighted least squares. The vectors contain
 * intercepts or thresholds, regression slopes, and unique residual
 * covariance entries in the order of the sample statistics.
 */

class cfa_dwls_x: public estimators {

public:

  double loss, w;
  arma::uvec indices_model, indices_sample, off_diagonal;
  arma::vec sample, residuals, weights, W_residuals;

  void param(arguments_optim& x) {

    sample = x.transparameters.elem(indices_sample);
    residuals = sample-x.transparameters.elem(indices_model);
    W_residuals = weights % residuals;

  }

  void F(arguments_optim& x) {

    loss = w*0.5*arma::dot(residuals, W_residuals);
    x.f += loss;

  }

  void G(arguments_optim& x) {

    x.grad.elem(indices_sample) += w*W_residuals;
    x.grad.elem(indices_model) -= w*W_residuals;

  }

  void dG(arguments_optim& x) {

    arma::vec dresiduals = x.dtransparameters.elem(indices_sample)-
      x.dtransparameters.elem(indices_model);
    arma::vec W_dresiduals = weights % dresiduals;
    x.dgrad.elem(indices_sample) += w*W_dresiduals;
    x.dgrad.elem(indices_model) -= w*W_dresiduals;

  }

  void outcomes(arguments_optim& x) {

    (void)x;
    // The independence model estimates the slopes and has diagonal errors.
    arma::vec residuals_indep = sample.elem(off_diagonal);
    double loss_indep = 0.5*arma::dot(weights.elem(off_diagonal),
                                      arma::square(residuals_indep));
    doubles.assign(7, 0.0);
    doubles[0] = loss;
    doubles[1] = loss_indep;
    matrices.resize(1);
    matrices[0] = residuals;

  }

};

cfa_dwls_x* choose_cfa_dwls_x(const Rcpp::List& estimator_setup) {

  std::vector<arma::uvec> indices = estimator_setup["indices"];
  arma::vec weights = estimator_setup["weights"];
  arma::uvec off_diagonal = estimator_setup["off_diagonal"];
  double w = estimator_setup["w"];
  if(indices.size() != 2L || weights.is_empty() ||
     indices[0].n_elem != weights.n_elem || indices[1].n_elem != weights.n_elem) {
    Rcpp::stop("cfa_dwls_x requires matching model, sample and weight vectors.");
  }
  if(!std::isfinite(w) || w <= 0.0 || !weights.is_finite() ||
     arma::any(weights < 0.0) || arma::any(off_diagonal >= weights.n_elem)) {
    Rcpp::stop("cfa_dwls_x received invalid weights or covariance indices.");
  }
  cfa_dwls_x* myestimator = new cfa_dwls_x();
  myestimator->indices_model = indices[0];
  myestimator->indices_sample = indices[1];
  myestimator->weights = weights;
  myestimator->off_diagonal = off_diagonal;
  myestimator->w = w;
  return myestimator;

}
