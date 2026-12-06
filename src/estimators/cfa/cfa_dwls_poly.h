/*
 * Author: Marcos Jimenez
 * email: m.j.jimenezhenriquez@vu.nl
 * Modification date: 22/08/2026
 */

/*
 * Confirmatory factor analysis for ordinal variables
 * (diagonally weighted least-squares)
 *
 * The discrepancy function compares sample and model-implied polychoric
 * correlations and standardized thresholds. With observed predictors, the
 * conditional moment vector also includes the standardized probit slopes
 * and can use predictor-adjusted Yule associations.
 */

class cfa_dwls_poly: public estimators {

public:

  double loss, w;
  arma::uvec indices_S, indices_Shat, indices_taus, indices_tauhat;
  arma::uvec indices_slopes, indices_slopehat;
  arma::uvec correlations, thresholds, slopes;
  arma::mat S, Shat, dShat, dS, residuals, W, W_residuals;
  arma::vec taus, tauhat, dtaus, dtauhat, threshold_residuals,
    w_thresholds, W_threshold_residuals;
  arma::vec slope_residuals, w_slopes, W_slope_residuals;

  void param(arguments_optim& x) {

    Shat = arma::reshape(x.transparameters(indices_Shat), W.n_rows, W.n_cols);
    S = arma::reshape(x.transparameters(indices_S), W.n_rows, W.n_cols);
    tauhat = x.transparameters(indices_tauhat);
    taus = x.transparameters(indices_taus);

    residuals = S-Shat;
    W_residuals = W % residuals;
    threshold_residuals = taus-tauhat;
    W_threshold_residuals = w_thresholds % threshold_residuals;
    if(!slopes.is_empty()) {
      slope_residuals = x.transparameters(indices_slopes)-x.transparameters(indices_slopehat);
      W_slope_residuals = w_slopes % slope_residuals;
    }

  }

  void F(arguments_optim& x) {

    loss = w*0.5*(
      arma::accu(residuals % W_residuals)+
      arma::accu(threshold_residuals % W_threshold_residuals)+
      arma::dot(slope_residuals, W_slope_residuals)
    );

    x.f += loss;

  }

  void G(arguments_optim& x) {

    x.grad.elem(indices_S) += w*arma::vectorise(W_residuals);
    x.grad.elem(indices_Shat) += w*arma::vectorise(-W_residuals);
    x.grad.elem(indices_taus) += w*W_threshold_residuals;
    x.grad.elem(indices_tauhat) += -w*W_threshold_residuals;
    if(!slopes.is_empty()) {
      x.grad.elem(indices_slopes) += w*W_slope_residuals;
      x.grad.elem(indices_slopehat) -= w*W_slope_residuals;
    }

  }

  void dG(arguments_optim& x) {

    dShat = arma::reshape(x.dtransparameters(indices_Shat), W.n_rows, W.n_cols);
    dS = arma::reshape(x.dtransparameters(indices_S), W.n_rows, W.n_cols);
    dtauhat = x.dtransparameters(indices_tauhat);
    dtaus = x.dtransparameters(indices_taus);

    arma::vec dthreshold_residuals = dtaus-dtauhat;
    arma::vec W_dthreshold_residuals =
      w_thresholds % dthreshold_residuals;

    x.dgrad.elem(indices_S) +=
      w*arma::vectorise(W % dS-W % dShat);
    x.dgrad.elem(indices_Shat) +=
      w*arma::vectorise(W % dShat-W % dS);
    x.dgrad.elem(indices_taus) += w*W_dthreshold_residuals;
    x.dgrad.elem(indices_tauhat) += -w*W_dthreshold_residuals;
    if(!slopes.is_empty()) {
      arma::vec dslope_residuals = x.dtransparameters(indices_slopes)-
        x.dtransparameters(indices_slopehat);
      arma::vec W_dslope_residuals = w_slopes % dslope_residuals;
      x.dgrad.elem(indices_slopes) += w*W_dslope_residuals;
      x.dgrad.elem(indices_slopehat) -= w*W_dslope_residuals;
    }

  }

  void outcomes(arguments_optim& x) {

    (void)x;

    arma::mat residuals_indep = S;
    if(slopes.is_empty()) residuals_indep.diag().zeros();
    arma::mat W_residuals_indep = W % residuals_indep;

    // Both thresholds and predictor slopes are saturated in the independence model.
    double loss_indep =
      0.5*arma::accu(residuals_indep % W_residuals_indep);
    double loss_sat = 0.00;

    doubles.resize(7);
    doubles[0] = loss;
    doubles[1] = loss_indep;
    doubles[2] = loss_sat;
    doubles[3] = 0.00;
    doubles[4] = 0.00;
    doubles[5] = 0.00;
    doubles[6] = 0.00;

    matrices.resize(1);
    if(slopes.is_empty()) {
      vectors.resize(1);
      vectors[0] = threshold_residuals;
      names_vectors.resize(1);
      names_vectors[0] = "threshold residuals";
      matrices[0] = residuals;
    } else {
      // Reassemble the residuals in the order of the conditional sample moments.
      matrices[0].set_size(correlations.n_elem+thresholds.n_elem+slopes.n_elem, 1);
      matrices[0].elem(correlations) = arma::vectorise(residuals);
      matrices[0].elem(thresholds) = threshold_residuals;
      matrices[0].elem(slopes) = slope_residuals;
    }

  }

};

cfa_dwls_poly* choose_cfa_dwls_poly(const Rcpp::List& estimator_setup) {

  std::vector<arma::uvec> indices = estimator_setup["indices"];
  double w = estimator_setup["w"];
  if(estimator_setup.containsElementNamed("weights")) {
    // Conditional samples contain each residual correlation only once.
    arma::vec weights = estimator_setup["weights"];
    arma::uvec correlations = estimator_setup["off_diagonal"];
    arma::uvec thresholds = estimator_setup["threshold_index"];
    arma::uvec slopes = estimator_setup["slope_index"];
    arma::uvec positions = arma::join_cols(correlations, thresholds, slopes);
    arma::uvec unique = arma::unique(positions);
    if(indices.size() != 2L || indices[0].n_elem != weights.n_elem ||
       indices[1].n_elem != weights.n_elem || thresholds.is_empty() || slopes.is_empty() ||
       positions.n_elem != weights.n_elem || unique.n_elem != weights.n_elem ||
       positions.max() >= weights.n_elem) {
      Rcpp::stop("Conditional cfa_dwls_poly requires a threshold, slope or correlation index for every moment.");
    }
    if(!std::isfinite(w) || w <= 0.0 || !weights.is_finite() || arma::any(weights < 0.0)) {
      Rcpp::stop("Conditional cfa_dwls_poly received invalid weights.");
    }
    cfa_dwls_poly* myestimator = new cfa_dwls_poly();
    myestimator->correlations = correlations;
    myestimator->thresholds = thresholds;
    myestimator->slopes = slopes;
    myestimator->indices_Shat = indices[0].elem(correlations);
    myestimator->indices_S = indices[1].elem(correlations);
    myestimator->indices_tauhat = indices[0].elem(thresholds);
    myestimator->indices_taus = indices[1].elem(thresholds);
    myestimator->indices_slopehat = indices[0].elem(slopes);
    myestimator->indices_slopes = indices[1].elem(slopes);
    myestimator->w = w;
    myestimator->W = weights.elem(correlations);
    myestimator->w_thresholds = weights.elem(thresholds);
    myestimator->w_slopes = weights.elem(slopes);
    return myestimator;
  }

  int p = estimator_setup["p"];
  arma::mat W = estimator_setup["W"];
  arma::vec w_thresholds = estimator_setup["w_thresholds"];

  if(p < 2 || !std::isfinite(w) || w <= 0.0) {
    Rcpp::stop("cfa_dwls_poly received invalid p or w values.");
  }

  if(indices.size() != 4L) {
    Rcpp::stop("cfa_dwls_poly requires Shat, S, tauhat, and taus indices.");
  }

  const arma::uword ntau = indices[2].n_elem;

  if(indices[0].n_elem != static_cast<arma::uword>(p*p) ||
     indices[1].n_elem != static_cast<arma::uword>(p*p) ||
     indices[3].n_elem != ntau || ntau < 1L) {
    Rcpp::stop("The cfa_dwls_poly parameter indices have incompatible dimensions.");
  }

  if(W.n_rows != static_cast<arma::uword>(p) ||
     W.n_cols != static_cast<arma::uword>(p)) {
    Rcpp::stop("cfa_dwls_poly requires W to be a p by p matrix.");
  }

  if(w_thresholds.n_elem != ntau ||
     !w_thresholds.is_finite() || arma::any(w_thresholds < 0.0)) {
    Rcpp::stop("cfa_dwls_poly requires one finite non-negative weight per threshold.");
  }

  cfa_dwls_poly* myestimator = new cfa_dwls_poly();
  myestimator->indices_Shat = indices[0];
  myestimator->indices_S = indices[1];
  myestimator->indices_tauhat = indices[2];
  myestimator->indices_taus = indices[3];
  myestimator->W = W;
  myestimator->w = w;
  myestimator->w_thresholds = w_thresholds;
  myestimator->Shat.zeros(p, p);
  myestimator->S.zeros(p, p);
  myestimator->dShat.zeros(p, p);
  myestimator->dS.zeros(p, p);
  myestimator->tauhat.zeros(ntau);
  myestimator->taus.zeros(ntau);
  myestimator->dtauhat.zeros(ntau);
  myestimator->dtaus.zeros(ntau);
  myestimator->threshold_residuals.zeros(ntau);
  myestimator->W_threshold_residuals.zeros(ntau);

  return myestimator;

}
