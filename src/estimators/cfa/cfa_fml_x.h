/*
 * Confirmatory factor analysis (conditional maximum-likelihood discrepancy)
 *
 * Y | X has covariance Shat and mean meanshat + slopes * X. S and means
 * are the sample covariance and means of Y. Each missingness pattern uses
 * its observed responses and its own centered moments of the predictors.
 */

class cfa_fml_x: public estimators {

public:

  int p, n;
  arma::uword k, rank_x;
  double loss, w, logdetS, logdetShat, plogpi2;
  bool S_sympd, Shat_sympd;
  arma::uvec indices_Shat, indices_S, indices_meanshat, indices_means,
    indices_slopes;
  arma::mat Shat, S, slopes, Sxx, Syx, explained, S_sat, S_sat_inv,
    Shat_inv, Syx_resid, S_resid, residual_moment;
  arma::vec meanshat, means, mean_x, delta;

  void param(arguments_optim& x) {

    Shat = arma::reshape(x.transparameters(indices_Shat), p, p);
    meanshat = x.transparameters(indices_meanshat);
    means = x.transparameters(indices_means);
    slopes = arma::reshape(x.transparameters(indices_slopes), p, k);

    // The saturated conditional covariance uses the unrestricted Y-on-X
    // slopes. Its log determinant is constant with respect to the model.
    arma::mat sample = arma::reshape(x.transparameters(indices_S), p, p);
    sample = 0.5*(sample+sample.t());
    if(S.is_empty() || arma::any(arma::vectorise(sample != S))) {
      S = sample;
      S_sat = S-explained;
      S_sympd = n > p+static_cast<int>(rank_x) &&
        arma::inv_sympd(S_sat_inv, S_sat);
      logdetS = S_sympd ? arma::log_det_sympd(S_sat) : 0.0;
    }

    delta = means-meanshat-slopes*mean_x;
    Syx_resid = Syx-slopes*Sxx;
    S_resid = S-slopes*Syx.t()-Syx_resid*slopes.t();
    residual_moment = S_resid+delta*delta.t();

    Shat_sympd = arma::inv_sympd(Shat_inv, Shat);

  }

  void F(arguments_optim& x) {

    if(Shat_sympd) {
      logdetShat = arma::log_det_sympd(Shat);
      loss = w*(logdetShat+arma::accu(residual_moment % Shat_inv));
      if(S_sympd) loss -= w*(logdetS+p);
    } else {
      loss = arma::datum::inf;
    }
    x.f += loss;

  }

  void G(arguments_optim& x) {

    if(!Shat_sympd) return;
    arma::mat gShat = Shat_inv-Shat_inv*residual_moment*Shat_inv;
    arma::vec gmeans = 2.0*Shat_inv*delta;
    arma::mat gslopes = -2.0*Shat_inv*Syx_resid-gmeans*mean_x.t();
    arma::mat gS = Shat_inv;
    if(S_sympd) gS -= S_sat_inv;

    x.grad.elem(indices_Shat) += w*arma::vectorise(gShat);
    x.grad.elem(indices_S) += w*arma::vectorise(gS);
    x.grad.elem(indices_meanshat) -= w*gmeans;
    x.grad.elem(indices_means) += w*gmeans;
    x.grad.elem(indices_slopes) += w*arma::vectorise(gslopes);

  }

  void dG(arguments_optim& x) {

    if(!Shat_sympd) return;
    arma::mat dShat = arma::reshape(x.dtransparameters(indices_Shat), p, p);
    arma::mat dS = arma::reshape(x.dtransparameters(indices_S), p, p);
    arma::vec dmeanshat = x.dtransparameters(indices_meanshat);
    arma::vec dmeans = x.dtransparameters(indices_means);
    arma::mat dslopes = arma::reshape(x.dtransparameters(indices_slopes), p, k);

    arma::vec ddelta = dmeans-dmeanshat-dslopes*mean_x;
    arma::mat dresidual = dS-dslopes*Syx_resid.t()-Syx_resid*dslopes.t()+
      ddelta*delta.t()+delta*ddelta.t();
    arma::mat dShat_inv = -Shat_inv*dShat*Shat_inv;

    arma::mat dgShat = dShat_inv-dShat_inv*residual_moment*Shat_inv-
      Shat_inv*dresidual*Shat_inv-Shat_inv*residual_moment*dShat_inv;
    arma::vec dgmeans = 2.0*(dShat_inv*delta+Shat_inv*ddelta);
    arma::mat dgslopes = -2.0*dShat_inv*Syx_resid+
      2.0*Shat_inv*dslopes*Sxx-dgmeans*mean_x.t();
    arma::mat dgS = dShat_inv;
    if(S_sympd) dgS += S_sat_inv*dS*S_sat_inv;

    x.dgrad.elem(indices_Shat) += w*arma::vectorise(dgShat);
    x.dgrad.elem(indices_S) += w*arma::vectorise(dgS);
    x.dgrad.elem(indices_meanshat) -= w*dgmeans;
    x.dgrad.elem(indices_means) += w*dgmeans;
    x.dgrad.elem(indices_slopes) += w*arma::vectorise(dgslopes);

  }

  void outcomes(arguments_optim& x) {

    (void)x;

    double loglik = Shat_sympd ? -0.5*n*(plogpi2+
      arma::log_det_sympd(Shat)+arma::accu(residual_moment % Shat_inv)) :
      -arma::datum::inf;
    double loglik_sat = S_sympd ? -0.5*n*(plogpi2+logdetS+p) : NA_REAL;
    // The independence model estimates the slopes but has diagonal errors.
    double loglik_indep = NA_REAL;
    if(n > static_cast<int>(rank_x)+1 && arma::all(S_sat.diag() > 0.0)) {
      loglik_indep = -0.5*n*(plogpi2+arma::sum(arma::log(S_sat.diag()))+p);
    }

    doubles.resize(7);
    doubles[0] = loss;
    doubles[1] = -w*(2.0*loglik_indep/n+plogpi2+(S_sympd ? logdetS+p : 0.0));
    doubles[2] = S_sympd ? 0.0 : NA_REAL;
    doubles[3] = loglik;
    doubles[4] = loglik_indep;
    doubles[5] = loglik_sat;
    doubles[6] = 0.0;

    matrices.resize(2);
    matrices[0] = S_resid-Shat;
    matrices[1] = delta;

  }

};

cfa_fml_x* choose_cfa_fml_x(const Rcpp::List& estimator_setup) {

  std::vector<arma::uvec> indices = estimator_setup["indices"];
  int p = estimator_setup["p"];
  int n = estimator_setup["n"];
  double w = estimator_setup["w"];
  arma::vec mean_x = estimator_setup["mean_x"];
  arma::mat Sxx = estimator_setup["Sxx"];
  arma::mat Syx = estimator_setup["Syx"];
  arma::uword k = mean_x.n_elem;

  if(p < 1 || n < 1 || !std::isfinite(w) || w <= 0.0 || k == 0) {
    Rcpp::stop("cfa_fml_x received invalid p, n, w or predictor count.");
  }
  if(Sxx.n_rows != k || Sxx.n_cols != k ||
     Syx.n_rows != static_cast<arma::uword>(p) || Syx.n_cols != k ||
     !mean_x.is_finite() || !Sxx.is_finite() || !Syx.is_finite()) {
    Rcpp::stop("cfa_fml_x requires conformable, finite predictor moments.");
  }
  if(indices.size() != 5L ||
     indices[0].n_elem != static_cast<arma::uword>(p)*p ||
     indices[1].n_elem != static_cast<arma::uword>(p)*p ||
     indices[2].n_elem != static_cast<arma::uword>(p) ||
     indices[3].n_elem != static_cast<arma::uword>(p) ||
     indices[4].n_elem != static_cast<arma::uword>(p)*k) {
    Rcpp::stop("cfa_fml_x requires Shat, S, meanshat, means and slopes indices.");
  }

  // Missingness patterns can have a singular X covariance even when the
  // group's full predictor design is identified.
  Sxx = 0.5*(Sxx+Sxx.t());
  arma::mat explained = Syx*arma::pinv(Sxx)*Syx.t();
  arma::uword rank_x = arma::rank(Sxx);

  cfa_fml_x* myestimator = new cfa_fml_x();
  myestimator->indices_Shat = indices[0];
  myestimator->indices_S = indices[1];
  myestimator->indices_meanshat = indices[2];
  myestimator->indices_means = indices[3];
  myestimator->indices_slopes = indices[4];
  myestimator->p = p;
  myestimator->k = k;
  myestimator->n = n;
  myestimator->w = w;
  myestimator->mean_x = mean_x;
  myestimator->Sxx = Sxx;
  myestimator->Syx = Syx;
  myestimator->explained = 0.5*(explained+explained.t());
  myestimator->rank_x = rank_x;
  myestimator->plogpi2 = p*std::log(arma::datum::pi*2.0);

  return myestimator;

}
