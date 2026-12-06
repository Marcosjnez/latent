// Scores and posterior derivatives before aggregation by response-pattern weight.
Rcpp::List get_lca_derivatives(Rcpp::S4 fit, bool posterior_derivatives) {

  Rcpp::List modelInfo = fit.slot("modelInfo");
  Rcpp::List transforms = modelInfo["control_transform"];
  Rcpp::List estimators = modelInfo["control_estimator"];
  Rcpp::List likelihood = estimators[0];
  std::string name = likelihood["estimator"];
  if(name != "lca" && name != "lcaEM") {
    Rcpp::stop("Response-pattern derivatives require an ordinary latent class likelihood.");
  }

  arguments_optim x;
  x.ntransforms = transforms.size();
  std::unique_ptr<optim> algorithm(choose_optim(x, fit, false));
  std::vector<transformations*> xtransforms(x.ntransforms);
  pointer_vector_guard<transformations> guard(xtransforms);
  for(int t=0; t < x.ntransforms; ++t) xtransforms[t] = choose_transform(transforms[t]);
  product_transform final_transform;
  final_transform.transform(x, xtransforms);

  // The observed likelihood is the same under EM and direct maximization.
  std::unique_ptr<lca> model(choose_lca(likelihood));
  model->param(x);
  const int S = model->S, K = model->I;
  arma::mat score(S, x.nparam);
  arma::cube dposterior;
  if(posterior_derivatives) dposterior.set_size(S, K, x.nparam);
  for(int j=0; j < x.nparam; ++j) {
    x.dparameters.zeros();
    x.dparameters(j) = 1.0;
    final_transform.dtransform(x, xtransforms);
    arma::mat dprior = arma::reshape(x.dtransparameters.elem(model->indices_classes), S, K);
    arma::mat dloglik = arma::reshape(x.dtransparameters.elem(model->indices_classloglik), S, K);
    arma::mat djoint = model->posterior % dloglik;
    for(int k=0; k < K; ++k) {
      for(int s=0; s < S; ++s) {
        if(dprior(s,k) != 0.0) {
          // Class priors come from a softmax: differentiate their log scale
          // before weighting by the posterior, even for very small priors.
          djoint(s,k) += (dprior(s,k) / model->classes(s,k)) * model->posterior(s,k);
        }
      }
    }
    score.col(j) = arma::sum(djoint, 1);
    if(posterior_derivatives) {
      dposterior.slice(j) = djoint - model->posterior.each_col() % score.col(j);
    }
  }
  Rcpp::List result = Rcpp::List::create(Rcpp::_["posterior"] = model->posterior,
                                         Rcpp::_["score"] = score);
  if(posterior_derivatives) result["dposterior"] = dposterior;
  return result;
}

Rcpp::List get_classification_error(const arma::mat& posterior, const arma::vec& weights,
                                    bool modal, Rcpp::Nullable<Rcpp::NumericVector> dposterior) {
  if(posterior.n_rows != weights.n_elem || posterior.is_empty() || !posterior.is_finite() ||
     !weights.is_finite() || arma::any(weights < 0)) {
    Rcpp::stop("Invalid posterior probabilities or weights for the classification matrix.");
  }
  classification_error transform;
  transform.modal = modal;
  transform.weights = weights;
  transform.evaluate(posterior);
  Rcpp::List result = Rcpp::List::create(Rcpp::_["D"] = transform.D);
  if(dposterior.isNotNull()) {
    Rcpp::NumericVector derivatives(dposterior.get());
    Rcpp::IntegerVector dim = derivatives.attr("dim");
    if(dim.size() != 3 || dim[0] != static_cast<int>(posterior.n_rows) ||
       dim[1] != static_cast<int>(posterior.n_cols)) {
      Rcpp::stop("Invalid posterior derivative dimensions.");
    }
    if(!transform.D.is_finite()) Rcpp::stop("A latent class has zero posterior mass.");
    arma::mat dD(transform.D.n_elem, dim[2]);
    for(int j=0; j < dim[2]; ++j) {
      arma::mat direction(derivatives.begin() + j*posterior.n_elem,
                          posterior.n_rows, posterior.n_cols, false);
      transform.directional(direction);
      dD.col(j) = arma::vectorise(transform.dD);
    }
    result["dD"] = dD;
    result["empirical"] = transform.frequency_derivatives();
  }
  return result;
}
