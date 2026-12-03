// Standardize a covariance to correlations, optionally restoring known variances.
class cov2cor : public transformations {

public:

  arma::uword p;
  arma::vec target_var, target_sd, inv_var, dlog_sd;
  arma::mat scale, R, dR, grad_out;

  void transform(arguments_optim& x) override {

    arma::mat S = arma::reshape(x.transparameters(indices_in), p, p);
    arma::vec variances = S.diag();
    if(!variances.is_finite() || arma::any(variances <= 0.0)) {
      Rcpp::stop("cov2cor requires positive finite variances.");
    }

    arma::vec sd_ratio = target_sd / arma::sqrt(variances);
    inv_var = 1.0 / variances;
    scale = sd_ratio * sd_ratio.t();
    R = S % scale;
    R.diag() = target_var;
    x.transparameters(indices_out) = arma::vectorise(R);

  }

  void update_grad(arguments_optim& x) override {

    grad_out = matrix_output_gradient(x.grad, p);
    grad_out.diag().zeros();
    arma::mat grad = grad_out % scale;
    arma::mat weighted = grad_out % R;
    grad.diag() -= 0.5 * inv_var % (arma::sum(weighted, 1) + arma::sum(weighted, 0).t());
    x.grad.elem(indices_in) += arma::vectorise(grad);

  }

  void dtransform(arguments_optim& x) override {

    arma::mat dS = arma::reshape(x.dtransparameters(indices_in), p, p);
    dlog_sd = 0.5 * dS.diag() % inv_var;
    dR = dS % scale;
    dR -= R.each_col() % dlog_sd;
    dR -= R.each_row() % dlog_sd.t();
    dR.diag().zeros();
    x.dtransparameters(indices_out) = arma::vectorise(dR);

  }

  void update_dgrad(arguments_optim& x) override {

    arma::mat dgrad_out = matrix_output_gradient(x.dgrad, p);
    dgrad_out.diag().zeros();
    arma::mat dgrad = dgrad_out - grad_out.each_col() % dlog_sd -
      grad_out.each_row() % dlog_sd.t();
    dgrad %= scale;

    arma::mat weighted = grad_out % R;
    arma::mat dweighted = dgrad_out % R + grad_out % dR;
    arma::vec total = arma::sum(weighted, 1) + arma::sum(weighted, 0).t();
    arma::vec dtotal = arma::sum(dweighted, 1) + arma::sum(dweighted, 0).t();
    dgrad.diag() -= 0.5 * inv_var % (dtotal - 2.0 * dlog_sd % total);
    x.dgrad.elem(indices_in) += arma::vectorise(dgrad);

  }

  void jacobian(arguments_optim& x) override {

    jacob.zeros(p*p, p*p);
    for(arma::uword j = 0; j < p; ++j) {
      for(arma::uword i = 0; i < p; ++i) {
        if(i == j) continue;
        const arma::uword k = i + p*j;
        jacob(k, k) = scale(i, j);
        jacob(k, i + p*i) = -0.5 * R(i, j) * inv_var[i];
        jacob(k, j + p*j) = -0.5 * R(i, j) * inv_var[j];
      }
    }

  }

  void outcomes(arguments_optim&) override {}

};

inline cov2cor* choose_cov2cor(const Rcpp::List& setup) {

  int p = setup["p"];
  std::vector<arma::uvec> inputs = setup["indices_in"];
  std::vector<arma::uvec> outputs = setup["indices_out"];
  if(p < 1 || inputs.size() != 1 || outputs.size() != 1 ||
     inputs[0].n_elem != arma::uword(p)*p || outputs[0].n_elem != inputs[0].n_elem) {
    Rcpp::stop("cov2cor requires one p by p input and one p by p output.");
  }

  arma::vec variances(p, arma::fill::ones);
  if(setup.containsElementNamed("variances")) {
    variances = Rcpp::as<arma::vec>(setup["variances"]);
    if(variances.n_elem != arma::uword(p) || !variances.is_finite() ||
       arma::any(variances <= 0.0)) {
      Rcpp::stop("cov2cor requires one positive finite target variance per row.");
    }
  }

  cov2cor* mytrans = new cov2cor();
  mytrans->p = p;
  mytrans->target_var = variances;
  mytrans->target_sd = arma::sqrt(variances);
  mytrans->indices_in = inputs[0];
  mytrans->set_matrix_output(outputs[0]);
  return mytrans;

}
