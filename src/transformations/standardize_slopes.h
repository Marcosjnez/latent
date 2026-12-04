// Divide each row of the response slope matrix by its conditional SD.
class standardize_slopes: public transformations {

public:

  arma::uvec indices_slopes, indices_variances;
  arma::vec variances, inv_sd, slopes, standardized, dstandardized, dvariances;

  void transform(arguments_optim& x) {

    variances = x.transparameters.elem(indices_variances);
    if(!variances.is_finite() || arma::any(variances <= 0.0)) {
      Rcpp::stop("standardize_slopes requires positive finite response variances.");
    }
    inv_sd = 1.0/arma::sqrt(variances);
    slopes = x.transparameters.elem(indices_slopes);
    standardized = slopes;
    for(arma::uword k = 0; k < slopes.n_elem; ++k) {
      standardized[k] *= inv_sd[k % variances.n_elem];
    }
    x.transparameters.elem(indices_out) = standardized;

  }

  void update_grad(arguments_optim& x) {

    for(arma::uword k = 0; k < slopes.n_elem; ++k) {
      arma::uword i = k % variances.n_elem;
      double g = x.grad[indices_out[k]];
      x.grad[indices_slopes[k]] += g*inv_sd[i];
      x.grad[indices_variances[i]] -= 0.5*g*standardized[k]/variances[i];
    }

  }

  void dtransform(arguments_optim& x) {

    dvariances = x.dtransparameters.elem(indices_variances);
    dstandardized = x.dtransparameters.elem(indices_slopes);
    for(arma::uword k = 0; k < slopes.n_elem; ++k) {
      arma::uword i = k % variances.n_elem;
      dstandardized[k] = dstandardized[k]*inv_sd[i] -
        0.5*standardized[k]*dvariances[i]/variances[i];
    }
    x.dtransparameters.elem(indices_out) = dstandardized;

  }

  void update_dgrad(arguments_optim& x) {

    for(arma::uword k = 0; k < slopes.n_elem; ++k) {
      arma::uword i = k % variances.n_elem;
      double g = x.grad[indices_out[k]];
      double dg = x.dgrad[indices_out[k]];
      double relative_change = dvariances[i]/variances[i];
      x.dgrad[indices_slopes[k]] += (dg-0.5*g*relative_change)*inv_sd[i];
      x.dgrad[indices_variances[i]] -= 0.5*(dg*standardized[k]+
        g*(dstandardized[k]-standardized[k]*relative_change))/variances[i];
    }

  }

  void jacobian(arguments_optim& x) {

    (void)x;
    jacob.zeros(slopes.n_elem, indices_in.n_elem);
    for(arma::uword k = 0; k < slopes.n_elem; ++k) {
      arma::uword i = k % variances.n_elem;
      jacob(k, k) = inv_sd[i];
      jacob(k, slopes.n_elem+i) = -0.5*standardized[k]/variances[i];
    }

  }

  void outcomes(arguments_optim& x) {

    (void)x;
    matrices.resize(1);
    matrices[0] = jacob;
    names_matrices = {"jacobian"};

  }

};

standardize_slopes* choose_standardize_slopes(const Rcpp::List& trans_setup) {

  std::vector<arma::uvec> inputs = trans_setup["indices_in"];
  std::vector<arma::uvec> outputs = trans_setup["indices_out"];
  if(inputs.size() != 2L || outputs.size() != 1L || inputs[0].is_empty() ||
     inputs[1].is_empty() || inputs[0].n_elem % inputs[1].n_elem != 0 ||
     inputs[0].n_elem != outputs[0].n_elem) {
    Rcpp::stop("standardize_slopes requires a slope matrix and one variance per row.");
  }
  standardize_slopes* mytrans = new standardize_slopes();
  mytrans->indices_slopes = inputs[0];
  mytrans->indices_variances = inputs[1];
  mytrans->indices_in = arma::join_cols(inputs[0], inputs[1]);
  mytrans->indices_out = outputs[0];
  return mytrans;

}
