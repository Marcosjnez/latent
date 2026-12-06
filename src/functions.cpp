/*
 * Author: Marcos Jiménez
 * email: marcosjnezhquez@gmail.com
 * Modification date: 06/09/2026
 */

// #define ARMA_NO_DEBUG
// #define ARMA_DONT_USE_OPENMP
// #define ARMA_DONT_OPTIMISE_BAND
// #define ARMA_OPENMP_THREADS 10
// #define ARMA_DONT_OPTIMISE_SYMPD
// #define ARMA_DONT_USE_SUPERLU
// #define ARMA_DONT_USE_BLAS
// #define ARMA_OPENMP_THRESHOLD 240
// #define ARMA_64BIT_WORD
// #define ARMA_MAT_PREALLOC 4

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

#ifdef _OPENMP
  #include <omp.h>
#else
  #define omp_get_num_threads() 1
  #define omp_set_num_threads() 1
#endif

#include <string>
#include <unordered_map>
#include <functional>
#include <RcppArmadillo.h>
#include <Rcpp/Benchmark/Timer.h>
#include "structures.h"
#include "auxiliary.h"
#include "normal_dist_utilities.h"
#include "manifolds/manifolds.h"
#include "transformations/transformations.h"
#include "estimators/estimators.h"
#include "polychorics.h"
#include "polyfast.h"
#include "asymptotic_cov.h"
#include "optimization/optim.h"
#include "optimizer.h"
#include "grad_comp.h"
#include "get_f.h"
#include "get_df.h"
#include "get_grad.h"
#include "get_dgrad.h"
#include "get_hess.h"
#include "get_rhess.h"
#include "get_vcov.h"
#include "get_jacob.h"
#include "get_lca_derivatives.h"
#include "get_dconstr.h"
#include <R_ext/Utils.h>
#include <Rinternals.h>
#include <R_ext/Print.h>
#include "yule_copula_measure.h"

// [[Rcpp::export]]
Rcpp::List optimizer(Rcpp::List control_manifold,
                     Rcpp::List control_transform,
                     Rcpp::List control_estimator,
                     Rcpp::List control_optimizer);

// [[Rcpp::export]]
Rcpp::List polyfast(arma::mat data,
                    std::string missing = "pairwise.complete.cases",
                    const std::string smooth = "none",
                    double min_eigval = 0.001,
                    const int nboot = 1000L,
                    const bool fit = false,
                    const int cores = 1L);

// [[Rcpp::export]]
arma::mat asymptotic_normal(const arma::mat& S, bool cov = true,
                            bool diag = true);

// [[Rcpp::export]]
arma::mat asymptotic_elliptical(const arma::mat& S, double eta = 1.00,
                                bool cov = true, bool diag = true);

// [[Rcpp::export]]
arma::mat asymptotic_general(arma::mat X, bool cov = true,
                             bool diag = true);

// [[Rcpp::export]]
Rcpp::List asymptotic_poly(const arma::mat& data,
                           const arma::mat& correlation,
                           const Rcpp::List& thresholds,
                           bool return_scores = false,
                           double probability_floor = 1e-12,
                           double inversion_tolerance = 1e-10,
                           Rcpp::Nullable<Rcpp::List> polyfast_object = R_NilValue);

// [[Rcpp::export]]
arma::mat composite_poly_scores(const arma::mat& data,
                                const Rcpp::List& thresholds,
                                const arma::mat& correlation);

// [[Rcpp::export]]
arma::mat orth(arma::mat X);

// [[Rcpp::export]]
arma::mat oblq(arma::mat X);

// [[Rcpp::export]]
arma::mat poblq(arma::mat X, arma::mat target);

// [[Rcpp::export]]
arma::mat rorth(int p, int q);

// [[Rcpp::export]]
arma::mat roblq(int p, int q);

// [[Rcpp::export]]
arma::mat lyap_sym(arma::mat Y, arma::mat Q);

// [[Rcpp::export]]
arma::mat rpoblq(int p, int q, arma::mat constraints);

// [[Rcpp::export]]
Rcpp::List grad_comp(Rcpp::S4 fit,
                     std::string compute = "all",
                     double eps = 1e-04);

// [[Rcpp::export]]
Rcpp::List get_f(Rcpp::S4 fit);

// [[Rcpp::export]]
Rcpp::List get_df(Rcpp::S4 fit,
                  arma::vec dparameters,
                  double eps = 1e-04);

// [[Rcpp::export]]
Rcpp::List get_grad(Rcpp::S4 fit);

// [[Rcpp::export]]
Rcpp::List get_dgrad(Rcpp::S4 fit,
                     arma::vec dparameters);

// [[Rcpp::export]]
Rcpp::List get_hess(Rcpp::S4 fit,
                    int cores = 1L);

// [[Rcpp::export]]
Rcpp::List get_rhess(Rcpp::S4 fit,
                     int cores = 1L);

// [[Rcpp::export]]
Rcpp::List get_vcov(Rcpp::S4 fit,
                    arma::mat vcov,
                    int cores = 1L);

// [[Rcpp::export]]
Rcpp::List get_jacob(Rcpp::S4 fit);

// [[Rcpp::export(name = ".get_lca_derivatives")]]
Rcpp::List get_lca_derivatives(Rcpp::S4 fit, bool posterior_derivatives = false);

// [[Rcpp::export(name = ".get_classification_error")]]
Rcpp::List get_classification_error(const arma::mat& posterior, const arma::vec& weights,
                                    bool modal, Rcpp::Nullable<Rcpp::NumericVector> dposterior = R_NilValue);

// [[Rcpp::export]]
Rcpp::List get_dconstr(Rcpp::S4 fit);

// [[Rcpp::export]]
Rcpp::List yule_cor_full_rcpp(const Rcpp::DataFrame& X_df,
                              int ipfp_maxit = 2000,
                              double ipfp_tol = 1e-12,
                              double pinv_tol = 1e-12,
                              bool compute_se = true);
