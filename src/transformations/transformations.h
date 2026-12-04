/*
 * Author: Marcos Jimenez
 * email: m.j.jimenezhenriquez@vu.nl
 * Modification date: 13/09/2026
 */

#include <unordered_set>

// Transformations

class transformations {

public:

  virtual ~transformations() = default;

  arma::uvec indices_in, indices_out, overwritten_outputs;

  void set_matrix_output(const arma::uvec& indices) {
    indices_out = indices;
    // Assignment to repeated matrix coordinates retains the last entry.
    std::unordered_set<arma::uword> seen;
    std::vector<arma::uword> overwritten;
    for(arma::uword i=indices.n_elem; i > 0; --i) {
      if(!seen.insert(indices[i-1]).second) overwritten.push_back(i-1);
    }
    overwritten_outputs = arma::uvec(overwritten);
  }

  arma::mat matrix_output_gradient(const arma::vec& grad, int p) const {
    arma::mat G = arma::reshape(grad.elem(indices_out), p, p);
    G.elem(overwritten_outputs).zeros();
    return G;
  }

  std::vector<double> doubles;
  std::vector<arma::vec> vectors;
  std::vector<arma::mat> matrices;
  std::vector<arma::cube> cubes;
  std::vector<std::vector<arma::vec>> list_vectors;
  std::vector<std::vector<arma::mat>> list_matrices;

  std::vector<std::string> names_doubles, names_vectors, names_matrices,
  names_cubes, names_list_vectors, names_list_matrices;

  arma::mat jacob;

  virtual void transform(arguments_optim& x) = 0;
  virtual void update_grad(arguments_optim& x) = 0;
  virtual void dtransform(arguments_optim& x) = 0;
  virtual void update_dgrad(arguments_optim& x) = 0;
  virtual void jacobian(arguments_optim& x) = 0;
  virtual void update_vcov(arguments_optim& x) {}
  virtual void dconstraints(arguments_optim& x) {}
  virtual void outcomes(arguments_optim& x) = 0;

};

#include "identity.h"
#include "softmax.h"
#include "exponential.h"
#include "logarithm.h"
#include "crossprod.h"
#include "cov2cor.h"
#include "LLt.h"
#include "column_space.h"
#include "sem_cov_model.h"
#include "sem_means_model.h"
#include "inverse_of_I_minusX.h"
#include "tau_param.h"
#include "standardize_slopes.h"
#include "matrix_inverse.h"
#include "XY.h"
#include "matrix_vector.h"
#include "XYt.h"
#include "XtY.h"
#include "XtYX.h"
#include "XYXt.h"
#include "XYz.h"
#include "invAx.h"
#include "invA_X_invAt.h"
#include "deltaparam.h"
#include "mvnormal.h"
#include "normal.h"
#include "multinomial.h"
#include "sum_vectors.h"
#include "sqrt_vector.h"
#include "square_vector.h"
#include "pos_incrsng.h"

using TransformFactory =
  std::function<transformations*(const Rcpp::List&)>;

static const std::unordered_map<std::string, TransformFactory> transform_factories = {
  { "identity",        choose_identity        },
  { "softmax",         choose_softmax         },
  { "exponential",     choose_exponential     },
  { "logarithm",       choose_logarithm       },
  { "normal",          choose_normal          },
  { "crossprod",       choose_crossprod       },
  { "cov2cor",         choose_cov2cor         },
  { "LLt",             choose_LLt             },
  { "multinomial",     choose_multinomial     },
  { "column_space",    choose_column_space    },
  { "sem_cov_model",   choose_sem_cov_model   },
  { "sem_means_model", choose_sem_means_model },
  { "inverse_of_I_minusX", choose_inverse_of_I_minusX },
  { "tau_param",       choose_tau_param       },
  { "standardize_slopes", choose_standardize_slopes },
  { "matrix_inverse",  choose_matrix_inverse  },
  { "XY",              choose_XY              },
  { "matrix_vector",   choose_matrix_vector   },
  { "XYt",             choose_XYt             },
  { "XtY",             choose_XtY             },
  { "XtYX",            choose_XtYX            },
  { "XYXt",            choose_XYXt            },
  { "XYz",             choose_XYz             },
  { "invAx",           choose_invAx           },
  { "invA_X_invAt",    choose_invA_X_invAt    },
  { "deltaparam",      choose_deltaparam      },
  { "mvnormal",        choose_mvnormal        },
  { "sum_vectors",     choose_sum_vectors     },
  { "sqrt_vector",     choose_sqrt_vector     },
  { "square_vector",   choose_square_vector   },
  { "pos_incrsng",     choose_pos_incrsng     }
};

transformations* choose_transform(const Rcpp::List& trans_setup) {

  const std::string name = Rcpp::as<std::string>(trans_setup["transform"]);
  auto it = transform_factories.find(name);

  if(it == transform_factories.end()) {
    Rcpp::stop("Unknown transform: "+name);
  }

  return it->second(trans_setup);

}

// Product transformation:

class product_transform {

public:

  void transform(arguments_optim& x,
                 std::vector<transformations*>& xtransformations) {

    // Reset the initial transparameters vector.
    // This includes fixed values and allows transformed outputs to be replaced.
    x.transparameters = x.transparameters_init;
    x.transparameters(x.transparam2param) = x.parameters;

    for(int i = 0; i < x.ntransforms; ++i) {
      xtransformations[i]->transform(x);
    }

  }

  void update_grad(arguments_optim& x,
                   std::vector<transformations*>& xtransformations) {

    for(int i = x.ntransforms-1L; i > -1L; --i) {
      xtransformations[i]->update_grad(x);
    }

    x.g = x.grad(x.transparam2param);

  }

  void dtransform(arguments_optim& x,
                  std::vector<transformations*>& xtransformations) {

    x.dtransparameters.zeros();
    x.dtransparameters(x.transparam2param) = x.dparameters;

    for(int i = 0; i < x.ntransforms; ++i) {
      xtransformations[i]->dtransform(x);
    }

  }

  void update_dgrad(arguments_optim& x,
                    std::vector<transformations*>& xtransformations) {

    for(int i = x.ntransforms-1L; i > -1L; --i) {
      xtransformations[i]->update_dgrad(x);
    }

    x.dg = x.dgrad(x.transparam2param);

  }

  void jacobian(arguments_optim& x,
                std::vector<transformations*>& xtransformations) {

    // Each coordinate retains its identity and all upstream dependencies.
    x.jacob.eye(x.ntransparam, x.ntransparam);

    for(arma::uword t : x.idx_transforms) {

      if(t >= xtransformations.size()) {
        Rcpp::stop("A requested transformation index is outside the transformation list.");
      }

      const arma::uvec& indices_in = xtransformations[t]->indices_in;
      const arma::uvec& indices_out = xtransformations[t]->indices_out;
      xtransformations[t]->jacobian(x);
      const arma::mat& J = xtransformations[t]->jacob;

      if(J.n_rows != indices_out.n_elem || J.n_cols != indices_in.n_elem ||
         !J.is_finite()) {
        Rcpp::stop("A transformation returned an invalid Jacobian.");
      }

      // Copy input rows before replacing outputs (inputs may repeat or overlap).
      arma::mat input_jacobian(indices_in.n_elem, x.ntransparam,
                                arma::fill::zeros);

      for(arma::uword i=0L; i < indices_in.n_elem; ++i) {
        for(arma::sp_mat::const_row_iterator it = x.jacob.begin_row(indices_in[i]);
            it != x.jacob.end_row(indices_in[i]); ++it) {
          input_jacobian(i, it.col()) = *it;
        }
      }

      arma::mat output_jacobian = J*input_jacobian;

      for(arma::uword i=0L; i < indices_out.n_elem; ++i) {
        arma::uword output = indices_out[i];
        x.jacob.row(output).zeros();
        for(arma::uword j=0L; j < output_jacobian.n_cols; ++j) {
          if(j != output && output_jacobian(i, j) != 0.00) {
            x.jacob(output, j) = output_jacobian(i, j);
          }
        }
        x.jacob(output, output) = 1.00;
      }

    }

  }

  void update_vcov(arguments_optim& x,
                   std::vector<transformations*>& xtransformations) {

    const arma::uword ntrans = x.transparameters.n_elem;

    x.vcov.zeros(ntrans, ntrans);
    x.jacob.zeros(ntrans, ntrans);

    arma::uvec available(ntrans, arma::fill::zeros);

    for(arma::uword j = 0L; j < x.transparam2param.n_elem; ++j) {

      arma::uword jj = x.transparam2param[j];
      available[jj] = 1L;

      for(arma::uword i = 0L; i < x.transparam2param.n_elem; ++i) {

        arma::uword ii = x.transparam2param[i];
        x.vcov(ii, jj) = x.v(i, j);

      }

    }

    for(arma::uword t : x.idx_transforms) {

      arma::uvec indices_in = xtransformations[t]->indices_in;
      arma::uvec indices_out = xtransformations[t]->indices_out;

      xtransformations[t]->jacobian(x);
      const arma::mat& J = xtransformations[t]->jacob;

      if(J.n_rows != indices_out.n_elem ||
         J.n_cols != indices_in.n_elem) {
        Rcpp::stop(
          "The Jacobian dimensions of transformation "+
            std::to_string(t+1L)+
            " do not match its input and output parameter indices."
        );
      }

      for(arma::uword j = 0L; j < indices_in.n_elem; ++j) {
        for(arma::uword i = 0L; i < indices_out.n_elem; ++i) {
          x.jacob(indices_out[i], indices_in[j]) = J(i, j);
        }
      }

      arma::uvec available_previous = available;

      for(arma::uword i = 0L; i < indices_out.n_elem; ++i) {
        available_previous[indices_out[i]] = 0L;
      }

      arma::uvec indices_previous =
        arma::find(available_previous > 0L);

      arma::mat vcov_in(indices_in.n_elem,
                        indices_in.n_elem,
                        arma::fill::zeros);

      for(arma::uword j = 0L; j < indices_in.n_elem; ++j) {
        for(arma::uword i = 0L; i < indices_in.n_elem; ++i) {
          vcov_in(i, j) = x.vcov(indices_in[i], indices_in[j]);
        }
      }

      arma::mat vcov_in_previous(indices_in.n_elem,
                                 indices_previous.n_elem,
                                 arma::fill::zeros);

      for(arma::uword j = 0L; j < indices_previous.n_elem; ++j) {
        for(arma::uword i = 0L; i < indices_in.n_elem; ++i) {
          vcov_in_previous(i, j) =
            x.vcov(indices_in[i], indices_previous[j]);
        }
      }

      arma::mat vcov_out_previous = J*vcov_in_previous;
      arma::mat vcov_out = J*vcov_in*J.t();
      vcov_out = 0.5*(vcov_out+vcov_out.t());

      for(arma::uword j = 0L; j < indices_previous.n_elem; ++j) {

        arma::uword previous_index = indices_previous[j];

        for(arma::uword i = 0L; i < indices_out.n_elem; ++i) {

          arma::uword output_index = indices_out[i];
          double value = vcov_out_previous(i, j);

          x.vcov(output_index, previous_index) = value;
          x.vcov(previous_index, output_index) = value;

        }

      }

      for(arma::uword j = 0L; j < indices_out.n_elem; ++j) {

        arma::uword jj = indices_out[j];

        for(arma::uword i = 0L; i < indices_out.n_elem; ++i) {

          arma::uword ii = indices_out[i];
          x.vcov(ii, jj) = vcov_out(i, j);

        }

      }

      for(arma::uword i = 0L; i < indices_out.n_elem; ++i) {
        available[indices_out[i]] = 1L;
      }

    }

    arma::vec variances = arma::vec(x.vcov.diag());

    for(arma::uword i = 0L; i < variances.n_elem; ++i) {
      if(variances[i] < 0.00 && variances[i] > -1e-12) {
        variances[i] = 0.00;
      }
    }

    x.se = arma::sqrt(variances);

  }

  void dconstraints(arguments_optim& x,
                    std::vector<transformations*>& xtransformations) {

    for(arma::uword i : x.idx_transforms) {
      xtransformations[i]->dconstraints(x);
    }

  }

  void outcomes(arguments_optim& x,
                std::vector<transformations*>& xtransformations) {

    std::get<0>(x.outputs_transform).resize(x.ntransforms);
    std::get<1>(x.outputs_transform).resize(x.ntransforms);
    std::get<2>(x.outputs_transform).resize(x.ntransforms);
    std::get<3>(x.outputs_transform).resize(x.ntransforms);
    std::get<4>(x.outputs_transform).resize(x.ntransforms);
    std::get<5>(x.outputs_transform).resize(x.ntransforms);
    std::get<6>(x.outputs_transform).resize(x.ntransforms);
    std::get<7>(x.outputs_transform).resize(x.ntransforms);
    std::get<8>(x.outputs_transform).resize(x.ntransforms);
    std::get<9>(x.outputs_transform).resize(x.ntransforms);
    std::get<10>(x.outputs_transform).resize(x.ntransforms);
    std::get<11>(x.outputs_transform).resize(x.ntransforms);

    for(int i = 0; i < x.ntransforms; ++i) {

      xtransformations[i]->outcomes(x);

      std::get<0>(x.outputs_transform)[i] = xtransformations[i]->doubles;
      std::get<1>(x.outputs_transform)[i] = xtransformations[i]->vectors;
      std::get<2>(x.outputs_transform)[i] = xtransformations[i]->matrices;
      std::get<3>(x.outputs_transform)[i] = xtransformations[i]->cubes;
      std::get<4>(x.outputs_transform)[i] = xtransformations[i]->list_vectors;
      std::get<5>(x.outputs_transform)[i] = xtransformations[i]->list_matrices;
      std::get<6>(x.outputs_transform)[i] = xtransformations[i]->names_doubles;
      std::get<7>(x.outputs_transform)[i] = xtransformations[i]->names_vectors;
      std::get<8>(x.outputs_transform)[i] = xtransformations[i]->names_matrices;
      std::get<9>(x.outputs_transform)[i] = xtransformations[i]->names_cubes;
      std::get<10>(x.outputs_transform)[i] = xtransformations[i]->names_list_vectors;
      std::get<11>(x.outputs_transform)[i] = xtransformations[i]->names_list_matrices;

    }

  }

};
