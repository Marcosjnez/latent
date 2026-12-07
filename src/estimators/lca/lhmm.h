#ifndef LATENT_LHMM_H
#define LATENT_LHMM_H

#include <cmath>

/*
 * Hidden Markov model with trajectory-specific initial probabilities and
 * shared or covariate-dependent transition matrices.
 * Follows the estimator interface in lca.h (latent commit e45add43c87b).
 *
 * indices: initial probabilities (Q x I), emission log-likelihoods (S x I),
 *          transition probabilities (I x I per design row), in this order.
 * Q is the number of trajectories; initial probabilities can depend on covariates.
 * transition(i, j) = P(next state = i | previous state = j).
 * transition_index(s) selects the matrix for the move ending at observation s.
 * lengths: sizes of contiguous, independent, time-ordered trajectories.
 * weights: one positive weight per trajectory (not per observation).
 *
 * Softmax and emission transformations, including their derivatives, remain
 * outside this estimator. Internally, states are rows and times are columns
 * for contiguous access.
 * Finite emission logs and interior softmax probabilities are the intended
 * inputs. A failed forward scale gives infinite loss; derivatives then error.
 */

class lhmm: public estimators {

public:

  int S, I, Q;
  arma::uvec lengths, transition_index;
  arma::uvec indices_classes, indices_classloglik, indices_transition;
  arma::vec weights, scale, loglik_case;
  arma::mat classes, emission, forward;
  arma::cube transition;
  double loss = 0.0;

  arma::uword transition_at(int s) const {
    return transition_index.is_empty() ? 0 : transition_index(s);
  }

  void read_transitions(arma::cube& out, const arma::vec& values) const {
    for(arma::uword k = 0; k < indices_transition.n_elem; ++k) {
      out[k] = values[indices_transition[k]];
    }
  }

  void param(arguments_optim& x) {

    classes = arma::reshape(x.transparameters.elem(indices_classes), Q, I);
    read_transitions(transition, x.transparameters);
    emission = arma::reshape(
      x.transparameters.elem(indices_classloglik), S, I).t();

    loss = 0.0;
    loglik_case.zeros();
    int start = 0;
    arma::vec predicted(I);

    for(arma::uword q = 0; q < lengths.n_elem; ++q) {

      const int end = start + lengths(q);

      for(int s = start; s < end; ++s) {

        if(s == start) predicted = classes.row(q).t();
        else predicted = transition.slice(transition_at(s)) * forward.col(s - 1);

        // Shift emission logs and normalize at every step to prevent underflow
        // from multiplying probabilities over a long trajectory.
        const double shift = emission.col(s).max();
        if(!std::isfinite(shift)) {
          loglik_case(q) = -arma::datum::inf;
          loss = arma::datum::inf;
          return;
        }
        emission.col(s) = arma::exp(emission.col(s) - shift);
        forward.col(s) = emission.col(s) % predicted;
        scale(s) = arma::accu(forward.col(s));

        if(!(scale(s) > 0.0) || !std::isfinite(scale(s))) {
          loglik_case(q) = -arma::datum::inf;
          loss = arma::datum::inf;
          return;
        }

        forward.col(s) /= scale(s);
        loglik_case(q) += shift + std::log(scale(s));

      }

      loss -= weights(q) * loglik_case(q);
      start = end;

    }

  }

  void F(arguments_optim& x) {

    x.f += loss;

  }

  // Backward pass for the smoothed state probabilities and the scores
  // of the initial and transition probabilities.
  template<class StoreState>
  void smooth(arma::mat& initial_scores, arma::cube& transition_scores,
              StoreState store_state) {

    if(!std::isfinite(loss)) Rcpp::stop("lhmm: non-finite likelihood.");

    initial_scores.set_size(Q, I);
    transition_scores.zeros(I, I, transition.n_slices);
    arma::vec backward(I), u(I);
    int start = 0;

    for(arma::uword q = 0; q < lengths.n_elem; ++q) {

      const int end = start + lengths(q);
      const double w = weights(q);
      backward.ones();

      for(int s = end - 1; s >= start; --s) {

        u = emission.col(s) % backward / scale(s);

        for(int i = 0; i < I; ++i) {
          store_state(s + S*i, w * forward(i, s) * backward(i));
        }

        if(s == start) {
          initial_scores.row(q) = w * u.t();
        } else {
          const arma::uword m = transition_at(s);
          transition_scores.slice(m) += w * u * forward.col(s - 1).t();
          backward = transition.slice(m).t() * u;
        }

      }

      start = end;

    }

  }

  void G(arguments_optim& x) {

    arma::mat initial_scores;
    arma::cube transition_scores;
    smooth(initial_scores, transition_scores, [&](int k, double count) {
      x.grad(indices_classloglik(k)) -= count;
    });
    x.grad.elem(indices_classes) -= arma::vectorise(initial_scores);
    x.grad.elem(indices_transition) -= arma::vectorise(transition_scores);

  }

  void dG(arguments_optim& x) {

    if(!std::isfinite(loss)) Rcpp::stop("lhmm: non-finite likelihood.");

    arma::mat dclasses = arma::reshape(x.dtransparameters.elem(indices_classes), Q, I);
    arma::cube dtransition(I, I, transition.n_slices, arma::fill::none);
    read_transitions(dtransition, x.dtransparameters);
    arma::mat dclassloglik = arma::reshape(
      x.dtransparameters.elem(indices_classloglik), S, I).t();

    arma::mat dforward(I, S);
    arma::vec dscale(S);
    arma::mat ddf_dclasses(Q, I, arma::fill::zeros);
    arma::cube ddf_dtransition(I, I, transition.n_slices, arma::fill::zeros);
    arma::vec predicted(I), dpredicted(I), dvalue(I);
    arma::vec backward(I), dbackward(I), u(I), du(I);
    int start = 0;

    for(arma::uword q = 0; q < lengths.n_elem; ++q) {

      const int end = start + lengths(q);
      const double w = weights(q);

      // Differentiate the scaled forward recursion in the supplied direction.
      // Emission shifts are held constant: their differentials cancel.
      for(int s = start; s < end; ++s) {

        if(s == start) {
          predicted = classes.row(q).t();
          dpredicted = dclasses.row(q).t();
        } else {
          const arma::uword m = transition_at(s);
          predicted = transition.slice(m) * forward.col(s - 1);
          dpredicted = dtransition.slice(m) * forward.col(s - 1) +
            transition.slice(m) * dforward.col(s - 1);
        }

        dvalue = emission.col(s) %
          (dpredicted + predicted % dclassloglik.col(s));
        dscale(s) = arma::accu(dvalue);
        dforward.col(s) =
          (dvalue - forward.col(s) * dscale(s)) / scale(s);

      }

      // Differentiate the backward recursion and accumulate d(gradient).
      backward.ones();
      dbackward.zeros();

      for(int s = end - 1; s >= start; --s) {

        u = emission.col(s) % backward / scale(s);
        du = (emission.col(s) %
          (dbackward + backward % dclassloglik.col(s)) -
          u * dscale(s)) / scale(s);

        for(int i = 0; i < I; ++i) {
          x.dgrad(indices_classloglik(s + S*i)) -= w *
            (dforward(i, s) * backward(i) + forward(i, s) * dbackward(i));
        }

        if(s == start) {
          ddf_dclasses.row(q) -= w * du.t();
        } else {
          const arma::uword m = transition_at(s);
          ddf_dtransition.slice(m) -= w *
            (du * forward.col(s - 1).t() + u * dforward.col(s - 1).t());
          dbackward = dtransition.slice(m).t() * u + transition.slice(m).t() * du;
          backward = transition.slice(m).t() * u;
        }

      }

      start = end;

    }

    x.dgrad.elem(indices_classes) += arma::vectorise(ddf_dclasses);
    x.dgrad.elem(indices_transition) += arma::vectorise(ddf_dtransition);

  }

  void outcomes(arguments_optim& x) {

    doubles = {loss, -loss};
    names_doubles = {"loss", "loglik"};
    vectors = {loglik_case};
    names_vectors = {"loglik_case"};
    matrices = {forward.t()};
    names_matrices = {"filtered"};

  }

};

template<class HMM>
inline HMM* choose_lhmm(const Rcpp::List& estimator_setup) {

  std::vector<arma::uvec> indices = estimator_setup["indices"];
  const int S = estimator_setup["S"];
  const int I = estimator_setup["I"];

  arma::vec lengths(1);
  lengths(0) = S;
  if(estimator_setup.containsElementNamed("lengths")) {
    lengths = Rcpp::as<arma::vec>(estimator_setup["lengths"]);
  }
  if(lengths.is_empty() || !lengths.is_finite() ||
     arma::any(lengths < 1.0) || arma::any(lengths != arma::floor(lengths)) ||
     arma::accu(lengths) != S) {
    Rcpp::stop("lhmm: lengths must be positive integers summing to S.");
  }

  const int Q = lengths.n_elem;
  if(S < 1 || I < 1 || indices.size() != 3 ||
     indices[0].n_elem != arma::uword(Q)*I ||
     indices[1].n_elem != arma::uword(S)*I ||
     indices[2].is_empty() || indices[2].n_elem % (arma::uword(I)*I) != 0) {
    Rcpp::stop("lhmm: expected initial, emission and square transition probability blocks.");
  }
  const arma::uword n_transition = indices[2].n_elem / (arma::uword(I)*I);
  arma::uvec transition_index;
  if(estimator_setup.containsElementNamed("transition_index")) {
    arma::vec index = estimator_setup["transition_index"];
    if(index.n_elem != arma::uword(S) || !index.is_finite() ||
       arma::any(index < 0) || arma::any(index >= n_transition) ||
       arma::any(index != arma::floor(index))) {
      Rcpp::stop("lhmm: invalid transition matrix index for an observation.");
    }
    if(n_transition > 1) transition_index = arma::conv_to<arma::uvec>::from(index);
  } else if(n_transition != 1) {
    Rcpp::stop("lhmm: multiple transition matrices require a transition index.");
  }

  arma::vec weights(lengths.n_elem, arma::fill::ones);
  if(estimator_setup.containsElementNamed("weights")) {
    weights = Rcpp::as<arma::vec>(estimator_setup["weights"]);
  }
  if(weights.n_elem != lengths.n_elem || !weights.is_finite() ||
     arma::any(weights <= 0.0)) {
    Rcpp::stop("lhmm: supply one positive finite weight per trajectory.");
  }

  HMM* myestimator = new HMM();
  myestimator->S = S;
  myestimator->I = I;
  myestimator->Q = Q;
  myestimator->lengths = arma::conv_to<arma::uvec>::from(lengths);
  myestimator->weights = weights;
  myestimator->indices_classes = indices[0];
  myestimator->indices_classloglik = indices[1];
  myestimator->indices_transition = indices[2];
  myestimator->transition_index = std::move(transition_index);
  myestimator->transition.set_size(I, I, n_transition);
  myestimator->forward.set_size(I, S);
  myestimator->scale.set_size(S);
  myestimator->loglik_case.set_size(lengths.n_elem);

  return myestimator;

}

#endif
