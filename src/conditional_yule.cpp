#include <RcppArmadillo.h>

// IPF used by lyule() to recover a joint table with given odds ratios and margins.
arma::mat observed_pmf_from_copula_rcpp(const arma::mat& Cop, const arma::vec& pr,
                                       const arma::vec& pc, int max_iter, double tol);

namespace {

struct yule_design {
  arma::uword rows, cols, interactions, margins;
  arma::mat M, A;
  arma::vec ranks;

  yule_design(arma::uword r, arma::uword s) :
    rows(r), cols(s), interactions((r-1)*(s-1)), margins(r+s-2),
    M(r*s, margins, arma::fill::zeros), A(r*s, interactions, arma::fill::zeros),
    ranks(r*s) {
    double scale = 12.0 / std::sqrt((double(r)*r-1.0)*(double(s)*s-1.0));
    for (arma::uword j = 0; j < s; ++j) {
      for (arma::uword i = 0; i < r; ++i) {
        arma::uword cell = i+r*j;
        if (i < r-1) M(cell, i) = 1.0;
        if (j < s-1) M(cell, r-1+j) = 1.0;
        if (i < r-1 && j < s-1) A(cell, i+(r-1)*j) = 1.0;
        ranks(cell) = scale*(i-(r-1)/2.0)*(j-(s-1)/2.0);
      }
    }
  }

  arma::mat odds_table(const arma::vec& theta) const {
    arma::mat table(rows, cols, arma::fill::ones);
    table.submat(0, 0, rows-2, cols-2) =
      arma::exp(arma::reshape(theta, rows-1, cols-1));
    return table;
  }
};

// Scores for log odds ratios with the marginal probabilities held fixed.
// Removing the projection on the marginal scores accounts for the IPF scaling.
struct yule_scores {
  arma::mat M, residual, inv_margin;

  bool compute(const yule_design& design, const arma::vec& p) {
    M = design.M.each_row() - (p.t()*design.M);
    arma::mat A = design.A.each_row() - (p.t()*design.A);
    arma::mat weighted_M = M.each_col() % p;
    if (!arma::inv_sympd(inv_margin, M.t()*weighted_M)) return false;
    residual = A - M*(inv_margin*(weighted_M.t()*A));
    return residual.is_finite();
  }
};

arma::vec joint_probabilities(const arma::mat& table, const arma::vec& p1,
                              const arma::vec& p2) {
  arma::mat joint = observed_pmf_from_copula_rcpp(table, p1, p2, 2000, 1e-12);
  if (!joint.is_finite() || joint.min() <= 0.0 ||
      arma::abs(arma::sum(joint, 1)-p1).max() > 1e-10 ||
      arma::abs(arma::sum(joint, 0).t()-p2).max() > 1e-10) return arma::vec();
  return arma::vectorise(joint);
}

// The final pass also differentiates the score at each observed cell, both
// with respect to the odds ratios and to that participant's marginal masses.
double pair_loglik(const yule_design& design, const arma::vec& theta,
                   const arma::mat& p1, const arma::mat& p2, const arma::ivec& cells,
                   arma::mat* scores = nullptr, arma::mat* info = nullptr,
                   arma::cube* dmargin = nullptr) {
  arma::mat table = design.odds_table(theta);
  if (!table.is_finite() || table.min() <= 0.0) return R_NegInf;
  double loglik = 0.0;
  if (info) info->zeros();
  yule_scores terms;
  for (arma::uword i = 0; i < cells.n_elem; ++i) {
    if (cells[i] < 0) continue;
    arma::uword cell = cells[i];
    arma::vec p = joint_probabilities(table, p1.row(i).t(), p2.row(i).t());
    if (p.is_empty()) return R_NegInf;
    loglik += std::log(p[cell]);
    if (!scores) continue;

    if (!terms.compute(design, p)) return R_NegInf;
    scores->row(i) = terms.residual.row(cell);
    arma::vec w = p % (terms.M*(terms.inv_margin*terms.M.row(cell).t()));
    if (dmargin) {
      dmargin->slice(i) = -terms.residual.t()*(terms.M.each_col() % w)*terms.inv_margin;
    }
    *info += terms.residual.t()*(terms.residual.each_col() % (p+w));
  }
  return loglik;
}

// Category probabilities are differences of consecutive cumulative probabilities.
arma::rowvec cumulative_gradient(const arma::rowvec& mass_gradient) {
  arma::rowvec gradient = mass_gradient;
  if (gradient.n_elem > 1) gradient.head(gradient.n_elem-1) -= mass_gradient.tail(gradient.n_elem-1);
  return gradient;
}

} // namespace

// [[Rcpp::export(name = ".lcfa_yule_pair")]]
Rcpp::List conditional_yule_pair(Rcpp::IntegerVector y1, Rcpp::IntegerVector y2,
                                 const arma::mat& p1, const arma::mat& p2) {
  arma::uword n = y1.size();
  if (n != static_cast<arma::uword>(y2.size()) || n != p1.n_rows || n != p2.n_rows ||
      p1.n_cols < 2 || p2.n_cols < 2) Rcpp::stop("Incompatible conditional Yule inputs.");
  yule_design design(p1.n_cols, p2.n_cols);
  arma::ivec cells(n, arma::fill::value(-1));
  arma::uword npair = 0;
  for (arma::uword i = 0; i < n; ++i) {
    if (y1[i] == NA_INTEGER || y2[i] == NA_INTEGER) continue;
    if (y1[i] < 1 || y1[i] > static_cast<int>(design.rows) ||
        y2[i] < 1 || y2[i] > static_cast<int>(design.cols) ||
        !p1.row(i).is_finite() || !p2.row(i).is_finite() ||
        p1.row(i).min() <= 0.0 || p2.row(i).min() <= 0.0) {
      Rcpp::stop("The conditional Yule table needs valid categories and positive marginal probabilities.");
    }
    cells[i] = y1[i]-1 + design.rows*(y2[i]-1);
    ++npair;
  }
  if (npair == 0) Rcpp::stop("No jointly observed responses for the conditional Yule association.");

  // Newton updates for the common log odds ratios. The likelihood uses a
  // different joint table per participant, each with its fitted probit margins.
  arma::vec theta(design.interactions, arma::fill::zeros);
  arma::mat scores(n, design.interactions, arma::fill::zeros);
  arma::mat info(design.interactions, design.interactions);
  bool converged = false;
  for (int iter = 0; iter < 100; ++iter) {
    Rcpp::checkUserInterrupt();
    double loglik = pair_loglik(design, theta, p1, p2, cells, &scores, &info);
    arma::vec score = arma::sum(scores, 0).t();
    if (!std::isfinite(loglik)) break;
    arma::vec step;
    if (!arma::solve(step, info, score, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx) ||
        arma::dot(score, step) < 0.0) {
      // Away from the maximum the observed information can be indefinite.
      if (arma::abs(score).max() < 1e-8) break;
      step = score/arma::abs(score).max();
    }
    if (arma::abs(step).max() < 1e-8) {
      converged = true;
      break;
    }
    double scale = 1.0;
    while (scale >= 1e-6) {
      double trial = pair_loglik(design, theta+scale*step, p1, p2, cells);
      if (trial >= loglik - 1e-12*(1.0+std::abs(loglik))) break;
      scale *= 0.5;
    }
    if (scale < 1e-6) break;
    theta += scale*step;
  }
  if (!converged)
    Rcpp::stop("The conditional Yule odds ratios did not converge to a finite solution. Check for sparse or perfectly associated categories.");

  // Yule's coefficient is the rank-score correlation after standardizing the
  // fitted odds-ratio table to uniform margins, as in lyule().
  arma::vec uniform1(design.rows, arma::fill::value(1.0/design.rows));
  arma::vec uniform2(design.cols, arma::fill::value(1.0/design.cols));
  arma::vec p = joint_probabilities(design.odds_table(theta), uniform1, uniform2);
  yule_scores terms;
  if (p.is_empty() || !terms.compute(design, p))
    Rcpp::stop("Could not standardize the conditional Yule table to uniform margins.");
  double value = arma::dot(p, design.ranks);
  arma::vec gradient = terms.residual.t()*(p % design.ranks);

  arma::cube dmargin(design.interactions, design.margins, n, arma::fill::zeros);
  double loglik = pair_loglik(design, theta, p1, p2, cells, &scores, &info, &dmargin);
  arma::vec sensitivity;
  if (!std::isfinite(loglik) ||
      !arma::solve(sensitivity, info, gradient, arma::solve_opts::likely_sympd + arma::solve_opts::no_approx))
    Rcpp::stop("The conditional Yule information matrix is singular.");
  arma::vec influence = n*(scores*sensitivity);
  arma::mat margin1(n, design.rows-1, arma::fill::zeros);
  arma::mat margin2(n, design.cols-1, arma::fill::zeros);
  for (arma::uword i = 0; i < n; ++i) {
    if (cells[i] < 0) continue;
    arma::rowvec derivative = sensitivity.t()*dmargin.slice(i);
    margin1.row(i) = cumulative_gradient(derivative.head(design.rows-1));
    margin2.row(i) = cumulative_gradient(derivative.tail(design.cols-1));
  }
  return Rcpp::List::create(Rcpp::_["value"] = value,
                            Rcpp::_["influence"] = Rcpp::NumericVector(influence.begin(), influence.end()),
                            Rcpp::_["margin1"] = margin1,
                            Rcpp::_["margin2"] = margin2);
}
