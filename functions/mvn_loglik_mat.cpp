#include <RcppArmadillo.h>

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;

// Compute total log-likelihood of matrix X under one MVN
arma::rowvec loglik_mvn_matrix(const arma::mat& X,
                               const arma::vec& mu,
                               const arma::mat& Sigma) {

  int n = X.n_rows;
  int d = X.n_cols;

  double sign = 0.0;
  double logdet = 0.0;

  arma::log_det(logdet, sign, Sigma);

  arma::mat Sigma_inv = arma::inv_sympd(Sigma);

  double constant = -0.5 * d * std::log(2.0 * M_PI);

  arma::rowvec total(n);
  //double total = 0.0;

  for (int i = 0; i < n; ++i) {

    arma::rowvec diff = X.row(i) - mu.t();

    double quadform =
      as_scalar(diff * Sigma_inv * diff.t());

    total[i] = constant - 0.5 * logdet - 0.5 * quadform;
  }

  return total;
}

// [[Rcpp::export]]
arma::mat mvn_loglik_list_matrix_cpp(
    const arma::mat& X,
    const arma::mat& params_mat) {

  //int k = params_list.size();
  int n = X.n_rows;
  int d = X.n_cols;
  int T = params_mat.n_rows;
  arma::mat out(T, n);

  for (int t = 0; t < T; ++t) {

    arma::rowvec params = params_mat.row(t);

    arma::vec mu(d);
    arma::mat Sigma(d, d);

    int counter = 0;
    for(int d1 = 0; d1 < d; d1++){
      mu[d1] = params[counter];
      counter++;
    }
    for(int d1 = 0; d1 < d; d1++){
      Sigma(d1,d1) = std::exp(params[counter]);
      counter++;
    }

    out.row(t) = loglik_mvn_matrix(X, mu, Sigma);
  }

  return out;
}

// // Compute total log-likelihood of matrix X under one MVN
// double loglik_mvn_vector(const arma::mat& X,
//                          const arma::vec& mu,
//                          const arma::mat& Sigma) {
//   
//   int n = X.n_rows;
//   int d = X.n_cols;
//   
//   double sign = 0.0;
//   double logdet = 0.0;
//   
//   arma::log_det(logdet, sign, Sigma);
//   
//   arma::mat Sigma_inv = arma::inv_sympd(Sigma);
//   
//   double constant = -0.5 * d * std::log(2.0 * M_PI);
//   
//   //arma::rowvec total(n);
//   double total = 0.0;
//   
//   for (int i = 0; i < n; ++i) {
//     
//     arma::rowvec diff = X.row(i) - mu.t();
//     
//     double quadform =
//       as_scalar(diff * Sigma_inv * diff.t());
//     
//     total += constant - 0.5 * logdet - 0.5 * quadform;
//   }
//   
//   return total;
// }
// 
// // [[Rcpp::export]]
// arma::rowvec mvn_loglik_list_vector_cpp(
//     const arma::mat& X,
//     const arma::mat& params_mat) {
//   
//   //int k = params_list.size();
//   int n = X.n_rows;
//   int d = X.n_cols;
//   int T = params_mat.n_rows;
//   arma::rowvec out(T);
//   
//   for (int t = 0; t < T; ++t) {
//     
//     arma::rowvec params = params_mat.row(t);
//     
//     arma::vec mu(d);
//     arma::mat Sigma(d, d);
//     
//     int counter = 0;
//     for(int d1 = 0; d1 < d; d1++){
//       mu[d1] = params[counter];
//       counter++;
//     }
//     for(int d1 = 0; d1 < d; d1++){
//       Sigma(d1,d1) = std::exp(params[counter]);
//       counter++;
//     }
//     
//     out[t] = loglik_mvn_vector(X, mu, Sigma);
//   }
//   
//   return out;
// }
