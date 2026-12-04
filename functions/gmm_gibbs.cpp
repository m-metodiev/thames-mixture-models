#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List gmm_gibbs_cpp(NumericVector y, int K, int n_iter,
                   double m0, double s0,
                   double a0, double b0,
                   NumericVector alpha) {

  int n = y.size();

  IntegerVector z(n);
  NumericVector mu(K), sigma2(K), pi(K);
  
  // Initialization
  for (int k = 0; k < K; k++) {
    mu[k] = R::rnorm(0, 1);
    sigma2[k] = 1.0;
    pi[k] = 1.0 / K;
  }

  for (int i = 0; i < n; i++) {
    z[i] = i % K;
  }

  NumericMatrix mu_store(n_iter, K);
  NumericMatrix sigma2_store(n_iter, K);
  NumericMatrix pi_store(n_iter, K);

  NumericVector prob(K);

  for (int iter = 0; iter < n_iter; iter++) {

    // ---- Sample latent assignments z ----
    for (int i = 0; i < n; i++) {
      double total = 0.0;

      for (int k = 0; k < K; k++) {
        prob[k] = pi[k] * R::dnorm(y[i], mu[k], sqrt(sigma2[k]), false);
        total += prob[k];
      }

      double u = R::runif(0, total);
      double cumsum = 0.0;

      for (int k = 0; k < K; k++) {
        cumsum += prob[k];
        if (u <= cumsum) {
          z[i] = k;
          break;
        }
      }
    }

    // ---- Sample mixture weights pi ----
    NumericVector counts(K);

    for (int i = 0; i < n; i++)
      counts[z[i]]++;

    double pisum = 0.0;
    for (int k = 0; k < K; k++) {
      pi[k] = R::rgamma(alpha[k] + counts[k], 1.0);
      pisum += pi[k];
    }

    for (int k = 0; k < K; k++)
      pi[k] /= pisum;

    // ---- Sample component parameters ----
    for (int k = 0; k < K; k++) {

      double sumy = 0.0;
      int nk = 0;

      for (int i = 0; i < n; i++) {
        if (z[i] == k) {
          sumy += y[i];
          nk++;
        }
      }

      // posterior mean
      double s2n = 1.0 / (nk / sigma2[k] + 1.0 / (s0 * s0));
      double mn = s2n * (sumy / sigma2[k] + m0 / (s0 * s0));

      mu[k] = R::rnorm(mn, sqrt(s2n));

      double ss = 0.0;
      for (int i = 0; i < n; i++) {
        if (z[i] == k) {
          ss += pow(y[i] - mu[k], 2.0);
        }
      }

      double an = a0 + counts[k] / 2.0;
      double bn = b0 + 0.5 * ss;

      sigma2[k] = 1.0 / R::rgamma(an, 1.0 / bn);
      //   lambda_ng = 2*lambda_g + S_ng + (t(t(ybar_g))-t(t(beta_g)))%*%t(t(t(ybar_g))-t(t(beta_g))) *(kappa_0*n_g)/(kappa_0+n_g)
      //   lambda_ng = lambda_ng/2
    }

    mu_store(iter, _) = mu;
    sigma2_store(iter, _) = sigma2;
    pi_store(iter, _) = pi;


  }

  return List::create(
    Named("mu") = mu_store,
    Named("sigma2") = sigma2_store,
    Named("pi") = pi_store
  );
}
//
// n_g = sum(C_vec==g)
//   y_g = y[C_vec==g,]
// beta_g = beta#s[,g]
// lambda_g = lambda
// nu_g = nu
// alpha_g = alpha_0
//
// # updated parameters on the conjugate prior (see Gelman et al)
// if(n_g==0){
// # set to prior if there is no information
//   nu_ng = nu_g
//   lambda_ng = lambda_g
//   beta_ng = beta_g
//   kappa_ng = kappa_0
// } else if (n_g==1){
//   ybar_g = y_g
//   S_ng = t(t(y_g))%*% t(y_g)
//
//   kappa_ng = kappa_0 + n_g
//   nu_ng = 2*nu_g + n_g
//   nu_ng = nu_ng/2
//   beta_ng = (1/(1+n_g/kappa_0))*beta_g+ybar_g*n_g/(kappa_0+n_g)
//   lambda_ng = lambda_g*2 + S_ng + (t(t(ybar_g))-t(t(beta_g)))%*%t(t(t(ybar_g))-t(t(beta_g))) *(kappa_0*n_g)/(kappa_0+n_g)
//   lambda_ng = lambda_ng/2
// } else{
//   ybar_g = colMeans(y_g)
//   S_ng = var(y_g)*(n_g-1)
//   beta_ng = (1/(1+n_g/kappa_0))*beta_g+ybar_g*n_g/(kappa_0+n_g)
//   kappa_ng = kappa_0 + n_g
//   nu_ng = 2*nu_g + n_g
//   nu_ng = nu_ng/2
//   lambda_ng = 2*lambda_g + S_ng + (t(t(ybar_g))-t(t(beta_g)))%*%t(t(t(ybar_g))-t(t(beta_g))) *(kappa_0*n_g)/(kappa_0+n_g)
//   lambda_ng = lambda_ng/2
// }
//
// # draw from the posterior given Z
// browser()
//   Sigma_g = diag(rinvgamma(R,nu_ng, diag(lambda_ng)))
//   mu_g = mvtnorm::rmvnorm(1,mean=beta_ng,
//                           sigma=Sigma_g/kappa_ng)
