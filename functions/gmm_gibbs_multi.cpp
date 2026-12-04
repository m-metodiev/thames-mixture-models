// gmm_gibbs.cpp
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]

inline double log_dmvnorm(const vec& x, const vec& mu, const mat& Sigma) {
  int d = x.n_elem;
  vec r = x - mu;
  double quad = as_scalar(r.t() * inv_sympd(Sigma) * r);
  double logdet = log(det(Sigma));
  return -0.5 * (d * log(2.0 * M_PI) + logdet + quad);
}

// [[Rcpp::export]]
List gmm_gibbs_cpp(const arma::mat& y,
                   int K,
                   int n_iter,
                   const arma::vec& beta0,
                   double kappa0,
                   double nu0,
                   const arma::mat& Lambda0,
                   const arma::vec& alpha0,
                   const arma::uvec init) {
  int n = y.n_rows;
  int d = y.n_cols;
  
  //arma::mat testyk = y.rows(39);
  //std::cout << testyk << std::endl;
  
  arma::uvec z(n);
  for (int i = 0; i < n; i++) z[i] = init[i];

  arma::mat pi_store(n_iter, K);
  arma::mat mu_store(n_iter, K * d);
  arma::umat z_store(n, n_iter);
  //List Sigma_store(n_iter);
  arma::mat Sigma_store(n_iter, K*d*(d+1)/2);

  arma::vec pi(K);
  std::vector<arma::vec> mu(K);
  std::vector<arma::mat> Sigma(K);
  std::vector<arma::mat> SigmaTransformed(K);
  
  for (int it = 0; it < n_iter; it++) {

    arma::vec counts(K, fill::zeros);
    for (int i = 0; i < n; i++) counts[z[i]]++;

    double pisum = 0.0;
    for (int k = 0; k < K; k++) {
      pi[k] = R::rgamma(alpha0[k] + counts[k], 1.0);
      pisum += pi[k];
    }
    pi /= pisum;
    //std::cout << it << std::endl;
    arma::mat Sigma_iter(K,d*(d+1)/2);
    //List Sigma_iter(K);

    for (int k = 0; k < K; k++) {

      arma::uvec idx = find(z == k);
      int nk = idx.n_elem;

      arma::vec beta_n = beta0;
      double kappa_n = kappa0;
      double nu_n = nu0;
      arma::mat Lambda_n = Lambda0;

      if (nk > 1) {
        //std::cout << y << std::endl;
        //std::cout << y << std::endl;
        arma::mat yk = y.rows(idx);
        //std::cout << nk << std::endl;
        //std::cout << nk << std::endl;
        arma::vec ybar = mean(yk, 0).t();
        arma::mat S = cov(yk) * (nk - 1);

        kappa_n = kappa0 + nk;
        nu_n = nu0 + nk;

        arma::vec diff = ybar - beta0;
        // Rcout << "nk = " << nk << std::endl;
        // Rcout << "S = " << S << std::endl;

        Lambda_n = Lambda0 + S +
          (kappa0 * nk / (kappa0 + nk)) * (diff * diff.t());
        beta_n = (kappa0 * beta0 + nk * ybar) / (kappa0 + nk);
      }  else if(nk==1){
        arma::mat yk = y.rows(idx);
        arma::vec ybar = mean(yk, 0).t();
        arma::mat S = yk.t() * yk;
        
        kappa_n = kappa0 + nk;
        nu_n = nu0 + nk;
        
        arma::vec diff = ybar - beta0;
        // Rcout << "nk = " << nk << std::endl;
        // Rcout << "S = " << S << std::endl;
        
        Lambda_n = Lambda0 + S +
          (kappa0 * nk / (kappa0 + nk)) * (diff * diff.t());
        beta_n = (kappa0 * beta0 + nk * ybar) / (kappa0 + nk);
      }

      Sigma[k] = iwishrnd(Lambda_n, nu_n);
      
      mu[k] = mvnrnd(beta_n, Sigma[k] / kappa_n);

      mu_store.row(it).cols(k * d, (k + 1) * d - 1) = mu[k].t();
      //Rcout << "d = " << d << std::endl;
      
      // map to the real line
      SigmaTransformed[k] = arma::chol(Sigma[k]);
      //Rcout << "cholSigmaK = " << SigmaTransformed[k] << std::endl;
      for(int d1 = 0; d1 < d; d1++){
        SigmaTransformed[k](d1,d1) = std::log(SigmaTransformed[k](d1,d1));
      }
      //Rcout << "cholSigmaK = " << SigmaTransformed[k] << std::endl;
      int counter = 0;
      for (int d1 = 0; d1 < d; d1++) {
        for (int d2 = 0; d2 <= d1; d2++) {
          Sigma_iter(k, counter) = SigmaTransformed[k](d2, d1);
          counter = counter + 1;
        }
      }
      //Rcout << "Sigma_iter = " << Sigma_iter << std::endl;
      //Sigma_iter[k] = Sigma[k];
    }
    //Sigma_store[it] = Sigma_iter;
    for(int k = 0; k < K; k++){
      for(int d12 = 0; d12 < d*(d+1)/2; d12++){
        Sigma_store(it, d12+(d*(d+1)/2)*k) = Sigma_iter(k, d12);
      }
    }
    
    
    for (int i = 0; i < n; i++) {
      arma::vec logp(K);
      for (int k = 0; k < K; k++)
        logp[k] = log(pi[k]) +
          log_dmvnorm(y.row(i).t(), mu[k], Sigma[k]);

      logp -= max(logp);
      arma::vec p = exp(logp);
      p /= sum(p);

      double u = R::runif(0,1);
      double csum = 0.0;
      for (int k = 0; k < K; k++) {
        csum += p[k];

        if (u <= csum) {
          z[i] = k;
          break;
        }
      }
    }
    z_store.col(it) = z;
    pi_store.row(it) = pi.t();
  }
  return List::create(
    _["mu"] = mu_store,
    _["Sigma"] = Sigma_store,
    _["pi"] = pi_store,
    _["z"] = z_store
  );
}
