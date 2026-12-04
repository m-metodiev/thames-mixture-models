// gmm_gibbs.cpp
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]

inline double log_dmvnorm_vii(const vec& x, const vec& mu, const mat& Sigma) {
  int d = x.n_elem;
  vec r = x - mu;
  double quad = as_scalar(r.t() * inv_sympd(Sigma) * r);
  double logdet = log(det(Sigma));
  return -0.5 * (d * log(2.0 * M_PI) + logdet + quad);
}

// [[Rcpp::export]]
List gmm_gibbs_vii_cpp(const arma::mat& y,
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

  arma::uvec z(n);
  for (int i = 0; i < n; i++) z[i] = init[i];

  arma::mat pi_store(n_iter, K);
  arma::mat mu_store(n_iter, K * d);
  arma::umat z_store(n, n_iter);
  //List Sigma_store(n_iter);
  arma::mat Sigma_store(n_iter, K*d);

  arma::vec pi(K);
  std::vector<arma::vec> mu(K);
  std::vector<arma::mat> Sigma(K);

  for (int it = 0; it < n_iter; it++) {

    arma::vec counts(K, fill::zeros);
    for (int i = 0; i < n; i++) counts[z[i]]++;

    double pisum = 0.0;
    for (int k = 0; k < K; k++) {
      pi[k] = R::rgamma(alpha0[k] + counts[k], 1.0);
      pisum += pi[k];
    }
    pi /= pisum;

    arma::mat Sigma_iter(K,d);
    //List Sigma_iter(K);

    for (int k = 0; k < K; k++) {

      arma::uvec idx = find(z == k);
      int nk = idx.n_elem;

      arma::vec beta_n = beta0;
      double kappa_n = kappa0;
      double nu_n = nu0;
      arma::mat Lambda_n = Lambda0;

      if (nk > 1) {
        // same code in R
        // ybar_g = colMeans(y_g)
        // S_ng = var(y_g)*(n_g-1)
        // beta_ng = (1/(1+n_g/kappa_0))*beta_g+ybar_g*n_g/(kappa_0+n_g)
        // kappa_ng = kappa_0 + n_g
        // nu_ng = 2*nu_g + n_g
        // nu_ng = nu_ng/2
        // lambda_ng = 2*lambda_g + S_ng + (t(t(ybar_g))-t(t(beta_g)))%*%t(t(t(ybar_g))-t(t(beta_g))) *(kappa_0*n_g)/(kappa_0+n_g)
        // lambda_ng = lambda_ng/2

        arma::mat yk = y.rows(idx);
        arma::vec ybar = mean(yk, 0).t();
        arma::mat S = cov(yk) * (nk - 1);

        kappa_n = kappa0 + nk;
        nu_n = 2*nu0 + nk;
        nu_n = nu_n * 0.5;

        arma::vec diff = ybar - beta0;
        // Rcout << "nk = " << nk << std::endl;
        // Rcout << "S = " << S << std::endl;
        Lambda_n = 2*Lambda0 + S +
          (kappa0 * nk / (kappa0 + nk)) * (diff * diff.t());
        Lambda_n = Lambda_n * 0.5;
        beta_n = (kappa0 * beta0 + nk * ybar) / (kappa0 + nk);
        //Rcout << "yk = " << yk << std::endl;
        //Rcout << "ERROR " << nk << std::endl;
      } else if(nk==1){
        // same code but in R not C
        // ybar_g = y_g
        // S_ng = t(t(y_g))%*% t(y_g)
        // 
        // kappa_ng = kappa_0 + n_g
        // nu_ng = 2*nu_g + n_g
        // nu_ng = nu_ng/2
        // beta_ng = (1/(1+n_g/kappa_0))*beta_g+ybar_g*n_g/(kappa_0+n_g)
        // lambda_ng = lambda_g*2 + S_ng + (t(t(ybar_g))-t(t(beta_g)))%*%t(t(t(ybar_g))-t(t(beta_g))) *(kappa_0*n_g)/(kappa_0+n_g)
        // lambda_ng = lambda_ng/2
        //Rcout << "nk = " << nk << std::endl;
        arma::mat yk = y.rows(idx);
        //Rcout << "yk = " << yk << std::endl;
        arma::vec ybar = mean(yk, 0).t();
        //Rcout << "ybar = " << ybar << std::endl;
        arma::mat S = yk.t() * yk;
        //Rcout << "S = " << S << std::endl;
        kappa_n = kappa0 + nk;
        nu_n = 2*nu0 + nk;
        nu_n = nu_n * 0.5;
        
        arma::vec diff = ybar - beta0;
        // Rcout << "nk = " << nk << std::endl;
        // Rcout << "S = " << S << std::endl;
        Lambda_n = 2*Lambda0 + S +
          (kappa0 * nk / (kappa0 + nk)) * (diff * diff.t());
        Lambda_n = Lambda_n * 0.5;
        beta_n = (kappa0 * beta0 + nk * ybar) / (kappa0 + nk);
        //Rcout << "ERROR " << nk << std::endl;
      } else{
        // same code but in R not C
        // nu_ng = nu_g
        // lambda_ng = lambda_g
        // beta_ng = beta_g
        // kappa_ng = kappa_0
        
        //arma::mat yk = y.rows(idx);
        //arma::vec ybar = mean(yk, 0).t();
        //arma::mat S = cov(yk) * (nk - 1);
        nu_n = nu0;
        Lambda_n = Lambda0;
        beta_n = beta0;
        kappa_n = kappa0;
      }

      //Sigma[k] = iwishrnd(Lambda_n, nu_n);

      //Sigma[k] = arma::mat mat(d, d, fill::zeros);
      Sigma[k].zeros(d, d);
      // if(it == 0){
      //   Rcout << "nu_n = " << nu_n << std::endl;
      // }
      for(int i = 0; i < d; i++){
        //Sigma_g = diag(rinvgamma(R,nu_ng, diag(lambda_ng)))
        // if(it == 0){
        //   Rcout << "lambdanii = " << Lambda_n(i, i) << std::endl;
        // }
        Sigma[k](i, i) = 1.0 / R::rgamma(nu_n, 1.0 / Lambda_n(i, i));
        //Rcout << "test = " << (Lambda_n(i, i)) << std::endl;
        //Sigma[k](i, i) = 1.0 / R::rgamma(nu_n, 0.0 + arma::as_scalar(Lambda_n(i, i)));
      }
      //Rcout << "test2 = " << Sigma[k] << std::endl;

      mu[k] = mvnrnd(beta_n, Sigma[k] / kappa_n);

      mu_store.row(it).cols(k * d, (k + 1) * d - 1) = mu[k].t();
      //Rcout << "d = " << d << std::endl;
      int counter = 0;
      for (int d1 = 0; d1 < d; d1++) {
        Sigma_iter(k, counter) = Sigma[k](d1, d1);
        counter = counter + 1;
      }
      //Sigma_iter[k] = Sigma[k];
    }
    //Sigma_store[it] = Sigma_iter;
    for(int k = 0; k < K; k++){
      for(int d11 = 0; d11 < d; d11++){
        Sigma_store(it, d11+d*k) = Sigma_iter(k, d11);
      }
    }


    for (int i = 0; i < n; i++) {
      arma::vec logp(K);
      for (int k = 0; k < K; k++)
        logp[k] = log(pi[k]) +
          log_dmvnorm_vii(y.row(i).t(), mu[k], Sigma[k]);

      logp -= max(logp);
      //Rcout << "logp = " << logp << std::endl;
      arma::vec p = exp(logp);
      p /= sum(p);
      //Rcout << "p = " << p << std::endl;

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
