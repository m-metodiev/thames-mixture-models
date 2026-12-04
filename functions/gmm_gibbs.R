library(Rcpp)

# Compile
sourceCpp("functions/gmm_gibbs.cpp")

# Generate synthetic data
set.seed(2)
n <- 40000
z_true <- sample(1:2, n, replace = TRUE, prob = c(0.4, 0.6))
y <- rnorm(n, mean = c(-2, 3)[z_true], sd = c(1, 0.7)[z_true])

# Run Gibbs sampler
res <- gmm_gibbs_cpp(
  y = y,
  K = 2,
  n_iter = 10000,
  m0 = 0,
  s0 = 5,
  a0 = 2,
  b0 = 2,
  alpha = c(1,1)
)

# Discard burn-in
burn <- 1000
mu_est <- colMeans(res$mu[burn:10000, ])
sigma2_est <- colMeans(res$sigma2[burn:10000, ])
pi_est <- colMeans(res$pi[burn:10000, ])

mu_est
sigma2_est
pi_est
