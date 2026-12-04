#source("functions/thames_gmm_multi.R")
library(matrixStats)
library(Rcpp)
library(RcppArmadillo)
sourceCpp("functions/mvn_loglik_mat.cpp")
sourceCpp("functions/gmm_gibbs_multi_vii.cpp")
sourceCpp("functions/gmm_gibbs_multi.cpp")
### VII model ###

calc_lambda_vii = function(y,nu=2,G=3){
  set.seed(2025)
  res=Mclust(y, G=G,verbose=FALSE)
  #browser()
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  varymclust = matrix(rowSums(simplify2array(mclapply(1:G,function(g) c(res$parameters$variance$sigma[,,g])))/G),
                      nrow=nrow(res$parameters$variance$sigma[,,1]),
                      ncol=ncol(res$parameters$variance$sigma[,,1]))
  return(diag(diag(varymclust))*nu)
}

# combines the sampling of y with the gibbs sampling of mu
y_theta_sampler_gaussmulti_vii = function(n, nu, alpha_0,
                                      mustars,sigmastars,taustars,
                                      init,iters,burn_in = 2000,seed=2024,y=NULL){
  #browser()
  G = length(alpha_0)
  
  isnully = is.null(y)
  if(isnully){
    y = rdata_gaussmulti(n,mustars,taustars,sigmastars,seed=seed)    
  }
  print("END y = rdata_gaussmulti(n,mustars,taustars,sigmastars,seed=seed) ")
  # choose beta and lambda via the data
  beta = calc_beta(y)
  lambda = calc_lambda_vii(y,nu,G)
  kappa_0 = calc_kappa_0(y)
  
  R = ncol(y)
  #browser()
  
  # initialize via Mclust
  Cs_init = Mclust(y, G=G)$classification
  print("END Cs_init = Mclust(y, G=G)$classification ")
  #browser()
  # res=Mclust(y, G=G)
  # res$parameters
  
  if(isnully){
    (log_marglik = log_true_marglik_gauss_multi_vii(y, nu, lambda, alpha_0, kappa_0, beta, mustars))
  } else{
    log_marglik = 0 # presume truth is unknown if y is known
  }
  #browser()
  ### BEGIN TEST ###
  print("BEGIN GIBBS SAMPLER ")
  set.seed(1)
  tic()
  res <- gmm_gibbs_vii_cpp(
    y = y,
    K = G,
    n_iter = iters + burn_in,
    beta0 = beta,
    kappa0 = kappa_0,
    nu0 = nu,
    Lambda0 = lambda,
    alpha0 = alpha_0,
    init = Cs_init - 1
  )
  # this is how you could transform them back if handed the lowerdiag values
  # testmat = matrix(0,nrow=R,ncol=R)
  # testmat[lower.tri(testmat, diag = TRUE)] = res$Sigma[[1]][1,]
  # testmat = t(testmat) + testmat
  # diag(testmat) = diag(testmat)/2
  # eigen(testmat)$values
  theta = array(dim=c(iters, G, R+R+1))
  for(g in 1:G){
    theta[, g, 1:R] = res$mu[-(1:burn_in),
                             ((g-1)*R+1):(g*R)]
    theta[, g, (R+1):(R+R)] = log(res$Sigma[-(1:burn_in),
                                            ((g-1)*R+1):(g*R)])
    theta[, g, R+R+1] = res$pi[-(1:burn_in),g]
  }
  #colSums(posterior_sample$theta[-(1:burn_in),g,1:R])/iters
  #colSums(theta[,g,1:R])/iters
  C_mat = t(res$z)[-(1:burn_in),] + 1
  toc()
  # res <- gmm_gibbs_vii_cpp(
  #   y = y,
  #   K = 15,
  #   n_iter = 12000,
  #   beta0 = rep(0, 5),
  #   kappa0 = 0.01,
  #   nu0 = 50,
  #   Lambda0 = diag(5),
  #   alpha0 = rep(1, 15)
  # )
  # res <- gmm_gibbs_vii_cpp(
  #   y = y,
  #   K = K,
  #   n_iter = 2000,
  #   beta0 = rep(0, d),
  #   kappa0 = 0.01,
  #   nu0 = d + 2,
  #   Lambda0 = diag(d),
  #   alpha0 = rep(1, K)
  # )
  # 
  ### END TEST ###
  #browser()
  #tic()
  #posterior_sample = gibbs_sampling_gaussmulti_vii(iters+burn_in, Cs_init=Cs_init, y, 
  #                                             alpha_0, kappa_0, nu, lambda, beta ,seed=seed)
  #toc()
  #theta = posterior_sample$theta[-(1:burn_in),,]
  #C_mat = posterior_sample$C_mat[-(1:burn_in),]
  
  return(list(results=theta,
              alloc_vec=C_mat,
              name="GIBBS", y=y, truth=log_marglik))
}

# the gibbs sampler
gibbs_sampling_gaussmulti_vii = function(iters, Cs_init=Cs_init, y,
                                     alpha_0, kappa_0, nu, lambda, beta ,seed=seed){
  set.seed(seed)
  #browser()
  G = length(alpha_0)
  R = ncol(y)
  n = nrow(y)
  #browser()
  C_mat = matrix(nrow=iters,ncol=n)
  theta = array(dim=c(iters,G,1+2*R))
  
  C_mat[1,] = Cs_init
  
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  #browser()
  
  try(load("data/C_mat.RData"))
  # if(iters==11000){ # TODO REMOVE
  #   load("data/theta.RData")
  #   C_mat = C_mat[1:iters,]
  #   theta = theta[1:iters,,]
  # } else{
    # reload if possible (to save time)
  if((max(C_mat[!is.na(C_mat)])!=G)|(ncol(C_mat)!=n)|(nrow(C_mat)!=iters)|
     (which.max(rowSums(is.na(C_mat)))==2)|(mean(C_mat[1,] == Cs_init)<1)){
    C_mat = matrix(nrow=iters,ncol=n)
    C_mat[1,] = Cs_init
  } else{
    load("data/theta.RData")
  }
  #}
  #browser()
  # no need to sample if already done
  if(max(rowSums(is.na(C_mat)))>0){
    tic()
    for(i in which.max(rowSums(is.na(C_mat))):iters){
      #tic()
      # if(i==21){
      #browser()
      # }
      #print(i)
      if(round(i/100)==i/100){
        #browser()
        #write.csv(C_mat,file="data/C_mat.csv")
        save(C_mat,file="data/C_mat.RData")
        save(theta,file="data/theta.RData")
        save(C_mat,file="data/C_mat_backup.RData")
        save(theta,file="data/theta_backup.RData")
        print(i)
      }
      C_vec = C_mat[i-1,]
      theta_i = rgibbs_theta_gaussmulti_vii(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed=((seed*iters):((seed+1)*(iters)))[i-1])
      #theta_i = rgibbs_theta_gaussmulti(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed=((seed*1000):((seed+1)*(1000)))[i-1])
      # browser()
      theta[i-1,,] = t(simplify2array(mclapply(1:G, function(g) c(theta_i[[g]]$mu_g,log(diag(theta_i[[g]]$Sigma_g)),theta_i[[g]]$pi_g),mc.cores = num_use_cores)))
      
      C_vec_i = rgibbs_C_vec_gaussmulti(y,theta_i,seed=i)
      C_mat[i,] = C_vec_i
      #toc()
      gc()
    }
    #browser()
    C_vec = C_mat[iters,]
    theta_i = rgibbs_theta_gaussmulti_vii(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed=iters)
    
    theta[iters,,] = t(simplify2array(mclapply(1:G, function(g) c(theta_i[[g]]$mu_g,log(diag(theta_i[[g]]$Sigma_g)),theta_i[[g]]$pi_g),mc.cores = num_use_cores)))
    
    save(C_mat,file="data/C_mat.RData")
    save(theta,file="data/theta.RData")
    #0.21*iters/60/60
    toc()
  }
  
  #browser()
  
  posterior_sample = list(theta=theta,C_mat = C_mat)
  
  return(posterior_sample)
}

# sampling conditioned on theta
rgibbs_theta_gaussmulti_vii = function(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed){
  
  G=length(alpha_0)
  alpha = alpha_0 + sapply(1:G, function(g) sum(C_vec==g))
  pis = rdirichlet(1, alpha) 
  #browser()
  rgibbs_theta_g = function(g){
    set.seed(seed+g)
    # define setting for this particular class
    n_g = sum(C_vec==g)
    y_g = y[C_vec==g,]
    beta_g = beta#s[,g]
    lambda_g = lambda
    nu_g = nu
    alpha_g = alpha_0
    
    # updated parameters on the conjugate prior (see Gelman et al)
    if(n_g==0){
      # set to prior if there is no information
      nu_ng = nu_g
      lambda_ng = lambda_g
      beta_ng = beta_g
      kappa_ng = kappa_0
    } else if (n_g==1){
      ybar_g = y_g
      S_ng = t(t(y_g))%*% t(y_g)
      
      kappa_ng = kappa_0 + n_g
      nu_ng = 2*nu_g + n_g
      nu_ng = nu_ng/2
      beta_ng = (1/(1+n_g/kappa_0))*beta_g+ybar_g*n_g/(kappa_0+n_g)
      lambda_ng = lambda_g*2 + S_ng + (t(t(ybar_g))-t(t(beta_g)))%*%t(t(t(ybar_g))-t(t(beta_g))) *(kappa_0*n_g)/(kappa_0+n_g)
      lambda_ng = lambda_ng/2
    } else{
      ybar_g = colMeans(y_g)
      S_ng = var(y_g)*(n_g-1)
      beta_ng = (1/(1+n_g/kappa_0))*beta_g+ybar_g*n_g/(kappa_0+n_g)
      kappa_ng = kappa_0 + n_g
      nu_ng = 2*nu_g + n_g
      nu_ng = nu_ng/2
      lambda_ng = 2*lambda_g + S_ng + (t(t(ybar_g))-t(t(beta_g)))%*%t(t(t(ybar_g))-t(t(beta_g))) *(kappa_0*n_g)/(kappa_0+n_g)
      lambda_ng = lambda_ng/2
    }
    
    # draw from the posterior given Z
    browser()
    Sigma_g = diag(rinvgamma(R,nu_ng, diag(lambda_ng)))
    mu_g = mvtnorm::rmvnorm(1,mean=beta_ng,
                            sigma=Sigma_g/kappa_ng)
    return(list(pi_g=pis[g],mu_g=mu_g,Sigma_g=Sigma_g))
  }
  #browser()
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  theta_i = mclapply(1:G,function(g) rgibbs_theta_g(g),mc.cores = num_use_cores)
  return(theta_i)
  
}


# calculates the true marginal likelihood given the data
log_true_marglik_gauss_multi_vii = function(y, nu, lambda, alpha_0, kappa_0, beta, mustars){
  #browser()
  R = ncol(lambda)
  G = length(alpha_0)
  C_vec = G-rowSums(sapply(1:G, function(g) rowSums(y) <= (R*mustars[1,]+100)[g]))+1
  #C_vec = G-(y[,1] <= beta) 
  # we can do this because the clusters are already extremely well seperated
  
  log_marglik = 0
  for(g in 1:G){
    #browser()
    # define setting for this particular class
    n_g = sum(C_vec==g)
    y_g = y[C_vec==g,]
    beta_g = beta#s[,g]
    lambda_g = lambda
    nu_g = nu
    alpha_g = alpha_0
    
    # updated parameters on the conjugate prior (see Gelman et al)
    ybar_g = colMeans(y_g)
    beta_ng = (1/(1+n_g/kappa_0))*beta_g+ybar_g*n_g/(kappa_0+n_g)
    kappa_ng = kappa_0 + n_g
    nu_ng = 2*nu_g + n_g
    
    S_ng = var(y_g)*(n_g-1)
    lambda_ng = 2*lambda_g + S_ng + (t(t(ybar_g))-t(t(beta_g)))%*%t(t(t(ybar_g))-t(t(beta_g))) *(kappa_0*n_g)/(kappa_0+n_g)
    lambda_ng = lambda_ng/2
    nu_ng = nu_ng/2
    #browser()
    # compute marginal likelihood via Bayes' rule
    mu_g = mustars[,g]
    sigma_g = diag(R) # result should not change with sigma_g,mu_g
    log_prior_g = sum(dinvgamma(diag(sigma_g),nu_g,diag(lambda_g),log=TRUE)) + mvtnorm::dmvnorm(mu_g,beta_g,sigma_g/kappa_0,log=TRUE)
    #log_prior_g = dinvwishart(sigma_g,nu_g,lambda_g,log=TRUE) + mvtnorm::dmvnorm(mu_g,beta_g,sigma_g/kappa_0,log=TRUE)
    loglik_g = sum(mvtnorm::dmvnorm(y_g,mu_g,sigma_g,log=TRUE))  
    logpost_g = sum(dinvgamma(diag(sigma_g),nu_ng,diag(lambda_ng),log=TRUE)) + mvtnorm::dmvnorm(mu_g,beta_ng,sigma_g/kappa_ng,log=TRUE)
    (log_marglik_g = log_prior_g + loglik_g - logpost_g)
    #browser()
    # (log_marglik_g = (nu_g/2)*sum(log(eigen(lambda_g)$values))-(nu_g*R/2)*log(2)-lmvgamma(nu_g/2,R)+
    #     (nu_ng*R/2)*log(2)+lmvgamma(nu_ng/2,R)+(-nu_ng/2)*sum(log(eigen(lambda_ng)$values))-
    #     (n_g*R)*log(sqrt(2*pi))-log(kappa_ng)*R/2+log(kappa_0)*R/2)
    
    log_marglik = log_marglik + log_marglik_g
  }
  
  # log_prior_given_c = sum(sapply((1:G)[taus_g!=0], function(g) log(taus_g[g])*sum(C_vec==g)))
  ns = sapply(1:G,function(g) sum(C_vec==g))
  lprior_z = lgamma(sum(alpha_0)) - lgamma(sum(alpha_0)+n) + sum(lgamma(ns+alpha_0)-lgamma(alpha_0))
  
  log_marglik = log_marglik +lprior_z + lfactorial(G) # only if there is a symmetric prior
  return(log_marglik)
}

logprior_gmm_gaussmulti_vii <- function(sims, nu, lambda, beta, alpha_0, kappa_0) {
  
  #browser()
  iters = dim(sims)[1]
  G = dim(sims)[2]
  R = nrow(lambda)
  ### BEGIN TEST ###
  #library(extraDistr)
  logprior_sigmas = numeric(iters)
  logprior_mus = numeric(iters)

  for(g in 1:G){
    sigmas = exp(sims[, g, (R+1):(2*R)])
    logdinvgamma_mat = t(matrix(LaplacesDemon::dinvgamma(t(sigmas), nu, diag(lambda),log=TRUE),
                                ncol=iters,
                                nrow=R))
    logprior_sigmas = logprior_sigmas + rowSums(logdinvgamma_mat + log(sigmas)) # add Jacobian
    
    mus = sims[, g, 1:R]
    params_mat = cbind(mus,
                       log(sigmas/kappa_0))
    logprior_mus = logprior_mus + 
      c(mvn_loglik_list_matrix_cpp(matrix(beta,nrow=1,ncol=R), params_mat))
  }
  pis = sims[, , dim(sims)[3]]
  logprior_pis = rep(-Inf,iters)
  
  # check that all pis fall within the simplex
  pis_constraint = !is.infinite(rowSums(log(pis>0))) & (rowSums(pis)<=1+1e-10)
  
  logprior_pis[pis_constraint] = LaplacesDemon::ddirichlet(x=pis[pis_constraint,],
                                                           alpha=alpha_0,log=TRUE)
  #logprior_pis = LaplacesDemon::ddirichlet(x=pis,alpha=alpha_0,log=TRUE)
  logpriors = logprior_mus + logprior_sigmas + logprior_pis

  ### END TEST ###
  # tic()
  # num_cores <- detectCores()
  # num_use_cores = min(c(num_cores-2,9))
  # logpriors = simplify2array(mclapply(1:iters,
  #                      function(i) logprior_gmm_i_gaussmulti_vii(sims[i,,], nu, lambda, beta, alpha_0, kappa_0, G),
  #                      mc.cores = num_use_cores))
  # toc()
  return(logpriors)
  
}

logprior_gmm_i_gaussmulti_vii <- function(sim, nu, lambda, beta, alpha_0, kappa_0, G) {
  browser()
  d = length(beta)
  
  param_list = transform_to_params_vii(sim, d, G)
  
  pis = param_list$pis
  mus = param_list$mus
  sigmas = param_list$sigmas
  
  log_pis = log((sum(pis[-1])<=1)&(mean(pis>0)==1))
  if(!is.infinite(log_pis)){
    log_pis = log((sum(pis[-1])<=1)&mean(pis>0))+LaplacesDemon::ddirichlet(x=pis,alpha=alpha_0,log=TRUE)
  }
  
  # sigmas are added due to the chain rule of the log transform
  log_sigmas = try(sum(sapply(1:G, function(g) log(diag(sigmas[[g]]))+LaplacesDemon::dinvgamma(diag(sigmas[[g]]),nu,diag(lambda),log=TRUE))))
  #log_sigmas = try(sum(dInvWishart(simplify2array(sigmas),df=nu,Sigma=lambda,log=TRUE)))
  if(is.character(log_sigmas)|is.na(log_sigmas)){
    log_sigmas = -Inf
  }
  
  log_mus = try(sum(sapply(1:G, function(g) mvtnorm::dmvnorm(mus[g,],mean=beta,sigmas[[g]]/kappa_0,log=TRUE))))
  if(is.character(log_mus)){
    log_mus = -Inf
  }
  
  return(log_pis+log_sigmas+log_mus)
  
}

p0hat_gaussmulti_vii <- function(y, sims) {
  
  #browser()
  n = nrow(y)
  iters = dim(sims)[1]
  G = dim(sims)[2]
  
  # find the maximum entries
  params_mat = sims[,1,-dim(sims)[3]]
  maxmat = mvn_loglik_list_matrix_cpp(y, params_mat) +
    matrix(rep(log(sims[,1,dim(sims)[3]]),n),nrow=iters,ncol=n)
  test=maxmat
  for(g in 2:G){
    params_mat = sims[,g,-dim(sims)[3]]
    testmat = mvn_loglik_list_matrix_cpp(y, params_mat) + 
      matrix(rep(log(sims[,g,dim(sims)[3]]),n),nrow=iters,ncol=n)
    maxmat =  matrix(matrixStats::rowMaxs(cbind(c(maxmat),
                                                  c(testmat))),
                     nrow=iters,
                     ncol=n)
  }
  
  # divide by the maximum and sum (for numerical stability)
  summat = matrix(0, nrow=iters, ncol=n)
  for(g in 1:G){
    params_mat = sims[,g,-dim(sims)[3]]
    summat = summat + 
      exp(mvn_loglik_list_matrix_cpp(y, params_mat) + 
            matrix(rep(log(sims[,g,dim(sims)[3]]),n),nrow=iters,ncol=n) -
            maxmat)
  }
  
  # divide by the sum
  zarray = array(dim=c(iters, G, n))
  for(g in 1:G){
    params_mat = sims[,g,-dim(sims)[3]]
    zarray[,g,] = exp(mvn_loglik_list_matrix_cpp(y, params_mat) + 
      matrix(rep(log(sims[,g,dim(sims)[3]]),n),nrow=iters,ncol=n) -
      maxmat - log(summat))
  }
  
  # transform to matrix format
  Zhat = apply(zarray,1,function(mat) apply(mat,2,which.max))
  p0hat = mean(sapply(1:G, function(g) mean(exp(rowSums(log(1-zarray[,g,]))))))
  return(list(p0hat=p0hat,Zhat=Zhat))
  
  # num_cores <- detectCores()
  # num_use_cores = min(c(num_cores-2,9))
  # # p0hats = simplify2array(mclapply(1:iters,
  # #                                  function(i) p0hat_i_vii(y, sims[i,,], G),
  # #                                  mc.cores = num_use_cores))
  # p0hats = simplify2array(lapply(1:iters,
  #                                  function(i) p0hat_i_vii(i, y, sims[i,,], G)))
  # #browser()
  # return(list(p0hat=mean(p0hats[1,]),Zhat=p0hats[-1,]))
  
}

# p0hat_i_vii  <- function(i, y, sim, G) {
#   #print(paste0("i = ",i))
#   #browser()
#   d = dim(y)[2]
#   param_list = transform_to_params_vii(sim, d, G)
#   
#   sigmas = param_list$sigmas
#   #browser()
#   library(mvtnorm)
#   postprob_mat = simplify2array(lapply(1:G,function(g) log(param_list$pis[g]) + 
#                                          dmvnorm(y, param_list$mus[g,], 
#                                                           sigmas[[g]],log=TRUE)))
#   maxlogrows = do.call(pmax, c(as.data.frame(postprob_mat)))
#   postprob_mat_normalized = exp(postprob_mat - maxlogrows) / rowSums(exp(postprob_mat - maxlogrows))
#   
#   p0estim = mean(sapply(1:G, function(g) prod(1-postprob_mat_normalized[,g])))
#   return(c(p0estim,apply(postprob_mat_normalized,1,which.max)))
# }

loglik_gmm_gaussmulti_vii <- function(y, sims){
  #browser()
  iters = dim(sims)[1]
  G = dim(sims)[2]
  
  ### BEGIN TEST ###
  # find the maximum entries
  params_mat = sims[,1,-dim(sims)[3]]
  maxmat = mvn_loglik_list_matrix_cpp(y, params_mat) +
    matrix(rep(log(sims[,1,dim(sims)[3]]),n),nrow=iters,ncol=n)
  test=maxmat
  for(g in 2:G){
    params_mat = sims[,g,-dim(sims)[3]]
    pivec = sims[,g,dim(sims)[3]]
    pivec[pivec<=0] = 0
    testmat = mvn_loglik_list_matrix_cpp(y, params_mat) + 
      matrix(rep(log(pivec),n),nrow=iters,ncol=n)
    maxmat =  matrix(matrixStats::rowMaxs(cbind(c(maxmat),
                                                c(testmat))),
                     nrow=iters,
                     ncol=n)
  }
  
  # divide by the maximum and sum (for numerical stability)
  summat = matrix(0, nrow=iters, ncol=n)
  for(g in 1:G){
    params_mat = sims[,g,-dim(sims)[3]]
    pivec = sims[,g,dim(sims)[3]]
    pivec[pivec<=0] = 0
    summat = summat + 
      exp(mvn_loglik_list_matrix_cpp(y, params_mat) + 
            matrix(rep(log(pivec),n),nrow=iters,ncol=n) -
            maxmat)
  }
  pis = sims[, , dim(sims)[3]]
  # check that all pis fall within the simplex
  pis_constraint = !is.infinite(rowSums(log(pis>0))) & (rowSums(pis)<=1+1e-10)
  logliks=rowSums(log(summat) + maxmat)
  logliks[!pis_constraint] = -Inf # if pi lies outside of the simplex
  
  ### END TEST ###
  
  # num_cores <- detectCores()
  # num_use_cores = min(c(num_cores-2,9))
  # logliks = simplify2array(mclapply(1:iters,
  #                    function(i) loglik_gmm_i_gaussmulti_vii(y, sims[i,,]),
  #                    mc.cores = num_use_cores))
  return(logliks)
}

transform_to_matrix_vii = function(uppertri,R){
  A = matrix(0, R, R)
  A[upper.tri(A, diag = TRUE)] = uppertri
  A = A + t(A)
  diag(A) = diag(A) / 2
  return(A)
}

transform_to_params_vii = function(sim, d, G){
  #browser()
  index = 0
  mus = sim[,(index+1):(index+d)]
  index = index+d
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  
  sigmas = lapply(1:G, function(g) diag(exp(sim[g,(index+1):(index+d)])))
  index = index + d
  
  pis = sim[,index+1]
  
  return(list(mus=mus,sigmas=sigmas,pis=pis))
}

# ASSUMING SIGMA IS THE ACTUAL COVARIANCE MATRIX (NOT ITS INVERSE)
# loglik_gmm_i_gaussmulti_vii <- function(y, sim) {
#   
#   #print("likelihood function: start")
#   browser()
#   G = nrow(sim)
#   n = dim(y)[1]
#   d = dim(y)[2]
#   
#   param_list = transform_to_params_vii(sim, d, G)
#   
#   pis = param_list$pis
#   mus = param_list$mus
#   sigmas = param_list$sigmas
#   
#   isinfinite = !((sum(pis[-1])<=1)&(mean(pis>0)==1)&(!is.character(try(dInvWishart(simplify2array(sigmas),df=R,Sigma=diag(R),log=TRUE)))))
#   if(isinfinite){
#     log_sum_lik = -Inf # check for invalid values (can happen with MC)
#   } else{
#     log_sum_lik = mvnfast::dmixn(X=y,mus,sigmas,pis,log=TRUE)
#   }
#   return(sum(log_sum_lik))
# }


logposty_gaussmulti_vii = function(sims,y,nu,alpha_0_constant){
  G = dim(sims)[2]
  alpha_0 = rep(alpha_0_constant,G)
  
  beta = calc_beta(y)
  lambda = calc_lambda_vii(y,nu,G)
  kappa_0 = calc_kappa_0(y)
  #browser()
  logliks  = loglik_gmm_gaussmulti_vii(y,sims)
  logpriors = logprior_gmm_gaussmulti_vii(sims, nu, lambda, beta, alpha_0, kappa_0) 
  return(logliks + logpriors)
}


### VII model ###


### VVV model (no transform) ###

calc_lambda = function(y,nu,G) {
  #browser()
  set.seed(2025)
  res=Mclust(y, G=G,verbose=FALSE)
  
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  varymclust = matrix(rowSums(simplify2array(mclapply(1:G,function(g) c(res$parameters$variance$sigma[,,g])))/G),
                      nrow=nrow(res$parameters$variance$sigma[,,1]),
                      ncol=ncol(res$parameters$variance$sigma[,,1]))
  #diag(var(y)/(G^(R/2)))
  #browser()
  return(varymclust*(nu+ncol(y)+1))
}

calc_kappa_0 = function(y){
  kappa_0 = 0.00001#.001
  #kappa_0=1/diff(range(y))^2
  return(kappa_0)
}

# combines the sampling of y with the gibbs sampling of mu
y_theta_sampler_gaussmulti = function(n, nu, alpha_0,
                                      mustars,sigmastars,taustars,
                                      init,iters,burn_in = 2000,seed=2024){
  browser()
  G = length(alpha_0)
  y = rdata_gaussmulti(n,mustars,taustars,sigmastars,seed=seed)
  
  # choose beta and lambda via the data
  beta = calc_beta(y)
  lambda = calc_lambda(y,nu,G)
  kappa_0 = calc_kappa_0(y)
  
  R = ncol(y)
  browser()
  
  # initialize via Mclust
  Cs_init = Mclust(y, G=G)$classification
  
  (log_marglik = log_true_marglik_gauss_multi(y, nu, lambda, alpha_0, kappa_0, beta, mustars))
  tic()
  posterior_sample = gibbs_sampling_gaussmulti(iters+burn_in, Cs_init=Cs_init, y, 
                                               alpha_0, kappa_0, nu, lambda, beta ,seed=seed)
  toc()
  posterior_sample$theta = posterior_sample$theta[-(1:burn_in),,]
  posterior_sample$C_mat = posterior_sample$C_mat[-(1:burn_in),]

  return(list(results=posterior_sample$theta,
              alloc_vec=posterior_sample$C_mat,
              name="GIBBS", y=y, truth=log_marglik))
}

# used to determine the hyperparameter beta of the prior
calc_beta = function(y){
  return(colMeans(y))
}

# the gibbs sampler
gibbs_sampling_gaussmulti = function(iters, Cs_init=Cs_init, y,
                                     alpha_0, kappa_0, nu, lambda, beta ,seed=seed){
  set.seed(seed)
  #browser()
  G = length(alpha_0)
  R = ncol(y)
  n = nrow(y)
  #browser()
  C_mat = matrix(nrow=iters,ncol=n)
  theta = array(dim=c(iters,G,1+R+(R*(R-1)/2+R))) 
  
  C_mat[1,] = Cs_init
  
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  
  tic()
  for(i in 2:iters){
    if(round(i/100)==i/100){
      print(i)
    }
    C_vec = C_mat[i-1,]
    theta_i = rgibbs_theta_gaussmulti(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed=((seed*iters):((seed+1)*(iters)))[i-1])
    #theta_i = rgibbs_theta_gaussmulti(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed=((seed*1000):((seed+1)*(1000)))[i-1])
    
    theta[i-1,,] = t(simplify2array(mclapply(1:G, function(g) c(theta_i[[g]]$mu_g,theta_i[[g]]$Sigma_g[upper.tri(theta_i[[g]]$Sigma_g,diag=TRUE)],theta_i[[g]]$pi_g),mc.cores = num_use_cores)))

    C_vec_i = rgibbs_C_vec_gaussmulti(y,theta_i,seed=i)
    C_mat[i,] = C_vec_i
    #toc()
  }
  #browser()
  C_vec = C_mat[iters,]
  theta_i = rgibbs_theta_gaussmulti(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed=iters)
  
  theta[iters,,] = t(simplify2array(mclapply(1:G, function(g) c(theta_i[[g]]$mu_g,theta_i[[g]]$Sigma_g[upper.tri(theta_i[[g]]$Sigma_g,diag=TRUE)],theta_i[[g]]$pi_g),mc.cores = num_use_cores)))
  toc()
  #browser()
  
  posterior_sample = list(theta=theta,C_mat = C_mat)
  
  return(posterior_sample)
}

p0hat_gaussmulti <- function(y, sims) {
  #browser()
    
  iters = dim(sims)[1]
  G = dim(sims)[2]
  
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  p0hats = simplify2array(mclapply(1:iters,
                       function(i) p0hat_i(y, sims[i,,], G),
                       mc.cores = num_use_cores))
  return(list(p0hat=mean(p0hats[1,]),Zhat=p0hats[-1,]))
}

p0hat_i  <- function(y, sim, G) {
  #browser()
  d = dim(y)[2]
  param_list = transform_to_params(sim,d,G)
  logcholsigmas = param_list$sigmas
  
  cholsigmas = lapply(1:G, function(g) logcholsigmas[[g]] - diag(diag(logcholsigmas[[g]])) + diag(diag(exp(logcholsigmas[[g]]))))
  for(g in 1:G){
    cholsigmas[[g]][upper.tri(cholsigmas[[g]])] = 0
  }
  
  sigmas = lapply(1:G, function(g) cholsigmas[[g]] %*% t(cholsigmas[[g]]))
  #browser()
  library(mvtnorm)
  postprob_mat = simplify2array(lapply(1:G,function(g) log(param_list$pis[g]) + 
                                           dmvnorm(y, param_list$mus[g,], 
                                                            sigmas[[g]],log=TRUE)))
  maxlogrows = do.call(pmax, c(as.data.frame(postprob_mat)))
  postprob_mat_normalized = exp(postprob_mat - maxlogrows) / rowSums(exp(postprob_mat - maxlogrows))
  p0estim = mean(sapply(1:G, function(g) prod(1-postprob_mat_normalized[,g])))
  return(c(p0estim,apply(postprob_mat_normalized,1,which.max)))
}

# p0hat_gaussmulti_vii <- function(y, theta, G) {
#   
#   #browser()
#   iters = nrow(theta)
#   
#   num_cores <- detectCores()
#   num_use_cores = min(c(num_cores-2,9))
#   p0hats = simplify2array(mclapply(1:iters,
#                                    function(i) p0hat_i_vii(y, theta[i,], G),
#                                    mc.cores = num_use_cores))
#   #browser()
#   return(list(p0hat=mean(p0hats[1,]),Zhat=p0hats[-1,]))
#   
# }
# 
# p0hat_i_vii  <- function(y, theta, G) {
#   browser()
#   R = dim(y)[2]
#   param_list = transform_to_params_vii(theta,G,R)
#   
#   sigmas = param_list$sigmas
#   browser()
#   postprob_mat = simplify2array(lapply(1:G,function(g) log(param_list$pis[g]) + 
#                                          mvtnorm::dmvnorm(y, param_list$mus[g,], 
#                                                           sigmas[[g]],log=TRUE)))
#   maxlogrows = do.call(pmax, c(as.data.frame(postprob_mat)))
#   postprob_mat_normalized = exp(postprob_mat - maxlogrows) / rowSums(exp(postprob_mat - maxlogrows))
#   
#   p0estim = mean(sapply(1:G, function(g) prod(1-postprob_mat_normalized[,g])))
#   return(c(p0estim,apply(postprob_mat_normalized,1,which.max)))
# }

# sampling conditioned on C
rgibbs_C_vec_gaussmulti = function(y,theta_i,seed){
  set.seed(seed)
  G=length(theta_i)
  R=ncol(y)
  n=nrow(y)
  
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  #browser()
  
  # log_dmvnorm_mat <- function(x, mu, Sigma) {
  #   x <- as.matrix(x)
  #   mu <- as.numeric(mu)
  #   
  #   n <- nrow(x)
  #   d <- ncol(x)
  #   
  #   stopifnot(length(mu) == d)
  #   
  #   Q <- solve(Sigma)
  #   logdet <- as.numeric(determinant(Sigma, logarithm = TRUE)$modulus)
  #   
  #   # center rows
  #   delta <- sweep(x, 2, mu, "-")   # n × d
  #   
  #   # quadratic forms: diag(delta %*% Q %*% t(delta))
  #   quad <- rowSums((delta %*% Q) * delta)
  #   
  #   -0.5 * (
  #     d * log(2 * pi) +
  #       logdet +
  #       quad
  #   )
  # }
  # tic()
  # log_dmvnorm_mat(y, theta_i[[1]]$mu_g, 
  #                 theta_i[[1]]$Sigma_g)
  # toc()
  # postprob_mat = simplify2array(mclapply(1:G,function(g) log(theta_i[[g]]$pi_g) + 
  #                                          log_dmvnorm_mat(y, theta_i[[g]]$mu_g, 
  #                                                          theta_i[[g]]$Sigma_g),mc.cores = num_use_cores))
  # tic()
  # mvtnorm::dmvnorm(y, theta_i[[1]]$mu_g, 
  #                  theta_i[[1]]$Sigma_g,log=TRUE)
  # toc()
  library(mvtnorm)
  postprob_mat = simplify2array(mclapply(1:G,function(g) log(theta_i[[g]]$pi_g) + 
                                           dmvnorm(y, theta_i[[g]]$mu_g,
                                                   theta_i[[g]]$Sigma_g,log=TRUE),mc.cores = num_use_cores))
  
  
  # tic()
  # for(i in 1:20000){
  #   maxlogrows1 = apply(postprob_mat,1,max)
  # }
  # toc()
  # 
  # 
  # tic()
  # for(i in 1:20000){
  #  maxlogrows2 = do.call(pmax, c(as.data.frame(postprob_mat)))
  # }
  # toc()
  # this one is faster
  
  # normalize to deal with potential numeric issues
  maxlogrows = do.call(pmax, c(as.data.frame(postprob_mat)))
  postprob_mat_normalized = exp(postprob_mat - maxlogrows) / rowSums(exp(postprob_mat - maxlogrows))
  p0estim = mean(sapply(1:G, function(g) prod(1-postprob_mat_normalized[,g])))
  # postprobmat_test = t(matrix(c(1/4,2/4,1/4,0/4,3/4,1/4,0/4,0/4),nrow=G))
  # linearized sampler from the posterior (works if there are no ties)
  
  # matrix of cumulative probabilities
  postprob_mat_cumul = postprob_mat_normalized + 
    matrix(rowSums(simplify2array(
      mclapply(1:G,
               function(g) c(rep(0,n*g),
                             rep(c(postprob_mat_normalized)[(n*(g-1)+1):(n*g)],G-g)), 
               mc.cores = num_use_cores))),nrow=n)
  
  # random draw from the cumulative probabilities
  postrob_mat_randomized = matrix(c(runif(n) <= postprob_mat_cumul + 0)*rep(G:1,each=n),nrow=n)
  
  # taking the argmax (linearized)
  C_vec_i = G-do.call(pmax, c(as.data.frame(postrob_mat_randomized)))+1
  #browser()
  #postprobvec = c(2/8,1/8,5/8)
  #table(sapply(1:10000000,function(s) which.max(runif(1) <= cumsum(postprobvec))))/10000000
  return(C_vec_i)
}

# sampling conditioned on theta
rgibbs_theta_gaussmulti = function(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed){
  
  G=length(alpha_0)
  alpha = alpha_0 + sapply(1:G, function(g) sum(C_vec==g))
  pis = rdirichlet(1, alpha) 
  #browser()
  rgibbs_theta_g = function(g){
    set.seed(seed+g)
    # define setting for this particular class
    n_g = sum(C_vec==g)
    y_g = y[C_vec==g,]
    beta_g = beta#s[,g]
    lambda_g = lambda
    nu_g = nu
    alpha_g = alpha_0
    
    # updated parameters on the conjugate prior (see Gelman et al)
    
    if(n_g==0){
      # set to prior if there is no information
      nu_ng = nu_g
      lambda_ng = lambda_g
      beta_ng = beta_g
      kappa_ng = kappa_0
    } else if (n_g==1){
      ybar_g = y_g
      S_ng = t(y_g)%*% t(t(y_g))
      
      kappa_ng = kappa_0 + n_g
      nu_ng = nu_g + n_g
      beta_ng = (1/(1+n_g/kappa_0))*beta_g+ybar_g*n_g/(kappa_0+n_g)
      lambda_ng = lambda_g + S_ng + t(t(t(ybar_g))-t(beta_g))%*%(t(t(ybar_g))-t(beta_g)) *(kappa_0*n_g)/(kappa_0+n_g)
      beta_ng = t(beta_ng)
      
    } else{
      ybar_g = colMeans(y_g)
      S_ng = var(y_g)*(n_g-1)
      beta_ng = (1/(1+n_g/kappa_0))*beta_g+ybar_g*n_g/(kappa_0+n_g)
      kappa_ng = kappa_0 + n_g
      nu_ng = nu_g + n_g
      lambda_ng = lambda_g + S_ng + (t(t(ybar_g))-t(t(beta_g)))%*%t(t(t(ybar_g))-t(t(beta_g))) *(kappa_0*n_g)/(kappa_0+n_g)
    }
    
    # draw from the posterior given Z
    Sigma_g = CholWishart::rInvWishart(1, nu_ng, lambda_ng)[,,1]
    mu_g = mvtnorm::rmvnorm(1,mean=beta_ng,
                            sigma=Sigma_g/kappa_ng)
    return(list(pi_g=pis[g],mu_g=mu_g,Sigma_g=Sigma_g))
  }
  #browser()
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  theta_i = mclapply(1:G,function(g) rgibbs_theta_g(g),mc.cores = num_use_cores)
  return(theta_i)
  
}


# samples from the prior and returns the loglikelihood
# the prior mean beta needs to be set within the function, since it depends on the data

prior_sampler_marglik_gaussmulti = function(y, nu, iters, alpha_0, seed=2024){
  #browser()
  
  # specification of the hyperparameters that determine the prior
  R = ncol(y)
  G = length(alpha_0)
  
  beta = calc_beta(y)
  lambda = calc_lambda(y, nu,G)
  kappa_0 = calc_kappa_0(y)
  
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  
  # sample from the prior
  prior_sample_taus = t(simplify2array(mclapply(1:iters,function(i) rdirichlet(1, alpha_0)[1,],mc.cores = num_use_cores)))
  uppertri_length = R*(R-1)/2+R
  prior_sample_sigmas = t(simplify2array(mclapply(1:iters, function(i) c(sapply(1:G, function(g) CholWishart::rInvWishart(1,nu,lambda)[,,1][upper.tri(matrix(ncol=R,nrow=R), diag=TRUE)])))))
  library(mvtnorm)
  prior_sample_means = t(simplify2array(mclapply(1:iters, 
                                                 function(i) c(sapply(1:G, function(g) rmvnorm(1,mean=beta,
                                                                                                        sigma=transform_to_matrix(prior_sample_sigmas[i,((g-1)*uppertri_length+1):(g*uppertri_length)],R)/kappa_0))), 
                                                 mc.cores = num_use_cores)))
  theta = cbind(prior_sample_means,prior_sample_sigmas, prior_sample_taus)
  # tic()
  # logliks = loglik_gmm_i(y,theta[1,],G,1)
  # toc()
  mc_estim_partial = loglik_gmm_gaussmulti(y,theta,G)

  return(mc_estim_partial)
}

# calculates the true marginal likelihood given the data
log_true_marglik_gauss_multi = function(y, nu, lambda, alpha_0, kappa_0, beta, mustars){
  
  R = ncol(lambda)
  G = length(alpha_0)
  C_vec = G-rowSums(sapply(1:G, function(g) rowSums(y) <= (R*mustars[1,]+100)[g]))+1
  #C_vec = G-(y[,1] <= beta) 
  # we can do this because the clusters are already extremely well seperated
  
  log_marglik = 0
  for(g in 1:G){
    #browser()
    # define setting for this particular class
    n_g = sum(C_vec==g)
    y_g = y[C_vec==g,]
    beta_g = beta#s[,g]
    lambda_g = lambda
    nu_g = nu
    alpha_g = alpha_0
    
    # updated parameters on the conjugate prior (see Gelman et al)
    ybar_g = colMeans(y_g)
    beta_ng = (1/(1+n_g/kappa_0))*beta_g+ybar_g*n_g/(kappa_0+n_g)
    kappa_ng = kappa_0 + n_g
    nu_ng = nu_g + n_g
    
    S_ng = var(y_g)*(n_g-1)
    lambda_ng = lambda_g + S_ng + (t(t(ybar_g))-t(t(beta_g)))%*%t(t(t(ybar_g))-t(t(beta_g))) *(kappa_0*n_g)/(kappa_0+n_g)
    
    # compute marginal likelihood via Bayes' rule
    mu_g = mustars[,g]
    sigma_g = diag(R) # result should not change with sigma_g,mu_g
    #log_prior_g = dinvwishart(sigma_g,nu_g,lambda_g,log=TRUE) + mvtnorm::dmvnorm(mu_g,beta_g,sigma_g/kappa_0,log=TRUE)
    #loglik_g = sum(mvtnorm::dmvnorm(y_g,mu_g,sigma_g,log=TRUE))  
    #logpost_g = dinvwishart(sigma_g,nu_ng,lambda_ng,log=TRUE) + mvtnorm::dmvnorm(mu_g,beta_ng,sigma_g/kappa_ng,log=TRUE)
    #(log_marglik_g = log_prior_g + loglik_g - logpost_g)
    #browser()
    (log_marglik_g = (nu_g/2)*sum(log(eigen(lambda_g)$values))-(nu_g*R/2)*log(2)-lmvgamma(nu_g/2,R)+
        (nu_ng*R/2)*log(2)+lmvgamma(nu_ng/2,R)+(-nu_ng/2)*sum(log(eigen(lambda_ng)$values))-
        (n_g*R)*log(sqrt(2*pi))-log(kappa_ng)*R/2+log(kappa_0)*R/2)
    
    log_marglik = log_marglik + log_marglik_g
  }
  
  # log_prior_given_c = sum(sapply((1:G)[taus_g!=0], function(g) log(taus_g[g])*sum(C_vec==g)))
  ns = sapply(1:G,function(g) sum(C_vec==g))
  lprior_z = lgamma(sum(alpha_0)) - lgamma(sum(alpha_0)+n) + sum(lgamma(ns+alpha_0)-lgamma(alpha_0))
  
  log_marglik = log_marglik +lprior_z + lfactorial(G) # only if there is a symmetric prior
  return(log_marglik)
}

# simulates the data given the parameters
rdata_gaussmulti = function(n,mustars,taus_stars,sigmas_stars,seed=2024){
  set.seed(seed)
  #browser()
  G = ncol(mustars)
  R = nrow(mustars)
  
  C = apply(rmultinom(n=n,size=1,prob=taus_stars),2,function(x) which.max(x))
  y = matrix(nrow=n, ncol=R)
  for(g in 1:G){
    y[C==g,] = mvtnorm::rmvnorm(sum(C==g),mean=mustars[,g],sigma=sigmas_stars[,,g])
  }
  #browser()
  return(y)
}


logprior_gmm_gaussmulti <- function(theta, G, nu, lambda, beta, alpha_0, kappa_0) {
  
  #browser()
  iters = nrow(theta)
  
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  logpriors = mclapply(1:iters,
                       function(i) logprior_gmm_i_gaussmulti(theta[i,], G, nu, lambda, beta, alpha_0, kappa_0),
                       mc.cores = num_use_cores)
  return(simplify2array(logpriors))
  
}

logprior_gmm_i_gaussmulti <- function(theta, G, nu, lambda, beta, alpha_0, kappa_0) {
  browser()
  R = length(beta)
  
  param_list = transform_to_params(theta,G,R)
  
  pis = param_list$pis
  mus = param_list$mus
  sigmas = param_list$sigmas
  
  log_pis = log((sum(pis[-1])<=1)&(mean(pis>0)==1))
  if(!is.infinite(log_pis)){
    log_pis = log((sum(pis[-1])<=1)&mean(pis>0))+ddirichlet(x=pis,alpha=alpha_0,log=TRUE)
  }
  
  log_sigmas = try(sum(dInvWishart(simplify2array(sigmas),df=nu,Sigma=lambda,log=TRUE)))
  if(is.character(log_sigmas)){
    log_sigmas = -Inf
  }
  
  library(mvtnorm)
  log_mus = try(sum(sapply(1:G, function(g) dmvnorm(mus[g,],mean=beta,sigmas[[g]]/kappa_0,log=TRUE))))
  if(is.character(log_mus)){
    log_mus = -Inf
  }
  
  return(log_pis+log_sigmas+log_mus)
  
}

loglik_gmm_gaussmulti <- function(y, theta, G){
  browser()
  iters = nrow(theta)
  
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  logliks = mclapply(1:iters,
                     function(i) loglik_gmm_i_gaussmulti(y, theta[i,], G),
                     mc.cores = num_use_cores)
  return(simplify2array(logliks ))
}

transform_to_matrix = function(uppertri,R){
  A = matrix(0, R, R)
  A[upper.tri(A, diag = TRUE)] = uppertri
  A = A + t(A)
  diag(A) = diag(A) / 2
  return(A)
}

transform_to_params = function(sim, d, G){
  #browser()
  
  index = 0
  mus = sim[,(index+1):(index+d)]
  index = index+d
  num_cores <- detectCores()
  
  sigmas = lapply(1:G,
                  function(g) transform_to_matrix(sim[g,(index+1):(index+(d*(d-1)/2+d))],d))
  # logcholsigmas = lapply(1:G,
  #                        function(g) transform_to_matrix(sim[g,(index+1):(index+(d*(d-1)/2+d))],d))
  # cholsigmas = lapply(1:G, function(g) logcholsigmas[[g]] - diag(diag(logcholsigmas[[g]])) + diag(diag(exp(logcholsigmas[[g]]))))
  # for(g in 1:G){
  #   cholsigmas[[g]][upper.tri(cholsigmas[[g]])] = 0
  # }
  #sigmas = lapply(1:G, function(g) cholsigmas[[g]] %*% t(cholsigmas[[g]])) 
  index = index + (d*(d-1)/2+d)
  
  pis = sim[,index+1]
  
  return(list(mus=mus,sigmas=sigmas,pis=pis))
}

# ASSUMING SIGMA IS THE ACTUAL COVARIANCE MATRIX (NOT ITS INVERSE)
loglik_gmm_i_gaussmulti <- function(y, theta, G) {
  
  #print("likelihood function: start")
  browser()
  n = dim(y)[1]
  R = dim(y)[2]
  
  param_list = transform_to_params(theta,G,R)
  
  pis = param_list$pis
  mus = param_list$mus
  sigmas = param_list$sigmas
  
  isinfinite = !((sum(pis[-1])<=1)&(mean(pis>0)==1)&(!is.character(try(dInvWishart(simplify2array(sigmas),df=R,Sigma=diag(R),log=TRUE)))))
  if(isinfinite){
    log_sum_lik = -Inf # check for invalid values (can happen with MC)
  } else{
    log_sum_lik = mvnfast::dmixn(X=y,mus,sigmas,pis,log=TRUE)
  }
  return(sum(log_sum_lik))
}


logposty_gaussmulti = function(thetas, G, y, nu, alpha_0, kappa_0){
  browser()
  beta = calc_beta(y)
  lambda = calc_lambda(y,nu,G)
  kappa_0 = calc_kappa_0(y)
  
  iters = nrow(thetas)
  
  logliks  = loglik_gmm_gaussmulti(y,thetas,G)
  logpriors = logprior_gmm_gaussmulti(thetas, G, nu, lambda, beta, alpha_0, kappa_0) 
  return(logliks + logpriors)
}


### VVV model (no transform) ###

### VVV model (transform) ###

# combines the sampling of y with the gibbs sampling of mu
y_theta_sampler_gaussmulti_transformed = function(n, nu, alpha_0,
                                      mustars,sigmastars,taustars,
                                      init,iters,burn_in = 2000,seed=2024,y=NULL){
  #browser()
  G = length(alpha_0)
  isnully = is.null(y)
  if(isnully){
    y = rdata_gaussmulti(n,mustars,taustars,sigmastars,seed=seed)    
  }
  
  # choose beta and lambda via the data
  beta = calc_beta(y)
  lambda = calc_lambda(y,nu,G)
  kappa_0 = calc_kappa_0(y)
  
  d = ncol(y)
  #browser()
  
  # initialize via Mclust
  Cs_init = Mclust(y, G=G)$classification
  # res=Mclust(y, G=G)
  # res$parameters
  if(isnully){
    (log_marglik = log_true_marglik_gauss_multi(y, nu, lambda, alpha_0, kappa_0, beta, mustars))
  } else{
    log_marglik = 0 # presume truth is unknown if y is known
  }
  
  ### BEGIN TEST ###
  set.seed(1)
  tic()
  res <- gmm_gibbs_cpp(
    y = as.matrix(y),
    K = G,
    n_iter = iters + burn_in,
    beta0 = beta,
    kappa0 = kappa_0,
    nu0 = nu,
    Lambda0 = lambda,
    alpha0 = alpha_0,
    init = Cs_init - 1
  )
  # this is how you could transform them back if handed the lowerdiag values
  # testmat = matrix(0,nrow=R,ncol=R)
  # testmat[lower.tri(testmat, diag = TRUE)] = res$Sigma[[1]][1,]
  # testmat = t(testmat) + testmat
  # diag(testmat) = diag(testmat)/2
  # eigen(testmat)$values
  theta = array(dim=c(iters, G, d+d*(d+1)/2+1))
  for(g in 1:G){
    theta[, g, 1:d] = res$mu[-(1:burn_in),
                             ((g-1)*d+1):(g*d)]
    theta[, g, (d+1):(d+d*(d+1)/2)] = res$Sigma[-(1:burn_in),
                                            ((g-1)*(d*(d+1)/2)+1):(g*d*(d+1)/2)]
    theta[, g, d+d*(d+1)/2+1] = res$pi[-(1:burn_in),g]
  }
  #colSums(posterior_sample$theta[-(1:burn_in),g,1:R])/iters
  #colSums(theta[,g,1:R])/iters
  C_mat = t(res$z)[-(1:burn_in),] + 1
  toc()
  # res <- gmm_gibbs_cpp(
  #   y = y,
  #   K = 15,
  #   n_iter = 12000,
  #   beta0 = rep(0, 5),
  #   kappa0 = 0.01,
  #   nu0 = 50,
  #   Lambda0 = diag(5),
  #   alpha0 = rep(1, 15)
  # )
  # res <- gmm_gibbs_cpp(
  #   y = y,
  #   K = K,
  #   n_iter = 2000,
  #   beta0 = rep(0, d),
  #   kappa0 = 0.01,
  #   nu0 = d + 2,
  #   Lambda0 = diag(d),
  #   alpha0 = rep(1, K)
  # )
  # 
  ### END TEST ###
  
  # tic()
  # posterior_sample = gibbs_sampling_gaussmulti_transformed(iters+burn_in, Cs_init=Cs_init, y,
  #                                              alpha_0, kappa_0, nu, lambda, beta ,seed=seed)
  # toc()
  # theta = posterior_sample$theta[-(1:burn_in),,]
  # C_mat = posterior_sample$C_mat[-(1:burn_in),]
  #browser()
  return(list(results=theta,
              alloc_vec=C_mat,
              name="GIBBS", y=y, truth=log_marglik))
}

# the gibbs sampler
gibbs_sampling_gaussmulti_transformed = function(iters, Cs_init=Cs_init, y,
                                     alpha_0, kappa_0, nu, lambda, beta ,seed=seed){
  set.seed(seed)
  #browser()
  G = length(alpha_0)
  R = ncol(y)
  n = nrow(y)
  #browser()
  C_mat = matrix(nrow=iters,ncol=n)
  theta = array(dim=c(iters,G,1+R+(R*(R-1)/2+R))) 
  
  #C_mat[1,] = Cs_init
  
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  
  try(load("data/C_matG5R6.RData"))
  # if(iters==11000){ # TODO REMOVE
  #   load("data/theta.RData")
  #   C_mat = C_mat[1:iters,]
  #   theta = theta[1:iters,,]
  # } else{
  # reload if possible (to save time)
  #browser()
  if((max(C_mat[!is.na(C_mat)])!=G)|(ncol(C_mat)!=n)|(nrow(C_mat)!=iters)|
     (which.max(rowSums(is.na(C_mat)))==2)|(mean(C_mat[1,] == Cs_init)<1)){
    C_mat = matrix(nrow=iters,ncol=n)
    C_mat[1,] = Cs_init
  } else{
    load("data/thetaG5R6.RData")
  }
  #}
  

  tic()
  if(max(rowSums(is.na(C_mat)))>0){
    for(i in which.max(rowSums(is.na(C_mat))):iters){
      #tic()
      # if(i==21){
      #browser()
      # }
      #print(i)

      if(round(i/100)==i/100){
        save(C_mat,file="data/C_matG5R6.RData")
        save(theta,file="data/thetaG5R6.RData")
        print(i)
      }
      C_vec = C_mat[i-1,]
      theta_i = rgibbs_theta_gaussmulti(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed=((seed*iters):((seed+1)*(iters)))[i-1])
      #theta_i = rgibbs_theta_gaussmulti(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed=((seed*1000):((seed+1)*(1000)))[i-1])
      #browser()
      theta[i-1,,] = t(simplify2array(mclapply(1:G, function(g) c(theta_i[[g]]$mu_g,map_to_R(theta_i[[g]]$Sigma_g)[upper.tri(theta_i[[g]]$Sigma_g,diag=TRUE)],theta_i[[g]]$pi_g),mc.cores = num_use_cores)))
      #browser()
      C_vec_i = rgibbs_C_vec_gaussmulti(y,theta_i,seed=i)
      C_mat[i,] = C_vec_i
      #toc()
    }
    #browser()
    C_vec = C_mat[iters,]
    
    theta_i = rgibbs_theta_gaussmulti(y, C_vec, alpha_0, kappa_0, nu, lambda, beta, seed=iters)
    
    theta[iters,,] = t(simplify2array(mclapply(1:G, function(g) c(theta_i[[g]]$mu_g,map_to_R(theta_i[[g]]$Sigma_g)[upper.tri(theta_i[[g]]$Sigma_g,diag=TRUE)],theta_i[[g]]$pi_g),mc.cores = num_use_cores)))
  
  save(C_mat,file="data/C_matG5R6.RData")
  save(theta,file="data/thetaG5R6.RData")
  }
  #0.21*iters/60/60
  toc()
  #browser()
  
  posterior_sample = list(theta=theta,C_mat = C_mat)
  
  return(posterior_sample)
}

logprior_gmm_gaussmulti_transformed <- function(sims, nu, lambda, beta, alpha_0, kappa_0) {
  
  #browser()
  iters = dim(sims)[1]
  G = dim(sims)[2]
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  #browser()
  logpriors = mclapply(1:iters,
                       function(i) logprior_gmm_i_gaussmulti_transformed(sims[i,,], G, nu, lambda, beta, alpha_0, kappa_0),
                       mc.cores = num_use_cores)
  return(simplify2array(logpriors))
  
}

logprior_gmm_i_gaussmulti_transformed <- function(sim, G, nu, lambda, beta, alpha_0, kappa_0) {
  browser()
  d = length(beta)
  
  param_list = transform_to_params(sim,d,G)
  
  pis = param_list$pis
  mus = param_list$mus
  # sigmas = param_list$sigmas
  
  logcholsigmas = param_list$sigmas
  
  cholsigmas = lapply(1:G, function(g) logcholsigmas[[g]] - diag(diag(logcholsigmas[[g]])) + diag(diag(exp(logcholsigmas[[g]]))))
  for(g in 1:G){
    cholsigmas[[g]][upper.tri(cholsigmas[[g]])] = 0
  }
  
  sigmas = lapply(1:G, function(g) ((cholsigmas[[g]] %*% t(cholsigmas[[g]]))+t((cholsigmas[[g]] %*% t(cholsigmas[[g]]))))/2)
  browser() 
  # cholsigmas = lapply(1:G,function (g) t(chol(sigmas[[g]])))
  # logcholsigmas = lapply(1:G,function (g) t(chol(sigmas[[g]]))-diag(diag(chol(sigmas[[g]])))+diag(log(diag(chol(sigmas[[g]])))))
  logdetcholsigmas = sum(sapply(1:G, function(g) d*log(2)+sum(((d+1):2)*log(diag(cholsigmas[[g]])))))
  
  log_pis = log((sum(pis[-1])<=1)&(mean(pis>0)==1))
  if(!is.infinite(log_pis)){
    log_pis = log((sum(pis[-1])<=1)&mean(pis>0))+ddirichlet(x=pis,alpha=alpha_0,log=TRUE)
  }
  
  log_sigmas = try(sum(dInvWishart(simplify2array(sigmas),df=nu,Sigma=lambda,log=TRUE)))
  if(is.character(log_sigmas)){
    log_sigmas = -Inf
  }
  
  library(mvtnorm)
  log_mus = try(sum(sapply(1:G, function(g) dmvnorm(matrix(mus[g,],nrow=1),mean=beta,sigmas[[g]]/kappa_0,log=TRUE))))
  if(is.character(log_mus)){
    log_mus = -Inf
  }
  #browser()
  return(log_pis+log_sigmas+log_mus+logdetcholsigmas)
  
}

loglik_gmm_gaussmulti_transformed <- function(y, sims){
  #browser()
  iters = dim(sims)[1]
  G = dim(sims)[2]
  
  num_cores <- detectCores()
  num_use_cores = min(c(num_cores-2,9))
  logliks = mclapply(1:iters,
                     function(i) loglik_gmm_i_gaussmulti_transformed(y, sims[i,,], G),
                     mc.cores = num_use_cores)
  
  return(simplify2array(logliks ))
}

loglik_gmm_i_gaussmulti_transformed <- function(y, sim, G) {
  
  #print("likelihood function: start")
  browser()
  n = dim(y)[1]
  d = dim(y)[2]
  
  param_list = transform_to_params(sim, d, G)
  
  pis = param_list$pis
  mus = param_list$mus
  logcholsigmas = param_list$sigmas
  
  cholsigmas = lapply(1:G, function(g) logcholsigmas[[g]] - diag(diag(logcholsigmas[[g]])) + diag(diag(exp(logcholsigmas[[g]]))))
  for(g in 1:G){
    cholsigmas[[g]][upper.tri(cholsigmas[[g]])] = 0
  }
  
  #sigmas = lapply(1:G, function(g) cholsigmas[[g]] %*% t(cholsigmas[[g]]))
  sigmas = lapply(1:G, function(g) ((cholsigmas[[g]] %*% t(cholsigmas[[g]]))+t((cholsigmas[[g]] %*% t(cholsigmas[[g]]))))/2)
  #browser()
  isinfinite = !((sum(pis[-1])<=1)&(mean(pis>0)==1)&(!is.character(try(dInvWishart(simplify2array(sigmas),df=d,Sigma=diag(d),log=TRUE)))))
  if(isinfinite){
    log_sum_lik = -Inf # check for invalid values (can happen with MC)
  } else{
    log_sum_lik = mvnfast::dmixn(X=as.matrix(y),mus,sigmas,pis,log=TRUE)
  }
  browser()
  return(sum(log_sum_lik))
}


logposty_gaussmulti_transformed = function(sims, y, nu, alpha_0, kappa_0){
  #browser()
  beta = calc_beta(y)
  G=dim(sims)[2]
  lambda = calc_lambda(y,nu,G)
  kappa_0 = calc_kappa_0(y)
  
  logliks  = loglik_gmm_gaussmulti_transformed(y,sims)
  logpriors = logprior_gmm_gaussmulti_transformed(sims, nu, lambda, beta, alpha_0, kappa_0) 
  return(logliks + logpriors)
}


map_to_R = function(covmat){
  L = chol(covmat)
  diag(L) = log(diag(L))
  return(L)
}

### VVV model (transform) ###