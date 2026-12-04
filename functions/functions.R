library(mvtnorm)
library(sna)
library(mclust)
library(Matrix)
library(RSpectra)
library(elbow)
library(RcppArmadillo)
library(Rcpp)
library(igraph)
library(ClusterR)
library(discoveR)

sourceCpp("functions/gibbs.cpp")

gibbs_sampler <- function(Y, G, init="KMEANS", max_iterations=100, seed=2025,nb_rep_init=10)  {
  
  n = dim(Y)[1]
  
  tY = t(Y)
  
  maxcut <- log(.Machine$double.xmax) - log(G)
  mincut <- log(.Machine$double.xmin)
  
  # structures to store the samples of the Gibbs sampler
  #C = list()
  clusterList = list()
  tau = list()
  mu = list()
  lps = list()
  
  # init
  if(is.list(init)){
    print("manual init")
    clusterList[[1]] = init[[1]]
  } else{
    if(init == "KMEANS") {
      print("kmeans init")
      set.seed(seed)
      if(n>1000){
        reskmeans = MiniBatchKmeans(data=as.matrix(cbind(Y, t(Y))), 
                                    clusters = G, 
                                    batch_size = min(nrow(Y),1000), 
                                    num_init = nb_rep_init, 
                                    max_iters = 1000, 
                                    initializer = "kmeans++", 
                                    tol_optimal_init = 1e-6, 
                                    verbose=TRUE, seed=seed)
        clusterList[[1]] = predict_MBatchKMeans(as.matrix(cbind(Y, t(Y))),
                                                reskmeans$centroids) - 1
      } else{
        res = kmeans(cbind(Y, t(Y)), G, nstart = 10)$cluster
        clusterList[[1]] = res - 1
      }
      # C[[1]] = matrix(0, n, G)
      # C[[1]][cbind(1:n, cl)] = 1
      # C[[1]] = as(C[[1]], "sparseMatrix")
    }else if(init == "random"){
      print("random init")
      C = as(t(rmultinom(n, 1, rep(1/G, G))), "sparseMatrix")
      clusterList[[1]] = apply(C, 1, which.max) - 1
    }
  }
  tau[[1]] = rep(0, G) # cluster proportions
  mu[[1]] = matrix(0, G, G) # matrix of connection probabilities
  lps[[1]] = 0 # placeholder
  
  maxcut <- log(.Machine$double.xmax) - log(G)
  mincut <- log(.Machine$double.xmin)
  browser()
  set.seed(seed)
  res = Gibbs_EMstep_full(Y, tY, n, G, clusterList[[1]], tau[[1]], mu[[1]], max_iterations, mincut, maxcut)
  
  # for(t in 2:(max_iterations+1)) {
  #   if((t-1)%%1000 == 0) {
  #     cat("iteration ", t-1, "\n")
  #   }
  #   
  #   res_t = Gibbs_EMstep(Y, tY, n, G, C[[t-1]], tau[[t-1]], mu[[t-1]], mincut, maxcut)
  #   tau[[t]] = res_t$tau
  #   mu[[t]] = res_t$mu
  #   C[[t]] = res_t$C
  #   lps[[t]] = res_t$lps
  # }
  
  return(list(clusterList=res[[1]],lps=simplify2array(res[[2]])))#, tau=tau[[1]], mu=mu[[1]], lps=lps[-1]))
}
X = matrix(1,nrow=10,ncol=10)
diag(X)=0
X = Matrix(X,sparse=TRUE)
test = gibbs_sampler(X,2)
