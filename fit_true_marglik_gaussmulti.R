rm(list=ls())
library(mvtnorm)
library(sparsediscrim)
library(CholWishart)
library(parallel)
library(mvnfast)
library(LaplacesDemon)
library(tictoc)
library(mclust)

source("functions/pipeline.R")
source("functions/true_marglik_gaussmult_funcs.R")
library(thamesmix)

### BEGIN liver dataset ###

# real values
n = 345#178#345
G = 15#3#30
R = 5#27#5#6#6#27#6#57

# specification of the parameters from which the data is simulated
dist = 100
mustars_func = function(g) (t(matrix(rep(seq(dist,dist*g,dist),R),ncol=R,nrow=g)))
sigmastars_func = function(g) simplify2array(sapply(1:g,function(s) diag(R),simplify = FALSE))
taustars_func = function(g) rep(1/g,g)

# prior hyperparameters
# (the others depend on y and are thus defined within the function)
alpha_0_constant = 1
nu = 2

iters = 10000
burn_in = 2000
source("liver_data.R")
y = liver[,-(6:7)]

# n = 2524
# R = 82
# y_full = read.csv("Howell.csv")
# y_fulltest = read.csv("HowellTest.csv")
# y = as.matrix(read.csv("Howell.csv")[,-(1:4)])
# y[y_full[,2]=="F",]=y[y_full[,2]=="F",]*1.05

# library(MBCbook)
# n = 178
# R = 27
# data("wine27")
# dim(wine27)
# y = as.matrix(wine27[,-(28:29)])

results_T10000 = thames_pipeline(num_sims=1,
                                 logposty=function(sims,y) logposty_gaussmulti_vii(sims,y,nu,alpha_0_constant),
                                 p0hat=p0hat_gaussmulti_vii,
                                 loglik_partial=NULL,
                                 G_list=2:15, iters=iters/2,
                                 relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                 thames_algs = c("simple"),#c(permutations="permutations",simple="simple"),
                                 num_R=R,num_var_g=1+2*R,init=function(y) 1, # init is set within the function
                                 prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                 samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_vii(n,nu,rep(alpha_0_constant,g),
                                                                                                               mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                               init,2*iters,burn_in=burn_in,seed=seed,y=y)))

save(results_T10000,file=paste0('data/res_liver_T10000','.Rda'))
#load(file=paste0('data/res_liver_T10000','.Rda'))

marglik_res = rep(0,14)
marglik_res[1:3] = sapply(2:4,function(g) results_T10000$df_output$value[(results_T10000$df_output$estimate=="estim")&(results_T10000$df_output$G==g)])
for(g in 5:15){
  marglik_res[g-1] = compute_nobile_identity(logZhatGminus1 = marglik_res[g-2],
                                             p0hat_value = results_T10000$df_output$value[(results_T10000$df_output$estimate=="estim")&(results_T10000$df_output$G==g)],
                                             dirichlet_vec = rep(1,g),
                                             n=nrow(y))
}
marglik_res = matrix(marglik_res,nrow=1)
colnames(marglik_res) = c("",2:15)[-1]
write.csv(marglik_res,"data/marglik_res_liver.csv")
read.csv("data/marglik_res_liver.csv")

marglik_res_upper = rep(0,14)
marglik_res_upper[1:3] = sapply(2:4,function(g) results_T10000$df_output$value[(results_T10000$df_output$estimate=="upper")&(results_T10000$df_output$G==g)])
for(g in 5:15){
  marglik_res_upper[g-1] = compute_nobile_identity(logZhatGminus1 = marglik_res_upper[g-2],
                                             p0hat_value = results_T10000$df_output$value[(results_T10000$df_output$estimate=="upper")&(results_T10000$df_output$G==g)],
                                             dirichlet_vec = rep(1,g),
                                             n=nrow(y))
}
marglik_res_upper = matrix(marglik_res_upper,nrow=1)
colnames(marglik_res_upper) = c("",2:15)[-1]

marglik_res_lower = rep(0,14)
marglik_res_lower[1:3] = sapply(2:4,function(g) results_T10000$df_output$value[(results_T10000$df_output$estimate=="lower")&(results_T10000$df_output$G==g)])
for(g in 5:15){
  marglik_res_lower[g-1] = compute_nobile_identity(logZhatGminus1 = marglik_res_lower[g-2],
                                             p0hat_value = results_T10000$df_output$value[(results_T10000$df_output$estimate=="lower")&(results_T10000$df_output$G==g)],
                                             dirichlet_vec = rep(1,g),
                                             n=nrow(y))
}
marglik_res_lower = matrix(marglik_res_lower,nrow=1)
colnames(marglik_res_lower) = c("",2:15)[-1]

write.csv(marglik_res,"data/marglik_res_liver.csv")
read.csv("data/marglik_res_liver.csv")

marglik_res_with95CI = round(rbind(marglik_res_upper,
                                   marglik_res,
                                   marglik_res_lower),2)

write.csv(marglik_res_with95CI,"data/marglik_res_with95CI_liver.csv")
read.csv("data/marglik_res_with95CI_liver.csv")

co = results_T10000$co
co = matrix(co,nrow=1)
write.csv(co,"data/co_liver.csv")
read.csv("data/co_liver.csv")

liver_post_mean_vec = colMeans(results_T10000$thetastars[[3]][1,1,,1:20])
liver_post_mean = as.data.frame(rbind(liver_post_mean_vec[1:5],
                                      liver_post_mean_vec[6:10],
                                      liver_post_mean_vec[11:15],
                                      liver_post_mean_vec[16:20]))
colnames(liver_post_mean) = c("mcv","alkphos","sgpt","sgot","gammagt")
# mcv     corpuscular volume
# alkphos alkaline phosphotase
# sgpt    alanine aminotransferase
# sgot    aspartate aminotransferase
# gammagt gamma-glutamyl transpeptidase
write.csv(liver_post_mean,"data/liver_post_mean.csv")
read.csv("data/liver_post_mean.csv")

liver_post_sd_vec = sqrt(diag(cov(results_T10000$thetastars[[3]][1,1,,1:20])))
liver_post_sd = as.data.frame(rbind(liver_post_sd_vec[1:5],
                                    liver_post_sd_vec[6:10],
                                    liver_post_sd_vec[11:15],
                                    liver_post_sd_vec[16:20]))
colnames(liver_post_sd) = c("mcv","alkphos","sgpt","sgot","gammagt")
write.csv(liver_post_sd,"data/liver_post_sd.csv")
read.csv("data/liver_post_sd.csv")

### END liver dataset ###

### BEGIN SIMULATION STUDY G=15, R=5 ###

# real values
n = 345#2524#345
G = 15#3#30
R = 6#6#6#27#6#57

# specification of the parameters from which the data is simulated
dist = 100
mustars_func = function(g) (t(matrix(rep(seq(dist,dist*g,dist),R),ncol=R,nrow=g)))
sigmastars_func = function(g) simplify2array(sapply(1:g,function(s) diag(R),simplify = FALSE))
taustars_func = function(g) rep(1/g,g)

# prior hyperparameters
# (the others depend on y and are thus defined within the function)
alpha_0_constant = 1
nu = 2

iters = 200000##200000#10000#20000#50000
burn_in = 2000
results_T200000 = thames_pipeline(num_sims=1,
                                  logposty=function(sims,y) logposty_gaussmulti_vii(sims,y,nu,alpha_0_constant),
                                  p0hat=p0hat_gaussmulti_vii,
                                  loglik_partial=NULL,
                                  G_list=G, iters=iters/2,
                                  relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                  thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                  num_R=R,num_var_g=1+2*R,init=function(y) 1, # init is set within the function
                                  prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                  samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_vii(n,nu,rep(alpha_0_constant,g),
                                                                                                            mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                            init,2*iters,burn_in=burn_in,seed=seed)))
#save(results_T200000,file=paste0('data/res_G15R5_gaussmulti_T200000','.Rda'))
#load(file=paste0('data/res_G15R5_gaussmulti_T200000','.Rda'))
results_T200000$df_output

y=matrix(results_T200000$y_mat[1,1,1,],ncol=R)
params = results_T200000$thetastars[[1]][1,1,,]
lps = results_T200000$lps[1,1,1,]
truth = results_T200000$truth
sims = results_T200000$sims[[1]]

iters = 100000
results_T100000 = thames_pipeline(num_sims=1,
                                  logposty=function(sims,y) logposty_gaussmulti_vii(sims,y,nu,alpha_0_constant),
                                  p0hat=p0hat_gaussmulti_vii,
                                  loglik_partial=NULL,
                                  G_list=G, iters=iters/2,
                                  relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                  thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                  num_R=R,num_var_g=1+2*R,init=function(y) 1, # init is set within the function
                                  prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                  samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_vii(n,nu,rep(alpha_0_constant,g),
                                                                                                                mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                                init,2*iters,burn_in=burn_in,seed=seed)),
                                  params=params,lps=lps,truth=truth,y=y,sims=sims)
#save(results_T100000,file=paste0('data/res_G15R5_gaussmulti_T100000','.Rda'))
#load(file=paste0('data/res_G15R5_gaussmulti_T100000','.Rda'))
results_T100000$df_output

iters = 50000
results_T50000 = thames_pipeline(num_sims=1,
                                 logposty=function(sims,y) logposty_gaussmulti_vii(sims,y,nu,alpha_0_constant),
                                 p0hat=p0hat_gaussmulti_vii,
                                 loglik_partial=NULL,
                                 G_list=G, iters=iters/2,
                                 relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                 thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                 num_R=R,num_var_g=1+2*R,init=function(y) 1, # init is set within the function
                                 prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                 samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_vii(n,nu,rep(alpha_0_constant,g),
                                                                                                               mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                               init,2*iters,burn_in=burn_in,seed=seed)),
                                 params=params,lps=lps,truth=truth,y=y,sims=sims)
#save(results_T50000,file=paste0('data/res_G15R5_gaussmulti_T50000','.Rda'))
#load(file=paste0('data/res_G15R5_gaussmulti_T50000','.Rda'))
results_T50000$df_output

iters = 20000
results_T20000 = thames_pipeline(num_sims=1,
                                 logposty=function(sims,y) logposty_gaussmulti_vii(sims,y,nu,alpha_0_constant),
                                 p0hat=p0hat_gaussmulti_vii,
                                 loglik_partial=NULL,
                                 G_list=G, iters=iters/2,
                                 relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                 thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                 num_R=R,num_var_g=1+2*R,init=function(y) 1, # init is set within the function
                                 prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                 samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_vii(n,nu,rep(alpha_0_constant,g),
                                                                                                               mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                               init,2*iters,burn_in=burn_in,seed=seed)),
                                 params=params,lps=lps,truth=truth,y=y,sims=sims)
#save(results_T20000,file=paste0('data/res_G15R5_gaussmulti_T20000','.Rda'))
#load(file=paste0('data/res_G15R5_gaussmulti_T20000','.Rda'))
results_T20000$df_output

iters = 10000
results_T10000 = thames_pipeline(num_sims=1,
                                 logposty=function(sims,y) logposty_gaussmulti_vii(sims,y,nu,alpha_0_constant),
                                 p0hat=p0hat_gaussmulti_vii,
                                 loglik_partial=NULL,
                                 G_list=G, iters=iters/2,
                                 relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                 thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                 num_R=R,num_var_g=1+2*R,init=function(y) 1, # init is set within the function
                                 prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                 samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_vii(n,nu,rep(alpha_0_constant,g),
                                                                                                               mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                               init,2*iters,burn_in=burn_in,seed=seed)),
                                 params=params,lps=lps,truth=truth,y=y,sims=sims)
#save(results_T10000,file=paste0('data/res_G15R5_gaussmulti_T10000','.Rda'))
#load(file=paste0('data/res_G15R5_gaussmulti_T10000','.Rda'))
results_T10000$df_output

iters = 5000
results_T5000 = thames_pipeline(num_sims=1,
                                logposty=function(sims,y) logposty_gaussmulti_vii(sims,y,nu,alpha_0_constant),
                                p0hat=p0hat_gaussmulti_vii,
                                loglik_partial=NULL,
                                G_list=G, iters=iters/2,
                                relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                num_R=R,num_var_g=1+2*R,init=function(y) 1, # init is set within the function
                                prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_vii(n,nu,rep(alpha_0_constant,g),
                                                                                                              mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                              init,2*iters,burn_in=burn_in,seed=seed)),
                                params=params,lps=lps,truth=truth,y=y,sims=sims)
#save(results_T5000,file=paste0('data/res_G15R5_gaussmulti_T5000','.Rda'))
#load(file=paste0('data/res_G15R5_gaussmulti_T5000','.Rda'))
results_T5000$df_output

iters = 2000
results_T2000 = thames_pipeline(num_sims=1,
                                logposty=function(sims,y) logposty_gaussmulti_vii(sims,y,nu,alpha_0_constant),
                                p0hat=p0hat_gaussmulti_vii,
                                loglik_partial=NULL,
                                G_list=G, iters=iters/2,
                                relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                num_R=R,num_var_g=1+2*R,init=function(y) 1, # init is set within the function
                                prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_vii(n,nu,rep(alpha_0_constant,g),
                                                                                                              mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                              init,2*iters,burn_in=burn_in,seed=seed)),
                                params=params,lps=lps,truth=truth,y=y,sims=sims)
#save(results_T2000,file=paste0('data/res_G15R5_gaussmulti_T2000','.Rda'))
#load(file=paste0('data/res_G15R5_gaussmulti_T2000','.Rda'))
results_T2000$df_output

iters = 1000
results_T1000 = thames_pipeline(num_sims=1,
                                logposty=function(sims,y) logposty_gaussmulti_vii(sims,y,nu,alpha_0_constant),
                                p0hat=p0hat_gaussmulti_vii,
                                loglik_partial=NULL,
                                G_list=G, iters=iters/2,
                                relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                num_R=R,num_var_g=1+2*R,init=function(y) 1, # init is set within the function
                                prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_vii(n,nu,rep(alpha_0_constant,g),
                                                                                                              mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                              init,2*iters,burn_in=burn_in,seed=seed)),
                                params=params,lps=lps,truth=truth,y=y,sims=sims)
#save(results_T1000,file=paste0('data/res_G15R5_gaussmulti_T1000','.Rda'))
#load(file=paste0('data/res_G15R5_gaussmulti_T1000','.Rda'))
results_T1000$df_output

results_T200000$df_output$T = 200000
results_T100000$df_output$T = 100000
results_T50000$df_output$T = 50000
results_T20000$df_output$T = 20000
results_T10000$df_output$T = 10000
results_T5000$df_output$T = 5000
results_T2000$df_output$T = 2000
results_T1000$df_output$T = 1000

df_output = rbind(results_T1000$df_output, 
                  results_T2000$df_output,
                  results_T5000$df_output,
                  results_T10000$df_output,
                  results_T20000$df_output,
                  results_T50000$df_output,
                  results_T100000$df_output,
                  results_T200000$df_output)

write.csv(data.frame(lapply(df_output,
                            as.character), stringsAsFactors=FALSE),
          file='data/res_truemarglikgaussmultiG15R5.csv')

### END SIMULATION STUDY G=15, R=5 ###

### BEGIN SIMULATION STUDY G=5, R=6 ###

n = 200
G = 5
R = 6

# specification of the parameters from which the data is simulated
dist = 100
mustars_func = function(g) (t(matrix(rep(seq(dist,dist*g,dist),R),ncol=R,nrow=g)))
sigmastars_func = function(g) simplify2array(sapply(1:g,function(s) diag(R),simplify = FALSE))
taustars_func = function(g) rep(1/g,g)

# prior hyperparameters
# (the others depend on y and are thus defined within the function)
alpha_0_constant = 1
nu = R

iters = 200000
burn_in = 2000
results_T200000 = thames_pipeline(num_sims=1,
                                  logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,G)),
                                  p0hat=p0hat_gaussmulti,
                                  loglik_partial=NULL,
                                  G_list=G, iters=iters/2,
                                  relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                  thames_algs = c("simple","bridge"),
                                  num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                                  prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                  samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                            mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                            init,2*iters,burn_in=burn_in,seed=seed)))

#save(results_T200000,file=paste0('data/res_G5R6_gaussmulti_T200000','.Rda'))
#load(file=paste0('data/res_G5R6_gaussmulti_T200000','.Rda'))
results_T200000$df_output

params = results_T200000$thetastars[[1]][1,1,,]
sims = results_T200000$sims[[1]]


lps = results_T200000$lps[1,1,1,]
truth = log_true_marglik_gauss_multi(y=matrix(results_T200000$y_mat[1,1,1,],ncol=6), nu=nu,
                                     lambda=calc_lambda(matrix(results_T200000$y_mat[1,1,1,],ncol=6),nu,G),
                                     alpha_0=rep(1,5), kappa_0=calc_kappa_0(matrix(results_T200000$y_mat[1,1,1,],ncol=6)),
                                     beta=calc_beta(matrix(results_T200000$y_mat[1,1,1,],ncol=6)), mustars = mustars_func(5))

y=matrix(results_T200000$y_mat[1,1,1,],ncol=6)

iters = 100000
results_T100000 = thames_pipeline(num_sims=1,
                          logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,G)),
                          p0hat=p0hat_gaussmulti,
                          loglik_partial=NULL,
                          G_list=G, iters=iters/2,
                          relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                          thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                          num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                          prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                          samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                          mustars_func(g),sigmastars_func(g),taustars_func(g),
                                          init,2*iters,burn_in=burn_in,seed=seed)),
                          params=params,lps=lps,truth=truth,y=y,sims=sims)
#save(results_T100000,file=paste0('data/res_G5R6_gaussmulti_T100000','.Rda'))
#load(file=paste0('data/res_G5R6_gaussmulti_T100000','.Rda'))
results_T100000$df_output

iters = 50000
results_T50000 = thames_pipeline(num_sims=1,
                                 logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,G)),
                                 p0hat=p0hat_gaussmulti,
                                 loglik_partial=NULL,
                                 G_list=G, iters=iters/2,
                                 relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                 thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                 num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                                 prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                 samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                                       mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                                       init,2*iters,burn_in=burn_in,seed=seed)),
                                 params=params,lps=lps,truth=truth,y=y,sims=sims)
#save(results_T50000,file=paste0('data/res_G5R6_gaussmulti_T50000','.Rda'))
#load(file=paste0('data/res_G5R6_gaussmulti_T50000','.Rda'))
results_T50000$df_output

iters = 20000
results_T20000 = thames_pipeline(num_sims=1,
                                 logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,G)),
                                 p0hat=p0hat_gaussmulti,
                                 loglik_partial=NULL,
                                 G_list=G, iters=iters/2,
                                 relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                 thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                 num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                                 prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                 samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                           mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                           init,2*iters,burn_in=burn_in,seed=seed)),
                                 params=params,lps=lps,truth=truth,y=y,sims=sims)

#save(results_T20000,file=paste0('data/res_G5R6_gaussmulti_T20000','.Rda'))
#load(file=paste0('data/res_G5R6_gaussmulti_T20000','.Rda'))
results_T20000$df_output

iters = 10000
results_T10000 = thames_pipeline(num_sims=1,
                                 logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,G)),
                                 p0hat=p0hat_gaussmulti,
                                 loglik_partial=NULL,
                                 G_list=G, iters=iters/2,
                                 relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                 thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                 num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                                 prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                 samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                           mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                           init,2*iters,burn_in=burn_in,seed=seed)),
                                 params=params,lps=lps,truth=truth,y=y,sims=sims)

#save(results_T10000,file=paste0('data/res_G5R6_gaussmulti_T10000','.Rda'))
#load(file=paste0('data/res_G5R6_gaussmulti_T10000','.Rda'))
results_T10000$df_output

iters = 5000
results_T5000 = thames_pipeline(num_sims=1,
                                logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,G)),
                                p0hat=p0hat_gaussmulti,
                                loglik_partial=NULL,
                                G_list=G, iters=iters/2,
                                relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                thames_algs = c("simple","bridge"),
                                num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, 
                                prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                                      mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                                      init,2*iters,burn_in=burn_in,seed=seed)),
                                params=params,lps=lps,truth=truth,y=y,sims=sims)

#save(results_T5000,file=paste0('data/res_G5R6_gaussmulti_T5000','.Rda'))
#load(file=paste0('data/res_G5R6_gaussmulti_T5000','.Rda'))
results_T5000$df_output

iters = 2000
results_T2000 = thames_pipeline(num_sims=1,
                                logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,G)),
                                p0hat=p0hat_gaussmulti,
                                loglik_partial=NULL,
                                G_list=G, iters=iters/2,
                                relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                                prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                          mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                          init,2*iters,burn_in=burn_in,seed=seed)),
                                params=params,lps=lps,truth=truth,y=y,sims=sims)

#save(results_T2000,file=paste0('data/res_G5R6_gaussmulti_T2000','.Rda'))
#load(file=paste0('data/res_G5R6_gaussmulti_T2000','.Rda'))
results_T2000$df_output

iters = 1000
results_T1000 = thames_pipeline(num_sims=1,
                                logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,G)),
                                p0hat=p0hat_gaussmulti,
                                loglik_partial=NULL,
                                G_list=G, iters=iters/2,
                                relabel_algs = c("ECR"), ellipse_algs = c("standard"),#c("min_vol_60%HPD"),
                                thames_algs = c("simple","bridge"),#c(permutations="permutations",simple="simple"),
                                num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                                prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                          mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                          init,2*iters,burn_in=burn_in,seed=seed)),
                                params=params,lps=lps,truth=truth,y=y,sims=sims)

#save(results_T1000,file=paste0('data/res_G5R6_gaussmulti_T1000','.Rda'))
#load(file=paste0('data/res_G5R6_gaussmulti_T1000','.Rda'))
results_T1000$df_output 

results_T1000$df_output$T = 1000
results_T2000$df_output$T = 2000
results_T5000$df_output$T = 5000
results_T10000$df_output$T = 10000
results_T20000$df_output$T = 20000
results_T50000$df_output$T = 50000
results_T100000$df_output$T = 100000
results_T200000$df_output$T = 200000

df_output = rbind(results_T1000$df_output, 
                  results_T2000$df_output,
                  results_T5000$df_output,
                  results_T10000$df_output,
                  results_T20000$df_output,
                  results_T50000$df_output,
                  results_T100000$df_output,
                  results_T200000$df_output)

write.csv(data.frame(lapply(df_output,
                            as.character), stringsAsFactors=FALSE),
          file='data/res_truemarglikgaussmulti.csv')

### END SIMULATION STUDY G=5, R=6 ###

### BEGIN banknotes dataset ###
data("banknote")
y = banknote[, -1]
iters=10000
burn_in = 2000
sampler = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                     mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                     init,2*iters,burn_in=burn_in,seed=seed))
results_T10000_G2 = thames_pipeline(num_sims=1,
                                    logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,2)),
                                    p0hat=p0hat_gaussmulti,
                                    loglik_partial=NULL,
                                    G_list=2, iters=iters/2,
                                    relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                    thames_algs = c("simple"),#c(permutations="permutations",simple="simple"),
                                    num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                                    prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                    samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                                          mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                                          init,2*iters,burn_in=burn_in,seed=seed,y=y)))

results_T10000_G2$df_output
#save(results_T10000_G2,file=paste0('data/res_banknotes_G2_T10000','.Rda'))
#load(file=paste0('data/res_banknotes_G2_T10000','.Rda'))

results_T10000_G3 = thames_pipeline(num_sims=1,
                                    logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,3)),
                                    p0hat=p0hat_gaussmulti,
                                    loglik_partial=NULL,
                                    G_list=3, iters=iters/2,
                                    relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                    thames_algs = c("simple"),#c(permutations="permutations",simple="simple"),
                                    num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                                    prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                    samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                                          mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                                          init,2*iters,burn_in=burn_in,seed=seed,y=y)))

results_T10000_G3$df_output
#save(results_T10000_G3,file=paste0('data/res_banknotes_G3_T10000','.Rda'))
#load(file=paste0('data/res_banknotes_G3_T10000','.Rda'))

results_T10000_G4 = thames_pipeline(num_sims=1,
                                    logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,4)),
                                    p0hat=p0hat_gaussmulti,
                                    loglik_partial=NULL,
                                    G_list=4, iters=iters/2,
                                    relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                    thames_algs = c("simple"),#c(permutations="permutations",simple="simple"),
                                    num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                                    prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                    samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                                          mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                                          init,2*iters,burn_in=burn_in,seed=seed,y=y)))

#save(results_T10000_G4,file=paste0('data/res_banknotes_G4_T10000','.Rda'))
#load(file=paste0('data/res_banknotes_G4_T10000','.Rda'))

results_T10000_G5 = thames_pipeline(num_sims=1,
                                    logposty=function(sims, y) logposty_gaussmulti_transformed(sims,y,nu,rep(alpha_0_constant,5)),
                                    p0hat=p0hat_gaussmulti,
                                    loglik_partial=NULL,
                                    G_list=5, iters=iters/2,
                                    relabel_algs = c("ECR"), ellipse_algs = c("standard"),
                                    thames_algs = c("simple"),#c(permutations="permutations",simple="simple"),
                                    num_R=R,num_var_g=1+R+R*(R-1)/2+R,init=function(y) 1, # init is set within the function
                                    prior_sampler = function(y, G, iters) prior_sampler_marglik_gaussmulti(y, nu, iters, rep(alpha_0_constant,G)),
                                    samplers = list(function(g, iters, init, seed) y_theta_sampler_gaussmulti_transformed(n,nu,rep(alpha_0_constant,g),
                                                                                                                          mustars_func(g),sigmastars_func(g),taustars_func(g),
                                                                                                                          init,2*iters,burn_in=burn_in,seed=seed,y=y)))
#save(results_T10000_G5,file=paste0('data/res_banknotes_G5_T10000','.Rda'))
#load(file=paste0('data/res_banknotes_G5_T10000','.Rda'))

marglik_res = rep(0,4)
marglik_res[1] = results_T10000_G2$df_output$value[results_T10000_G2$df_output$estimate=="estim"]
marglik_res[2] = results_T10000_G3$df_output$value[results_T10000_G3$df_output$estimate=="estim"]
marglik_res[3] = compute_nobile_identity(logZhatGminus1 = marglik_res[2],
                                         p0hat_value = results_T10000_G4$df_output$value[1],
                                         dirichlet_vec = rep(1,4),
                                         n=nrow(y))
marglik_res[4] = compute_nobile_identity(logZhatGminus1 = marglik_res[3],
                                         p0hat_value = results_T10000_G5$df_output$value[1],
                                         dirichlet_vec = rep(1,5),
                                         n=nrow(y))
marglik_res = matrix(marglik_res,nrow=1)
colnames(marglik_res) = c("2","3","4","5")
write.csv(marglik_res,"data/marglik_res_banknote.csv")
read.csv("data/marglik_res_banknote.csv")

marglik_res_upper = rep(0,4)
marglik_res_upper[1] = results_T10000_G2$df_output$value[results_T10000_G2$df_output$estimate=="upper"]
marglik_res_upper[2] = results_T10000_G3$df_output$value[results_T10000_G3$df_output$estimate=="upper"]
marglik_res_upper[3] = compute_nobile_identity(logZhatGminus1 = marglik_res_upper[2],
                                         p0hat_value = results_T10000_G4$df_output$value[1],
                                         dirichlet_vec = rep(1,4),
                                         n=nrow(y))
marglik_res_upper[4] = compute_nobile_identity(logZhatGminus1 = marglik_res_upper[3],
                                         p0hat_value = results_T10000_G5$df_output$value[1],
                                         dirichlet_vec = rep(1,5),
                                         n=nrow(y))
marglik_res_upper = matrix(marglik_res_upper,nrow=1)
colnames(marglik_res_upper) = c("2","3","4","5")

marglik_res_lower = rep(0,4)
marglik_res_lower[1] = results_T10000_G2$df_output$value[results_T10000_G2$df_output$estimate=="lower"]
marglik_res_lower[2] = results_T10000_G3$df_output$value[results_T10000_G3$df_output$estimate=="lower"]
marglik_res_lower[3] = compute_nobile_identity(logZhatGminus1 = marglik_res_lower[2],
                                               p0hat_value = results_T10000_G4$df_output$value[1],
                                               dirichlet_vec = rep(1,4),
                                               n=nrow(y))
marglik_res_lower[4] = compute_nobile_identity(logZhatGminus1 = marglik_res_lower[3],
                                               p0hat_value = results_T10000_G5$df_output$value[1],
                                               dirichlet_vec = rep(1,5),
                                               n=nrow(y))
marglik_res_lower = matrix(marglik_res_lower,nrow=1)
colnames(marglik_res_lower) = c("2","3","4","5")


marglik_res_full = round(rbind(marglik_res_upper,
                         marglik_res,
                         marglik_res_lower),2)


write.csv(marglik_res,"data/marglik_res_banknote.csv")
read.csv("data/marglik_res_banknote.csv")

# co values can be read of from the graph visualization
co = rep(0,4)
co[1] = results_T10000_G2$co
co[2] = results_T10000_G3$co
co[3] = results_T10000_G4$co 
co[4] = results_T10000_G5$co
co = matrix(co,nrow=1)
write.csv(co,"data/oic_banknote.csv")
read.csv("data/oic_banknote.csv")

confusion_mat_banknote = rbind(c(sum((results_T10000_G3$I_map[[1]][1,1,]==1)&(banknote[,1]=="genuine")),
                                 sum((results_T10000_G3$I_map[[1]][1,1,]==1)&(banknote[,1]=="counterfeit"))),
                               c(sum((results_T10000_G3$I_map[[1]][1,1,]==2)&(banknote[,1]=="genuine")),
                                 sum((results_T10000_G3$I_map[[1]][1,1,]==2)&(banknote[,1]=="counterfeit"))),
                               c(sum((results_T10000_G3$I_map[[1]][1,1,]==3)&(banknote[,1]=="genuine")),
                                 sum((results_T10000_G3$I_map[[1]][1,1,]==3)&(banknote[,1]=="counterfeit"))))
colnames(confusion_mat_banknote) = c("genuine","counterfeit")
rownames(confusion_mat_banknote) = c("1","2","3")

write.csv(confusion_mat_banknote,"data/confusion_mat_banknote.csv")
read.csv("data/confusion_mat_banknote.csv")
### END banknotes dataset ###