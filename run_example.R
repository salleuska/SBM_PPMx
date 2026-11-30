library(here)
library(Rcpp)

## load sampler code
source(here("R_utilties", "esbm.R"))
source(here("R_utilties", "similarity_functions.R"))
Rcpp::sourceCpp(here("R_utilties", "stirling.cpp"))

## load data (created by simulation/0_simulateBinaryESBM.R)
dat <- readRDS(here("simulation", "data", "binarySBM_1cov_I.rds"))
Y   <- dat$Y
x   <- as.data.frame(dat$x)   # covariates must be a data.frame

prior <- list(name = "DM", beta_DM = 1, H_DM = 4)

## ESBM with fixed alpha_g
fit <- esbm(
  Y              = Y,
  seed           = 1,
  N_iter         = 2000,
  prior          = prior,
  x              = x,
  similarity_fun = similarity_ppmx_gaussian_mean,
  sim_args       = list(list(m0 = 0, s0 = 1)),
  alpha_g        = 1
)

## ESBM with learned alpha_g ~ Gamma(a_alpha, b_alpha)
fit_learn <- esbm(
  Y              = Y,
  seed           = 1,
  N_iter         = 2000,
  prior          = prior,
  x              = x,
  similarity_fun = similarity_ppmx_gaussian_mean,
  sim_args       = list(list(m0 = 0, s0 = 1)),
  alpha_g        = list(init = 1, a_alpha = 2, b_alpha = 1)
)

str(fit, max.level = 1)
str(fit_learn, max.level = 1)
