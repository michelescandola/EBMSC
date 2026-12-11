## ======================================================================
## Template script for applying the Empirical Bayesian Multilevel Single
## Case method (EBMSC)
## ======================================================================
##
## Authors:
##   Michele Scandola
##   ORCID: 0000-0003-0853-8975
##
## License:
##   MIT
##
## Repository folder:
##   Template/
##
## Important note:
##   This script is a template. It is not intended to run without
##   modification.
##
##   Several parts of the script contain placeholders, such as:
##     - fixed effects...
##     - random effects (if any)
##     - DATA
##     - FIRST PARAMETER
##     - N PARAMETER
##     - single_case_data
##     - sigma
##     - dens_prior
##
##   These placeholders must be replaced by the user according to the
##   specific experimental design, dataset, outcome variable, model
##   structure, and research question.
##
## Purpose:
##   This script provides a general structure for applying the Gaussian-based
##   EBMSC to a new single-case dataset.
##   It shows the main analytical steps required to:
##
##   1. fit a Bayesian model to the control-group data using brms;
##   2. extract posterior distributions for the fixed-effect parameters;
##   3. approximate these posterior distributions using Gaussian kernel
##      density estimation;
##   4. use the resulting empirical distributions as priors in a Stan
##      model fitted to the single-case data;
##   5. compute Savage-Dickey Bayes Factors comparing the empirical prior
##      and the posterior distribution of the single-case parameters.
##
## Required adaptation:
##   Before running this script, users must define:
##
##   - the control-group dataset;
##   - the single-case dataset;
##   - the dependent variable;
##   - the fixed-effect structure;
##   - any random-effect structure required by the control-group model;
##   - the fixed-effect parameters for which empirical priors should be
##     extracted;
##   - the residual standard deviation or other scale parameter used in
##     the single-case model;
##   - the parameter or parameters for which Bayes Factors should be
##     computed.
##
## Reproducibility notes:
##   - Users should set random seeds where appropriate.
##
## Main R packages:
##   rstan version 2.39.0.9000
##   brms version 2.23.0 
##
## Open-science use:
##   This template is included to make the EBMSC workflow transparent and
##   reusable. It is not a finished analysis script. Users should document
##   every modification they make when adapting it to their own data.
##
## ======================================================================


library(rstan)
library(brms)

## 1. Fit the model with non-informative priors
mdl <- brm(
  y ~ fixed effects... + random effects (if any),
  data = DATA
)

## 2. Extract the data necessary for the empirical prior
sum_mdl <- summary(mdl)

## 3. Estimate the parameters for the empirical prior
prior_mean_sd <- sum_mdl$fixed[, c("Estimate", "Est.Error")]

model_matrix <- model.matrix(~ fixed effects, data = single_case_data)

data_list <- list(
  NObservations = length(data.pt$RT), # Total number of observations
  Nparameters   = ncol(model_matrix), # Total number of fixed-effect parameters
  XF = model_matrix,                  # Fixed-effects matrix
  y = single_case_data$y,             # Dependent variable
  sigma = sigma,                      # Standard deviation of the control group

  ## DATA from empirical prior
  mu_ctrl = prior_mean_sd$Estimate, ## mean of the empirical prior
  sigma_ctrl = prior_mean_sd$Est.Error ## sd of the empirical prior
)

stan_single_case <- "// 
data {
  int<lower=1> NObservations;           // the total number of observations
  int<lower=1> Nparameters;             // the total number of parameters for the independent variables
  matrix[NObservations,Nparameters] XF; // fixed effects matrix
  vector[NObservations] y;        //dependent variable
  real sigma;

  // DATA from empirical prior
  vector[Nparameters] mu_ctrl;
  vector[Nparameters] sigma_ctrl;
}
parameters {
    vector[Nparameters] beta;             //the regression parameters
}
transformed parameters {
  vector[NObservations] mu;

  mu = XF * beta;
}
model {
  // priors
  for (j in 1:Nparameters) {
    target += normal_lpdf(beta[j] | mu_ctrl[j], sigma_ctrl[j]);
  }

  // likelihood
  target += normal_lpdf(y| mu, sigma);
}
"

fit <- stan(model_code = stan_single_case, iter = 10000,
            data = data_list, chains = 4)

## For each parameters...
## -----------------------------------------------------------------------------

## 1. Extract the density of the prior distribution at its central tendency

center_prior <- which.max(dens_prior$y)
beta0 <- dens_prior$x[center_prior]

prior_density_at_null <- approx(dens_prior$x, dens_prior$y, xout = beta0)$y

## 2. Extract the posterior density at the central tendency of the empirical
prior for beta[1]
posterior_draws <- extract(fit, pars = paste0("beta[1]"))

lims <- c(
  min(c(dens_prior$x, unlist(posterior_draws[[1]]))),
  max(c(dens_prior$x, unlist(posterior_draws[[1]])))
)

dens_post <- density(unlist(posterior_draws[[1]]), n = 2^14,
                     from = lims[1], to = lims[2])

post_density_at_null <- approx(dens_post$x, dens_post$y, xout = beta0)$y

## 3. Compute the Bayes Factors

BF_10 <- prior_density_at_null / post_density_at_null
BF_01 <- 1 / BF_10

cat("BF_10 = ", round(BF_10, 2), "; ", "BF_01 = ", round(BF_01, 2))
