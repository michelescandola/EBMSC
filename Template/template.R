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
##   This script provides a general structure for applying EBMSC to a new
##   single-case dataset. It shows the main analytical steps required to:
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
##   - Users should report the R version, package versions, operating
##     system, and Stan/C++ toolchain used for the analysis.
##   - Because the method uses Bayesian sampling, numerical results may
##     show small differences across machines and software versions.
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

## 2. Extract the posterior distributions for each fixed effect
post_b0 <- as_draws_array(mdl, variable = "Intercept") ## The intercept is generally included in linear models
post_b1 <- as_draws_array(mdl, variable = FIRST PARAMETER)
...
post_bN <- as_draws_array(mdl, variable = N PARAMETER)

## 3. Estimate the density distribution using Gaussian kernel density estimation
dens_prior_b0 <- density(as.matrix(post_b0), n = 2^14)
...
dens_prior_bN <- density(as.matrix(post_bN), n = 2^14)

dens_prior_matrix <- list(
  "density" = matrix(
    cbind(
      dens_prior_b0$y,
      ...
      dens_prior_bN$y
    ), ncol = N
  ),
  "x" = matrix(
    cbind(
      dens_prior_b0$x,
      ...
      dens_prior_bN$x
    ), ncol = N
  )
)

model_matrix <- model.matrix(~ fixed effects, data = single_case_data)

data_list <- list(
  NObservations = length(data.pt$RT), # Total number of observations
  Nparameters   = ncol(model_matrix), # Total number of fixed-effect parameters
  XF = model_matrix,                  # Fixed-effects matrix
  y = single_case_data$y,             # Dependent variable
  sigma = sigma,                      # Standard deviation of the control group

  ## Data from the empirical prior
  emp_N = nrow(dens_prior_matrix$density),# Number of points used to represent the empirical prior
  emp_x = dens_prior_matrix$x,            # Values of the empirical prior
  emp_y = dens_prior_matrix$density       # Density values of the empirical prior
)

stan_single_case <- "// written by M.Scandola
functions {
  real empirical_prior(
      real theta,    # the regression parameter
      vector emp_x,  # the vector of the observed values of the parameter theta
      vector emp_y,  # the vector of the density of the parameter theta
      int emp_N) {   # the total number of data points for the empirical priors
    real result = 1e-10; // default small value outside support

    for (i in 1:(emp_N - 1)) {
      if (theta >= emp_x[i] && theta <= emp_x[i + 1]) {
        real dx = emp_x[i + 1] - emp_x[i];
        if (dx > 0) {
          real w = (theta - emp_x[i]) / dx;
          result = emp_y[i] * (1 - w) + emp_y[i + 1] * w;
        } else {
          result = emp_y[i]; // fallback if x values are equal
        }
      }
    }
    return fmax(result, 1e-10); // enforce strictly positive
  }
}
data {
  int<lower=1> NObservations;           // the total number of observations
  int<lower=1> Nparameters;             // the total number of parameters for the independent variables
  matrix[NObservations,Nparameters] XF; // fixed effects matrix
  real y[NObservations];        //dependent variable
  real sigma;

  // DATA from empirical prior
  int<lower=1> emp_N;  // total number of observations for empirical prior
  matrix[emp_N,Nparameters] emp_x; // value of the empirical prior
  matrix[emp_N,Nparameters] emp_y; // density of the empirical prior
}
parameters {
    vector[Nparameters] beta;      //the regression parameters
}
transformed parameters {
  vector[NObservations] mu;

  mu = XF * beta;
}
model {
  // priors
  for (j in 1:Nparameters) {
    target += log(empirical_prior(beta[j], emp_x[,j], emp_y[,j], emp_N));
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
