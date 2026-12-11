## ======================================================================
## Validation script for the Empirical Bayesian Multilevel Single Case
## method (EBMSC)
## ======================================================================
##
## Creation date: 13/07/2026
## Final version date: 14/10/2026
##
## Authors:
##   Michele Scandola
##   ORCID: 0000-0003-0853-8975
##
## License:
##   MIT
##
## Repository folder:
##   Validation/
##
## Purpose:
##   This script reproduces the simulation-based validation analyses for
##   the Empirical Bayesian Multilevel Single Case method (EBMSC), as
##   described in the associated manuscript.
##
##   The script evaluates whether EBMSC can distinguish between simulated
##   single-case data generated under:
##
##   1. the null hypothesis, where the simulated single case is sampled
##      from the control-group distribution;
##   2. the alternative hypothesis, where the simulated single case differs
##      from the control-group distribution in the factorial structure of
##      the Body Sidedness Task.
##
## Overview of the analysis:
##   The script performs the following steps:
##
##   1. loads the validation dataset stored in BSE.RData;
##   2. estimates a Bayesian multilevel model on the control-group data
##      using brms;
##   3. extracts posterior distributions for the fixed-effect parameters;
##   4. approximates these posterior distributions with Gaussian kernel
##      density estimation, obtaining empirical prior distributions;
##   5. fits a Stan model to simulated single-case datasets using the
##      empirical priors derived from the control group;
##   6. computes Savage-Dickey Bayes Factors for the single-case
##      parameters;
##   7. repeats the procedure across simulated datasets generated under
##      the null and alternative hypotheses;
##   8. compares the EBMSC results with Crawford's frequentist
##      single-case tests;
##   9. saves intermediate and final simulation objects in
##      simulation_lm.RData.
##
## Required input:
##   BSE.RData
##
##   This file must be available in the working directory. It is expected
##   to contain the control-group data object used by the validation
##   analyses.
##
## Output:
##   simulation_lm.RData
##
##   This file stores the simulation results and allows the validation
##   loop to be resumed if the script is interrupted before completion.
##
## Main R packages:
##   rstan
##   brms
##   bayesplot
##   ggplot2
##   psycho
##
## Reproducibility notes:
##   - The script uses random seeds during model fitting and simulation.
##   - Bayesian estimation is performed with Markov chain Monte Carlo
##     sampling; therefore, small numerical differences may occur across
##     machines, R versions, package versions, and Stan toolchains.
##   - The full simulation is computationally intensive because it fits
##     Stan models repeatedly across many simulated datasets.
##   - For exact reproducibility, users should report the R version,
##     package versions, operating system, and Stan/C++ toolchain used.
##
## Open-science use:
##   This script is intended to make the validation procedure transparent,
##   inspectable, and reproducible. It should be run from the Validation/
##   folder or from the repository root with paths adapted accordingly.
##
## ======================================================================

rm(list = ls())
graphics.off()

library(rstan)
library(brms)

load("BSE.RData")

# Compute Savage–Dickey Bayes Factor
# dens_prior_b0: density prior for beta0
# dens_prior_b1: density prior for beta1
# dens_prior_b2: density prior for beta2
# dens_prior_b3: density prior for beta3
# data.pt:       data of the single case
Makhloufi_Scandola <- function(dens_prior_b0,
                               dens_prior_b1,
                               dens_prior_b2,
                               dens_prior_b3,
                               data.pt,
                               seed = 1,
                               ebmsc_code) {
  model_matrix <- model.matrix(~ 1 + Congruency * Body.District, data = data.pt)

  data_list <- list(
    NObservations = length(data.pt$RT), # the total number of observations
    Nparameters = ncol(model_matrix), # the total number of parameters for the independent variables
    XF = model_matrix, # fixed effects matrix
    y = data.pt$RT, # dependent variable
    sigma = sigma, # standard deviation of the control group

    ## DATA from empirical prior
    emp_N = nrow(dens_prior_matrix$density), # total number of observations for empirical prior
    emp_x = dens_prior_matrix$x, # value of the empirical prior
    emp_y = dens_prior_matrix$density # density of the empirical prior
  )

  fit <- sampling(
    ebmsc_code,
    iter = 4000,
    data = data_list, chains = 4, cores = 4, warmup = 3000
  )

  out <- list()

  for (i in 1:4) {
    if (i == 1) {
      dens_prior <- dens_prior_b0
    } else if (i == 2) {
      dens_prior <- dens_prior_b1
    } else if (i == 3) {
      dens_prior <- dens_prior_b2
    } else if (i == 4) {
      dens_prior <- dens_prior_b3
    }

    center_prior <- which.max(dens_prior$y)
    beta0 <- dens_prior$x[center_prior]

    # Extract posterior samples of beta (say parameter 1 for Bayes Factor test)
    posterior_draws <- extract(fit, pars = paste0("beta[", i, "]"))

    lims <- c(
      min(c(dens_prior$x, unlist(posterior_draws[[1]]))),
      max(c(dens_prior$x, unlist(posterior_draws[[1]])))
    )

    prior_density_at_null <- approx(dens_prior$x, dens_prior$y, xout = beta0)$y

    dens_post <- density(unlist(posterior_draws[[1]]),
      n = 2^14,
      from = lims[1], to = lims[2]
    )
    # dens_post$y <- dens_post$y/sum(dens_post$y)

    post_density_at_null <- approx(dens_post$x, dens_post$y, xout = beta0)$y

    BF_10 <- prior_density_at_null / post_density_at_null
    BF_01 <- 1 / BF_10

    out[[i]] <- data.frame(
      what  = paste0("beta", i - 1),
      BF10  = BF_10,
      Rhat  = summary(fit)$summary[i, "Rhat"],
      n_eff = summary(fit)$summary[i, "n_eff"]
    )
  }

  out <- do.call("rbind", out)

  return(out)
}

from_mean_sd_to_shape_scale <- function(mu, sigma) {
  shape <- (mu / sigma)^2
  scale <- sigma^2 / mu

  return(
    list(
      shape = shape,
      scale = scale
    )
  )
}

stats.ctrl.means <-
  aggregate(RT ~ Body.District + Congruency, data = data.ctrl, FUN = mean)
stats.ctrl.sd <-
  aggregate(RT ~ Body.District + Congruency, data = data.ctrl, FUN = sd)

sigma <- sd(data.ctrl$RT)

mdl <- brm(
  RT ~ 1 + Congruency * Body.District +
    (Congruency * Body.District | ID),
  data = data.ctrl,
  seed = 7
)

summary(mdl)

post_b0 <- as_draws_array(mdl, variable = "Intercept")
post_b1 <- as_draws_array(mdl, variable = "b_CongruencyIncongruent")
post_b2 <- as_draws_array(mdl, variable = "b_Body.DistrictHAND")
post_b3 <- as_draws_array(mdl,
  variable =
    "b_CongruencyIncongruent:Body.DistrictHAND"
)

dens_prior_b0 <- density(as.matrix(post_b0), n = 2^14)
dens_prior_b1 <- density(as.matrix(post_b1), n = 2^14)
dens_prior_b2 <- density(as.matrix(post_b2), n = 2^14)
dens_prior_b3 <- density(as.matrix(post_b3), n = 2^14)

dens_prior_matrix <- list(
  "density" = matrix(
    cbind(
      dens_prior_b0$y,
      dens_prior_b1$y,
      dens_prior_b2$y,
      dens_prior_b3$y
    ),
    ncol = 4
  ),
  "x" = matrix(
    cbind(
      dens_prior_b0$x,
      dens_prior_b1$x,
      dens_prior_b2$x,
      dens_prior_b3$x
    ),
    ncol = 4
  )
)

options(mc.cores = parallel::detectCores())

stan_single_case <- "// written by M.Scandola
functions {
  real empirical_prior(real theta, vector emp_x, vector emp_y, int emp_N) {
    real result = 1e-10; // default small value outside support

    for (i in 1:(emp_N - 1)) {
      if (theta >= emp_x[i] && theta <= emp_x[i + 1]) {
        real dx = emp_x[i + 1] - emp_x[i];
        if (dx > 0) {
          real w = (theta - emp_x[i]) / dx;
          result = emp_y[i] * (1 - w) + emp_y[i + 1] * w;
        } else {
          result = emp_y[i]; // fallback if x values are equal (shouldn't happen)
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
  vector[NObservations] y;        //dependent variable
  real sigma;

  // DATA from empirical prior
  int<lower=1> emp_N;  // total number of observations for empirical prior
  matrix[emp_N,Nparameters] emp_x; // value of the empirical prior
  matrix[emp_N,Nparameters] emp_y; // density of the empirical prior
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
    target += log(empirical_prior(beta[j], emp_x[,j], emp_y[,j], emp_N));
  }

  // likelihood
  target += normal_lpdf(y| mu, sigma);
}
"

ebmsc_code <- stan_model(
  model_code = stan_single_case
)

##########################
## SIMULATIONS
##########################

outH0 <- vector("list", 200)
outH1 <- vector("list", 200)

frqH0 <- vector("list", 200)
frqH1 <- vector("list", 200)

means_ctrl_condition <- aggregate(RT ~ ID * Body.District * Congruency,
  data = data.ctrl,
  FUN = mean
)

n_obs <- 30 ## number of observations per cell

start_i <- 1
if (exists("i")) {
  start_i <- i
}

rhat_ok <- FALSE
## variable to memorise if:
## - Rhat > 1.01  (rhat_ok = FALSE)
## - Rhat <= 1.01 (rhat_ok = TRUE)
## if rhat_ok == FALSE the simulation will be repeated
## until rhat_ok == TRUE
rhat_seed <- 0
add_seed <- 0
## - add_seed = variable to be added at the seed in case rhat_ok == FALSE
## - rhat_seed = seed for the generation of add_seed with rnorm function

for (i in start_i:200) {
  while (!rhat_ok) {
    print(i)
    data.ptH0 <- data.ptH1 <- expand.grid(
      Body.District = c("FOOT", "HAND"),
      Congruency = c("Congruent", "Incongruent"),
      i = 1:n_obs
    )
    data.ptH0$RT <- data.ptH1$RT <- NA

    set.seed(i + add_seed)

    pars <- from_mean_sd_to_shape_scale(
      mu    = stats.ctrl.means$RT[1],
      sigma = stats.ctrl.sd$RT[1]
    )
    data.ptH0$RT[data.ptH0$Body.District == "FOOT" &
      data.ptH0$Congruency == "Congruent"] <- rgamma(
      n = n_obs, shape = pars$shape,
      scale = pars$scale
    )
    pars <- from_mean_sd_to_shape_scale(
      mu    = stats.ctrl.means$RT[2],
      sigma = stats.ctrl.sd$RT[2]
    )
    data.ptH0$RT[data.ptH0$Body.District == "HAND" &
      data.ptH0$Congruency == "Congruent"] <- rgamma(
      n = n_obs, shape = pars$shape,
      scale = pars$scale
    )
    pars <- from_mean_sd_to_shape_scale(
      mu    = stats.ctrl.means$RT[3],
      sigma = stats.ctrl.sd$RT[3]
    )
    data.ptH0$RT[data.ptH0$Body.District == "FOOT" &
      data.ptH0$Congruency == "Incongruent"] <- rgamma(
      n = n_obs, shape = pars$shape,
      scale = pars$scale
    )
    pars <- from_mean_sd_to_shape_scale(
      mu    = stats.ctrl.means$RT[4],
      sigma = stats.ctrl.sd$RT[4]
    )
    data.ptH0$RT[data.ptH0$Body.District == "HAND" &
      data.ptH0$Congruency == "Incongruent"] <- rgamma(
      n = n_obs, shape = pars$shape,
      scale = pars$scale
    )

    pars <- from_mean_sd_to_shape_scale(
      mu = stats.ctrl.means$RT[1] -
        stats.ctrl.sd$RT[1] * 2,
      sigma = stats.ctrl.sd$RT[1]
    )
    data.ptH1$RT[data.ptH1$Body.District == "FOOT" &
      data.ptH1$Congruency == "Congruent"] <- rgamma(
      n = n_obs, shape = pars$shape,
      scale = pars$scale
    )
    pars <- from_mean_sd_to_shape_scale(
      mu = stats.ctrl.means$RT[2] +
        stats.ctrl.sd$RT[2] * 2,
      sigma = stats.ctrl.sd$RT[2]
    )
    data.ptH1$RT[data.ptH1$Body.District == "HAND" &
      data.ptH1$Congruency == "Congruent"] <- rgamma(
      n = n_obs, shape = pars$shape,
      scale = pars$scale
    )
    pars <- from_mean_sd_to_shape_scale(
      mu = stats.ctrl.means$RT[3] +
        stats.ctrl.sd$RT[3] * 2,
      sigma = stats.ctrl.sd$RT[3]
    )
    data.ptH1$RT[data.ptH1$Body.District == "FOOT" &
      data.ptH1$Congruency == "Incongruent"] <- rgamma(
      n = n_obs, shape = pars$shape,
      scale = pars$scale
    )
    pars <- from_mean_sd_to_shape_scale(
      mu = stats.ctrl.means$RT[4] -
        stats.ctrl.sd$RT[4] * 2,
      sigma = stats.ctrl.sd$RT[4]
    )
    data.ptH1$RT[data.ptH1$Body.District == "HAND" &
      data.ptH1$Congruency == "Incongruent"] <- rgamma(
      n = n_obs, shape = pars$shape,
      scale = pars$scale
    )

    outH0[[i]] <- Makhloufi_Scandola(dens_prior_b0,
      dens_prior_b1,
      dens_prior_b2,
      dens_prior_b3,
      data.ptH0,
      seed = i + add_seed,
      ebmsc_code = ebmsc_code
    )
    outH1[[i]] <- Makhloufi_Scandola(dens_prior_b0,
      dens_prior_b1,
      dens_prior_b2,
      dens_prior_b3,
      data.ptH1,
      seed = 1000 - i + add_seed,
      ebmsc_code = ebmsc_code
    )

    if (any(c(outH1[[i]]$Rhat, outH0[[i]]$Rhat) > 1.1)) {
      set.seed(rhat_seed)
      rhat_seed <- rhat_seed + 1
      rhat_ok <- FALSE
      add_seed <- rnorm(n = 1, sd = 5) * 10
      print(paste("Rhat too large, rhat_seed =", rhat_seed))
    } else { ## if the Bayesian model converges, go ahead
      ## and reset additive seed variable
      rhat_ok <- TRUE
      add_seed <- 0
    }
  }

  ## print ad-interim Bayesian power and Type I error
  tmp <- do.call("rbind", outH1)
  cat("Bayesian power:\n")
  print(tapply(tmp$BF10, tmp$what, function(x) {
    mean(x > 3)
  }))

  tmp <- do.call("rbind", outH0)
  cat("Bayesian Type I error:\n")
  print(tapply(tmp$BF10, tmp$what, function(x) {
    mean(x > 3)
  }))

  ## crawford's t-tests for the key comparison

  psH0 <- c(
    crawford.test.freq(
      patient = mean(data.ptH0$RT[data.ptH0$Body.District == "FOOT" &
        data.ptH0$Congruency == "Incongruent"]),
      controls = subset(
        means_ctrl_condition,
        Body.District == "FOOT" & Congruency == "Incongruent"
      )$RT
    )$summary$p,
    crawford.test.freq(
      patient = mean(data.ptH0$RT[data.ptH0$Body.District == "HAND" &
        data.ptH0$Congruency == "Incongruent"]),
      controls = subset(
        means_ctrl_condition,
        Body.District == "HAND" & Congruency == "Incongruent"
      )$RT
    )$summary$p,
    crawford.test.freq(
      patient = mean(data.ptH0$RT[data.ptH0$Body.District == "FOOT" &
        data.ptH0$Congruency == "Congruent"]),
      controls = subset(
        means_ctrl_condition,
        Body.District == "FOOT" & Congruency == "Congruent"
      )$RT
    )$summary$p,
    crawford.test.freq(
      patient = mean(data.ptH0$RT[data.ptH0$Body.District == "HAND" &
        data.ptH0$Congruency == "Congruent"]),
      controls = subset(
        means_ctrl_condition,
        Body.District == "HAND" & Congruency == "Congruent"
      )$RT
    )$summary$p
  )

  psH1 <- c(
    crawford.test.freq(
      patient = mean(data.ptH1$RT[data.ptH1$Body.District == "FOOT" &
        data.ptH1$Congruency == "Incongruent"]),
      controls = subset(
        means_ctrl_condition,
        Body.District == "FOOT" & Congruency == "Incongruent"
      )$RT
    )$summary$p,
    crawford.test.freq(
      patient = mean(data.ptH1$RT[data.ptH1$Body.District == "HAND" &
        data.ptH1$Congruency == "Incongruent"]),
      controls = subset(
        means_ctrl_condition,
        Body.District == "HAND" & Congruency == "Incongruent"
      )$RT
    )$summary$p,
    crawford.test.freq(
      patient = mean(data.ptH1$RT[data.ptH1$Body.District == "FOOT" &
        data.ptH1$Congruency == "Congruent"]),
      controls = subset(
        means_ctrl_condition,
        Body.District == "FOOT" & Congruency == "Congruent"
      )$RT
    )$summary$p,
    crawford.test.freq(
      patient = mean(data.ptH1$RT[data.ptH1$Body.District == "HAND" &
        data.ptH1$Congruency == "Congruent"]),
      controls = subset(
        means_ctrl_condition,
        Body.District == "HAND" & Congruency == "Congruent"
      )$RT
    )$summary$p
  )

  frqH0[[i]] <- psH0

  frqH1[[i]] <- psH1

  ## print ad-interim frequentist power and Type I error
  tmp <- do.call("c", frqH1)
  print(paste("Frequentist Power =", mean(tmp < 0.05)))

  tmp <- do.call("c", frqH0)
  print(paste("Frequentist Type I error =", mean(tmp < 0.05)))
  if (i %% 10 == 0) {
    save(outH0, outH1, frqH0, frqH1, i,
      file = "simulation_KDE_gamma_data_2SD.RData"
    )
  }

  rhat_ok <- FALSE
}

outH1 <- do.call("rbind", outH1)
outH0 <- do.call("rbind", outH0)

tapply(outH1$BF10, outH1$what, function(x) {
  mean(x > 3)
})
tapply(outH0$BF10, outH0$what, function(x) {
  mean(x < 1 / 3)
})
tapply(outH0$BF10, outH1$what, function(x) {
  mean(x > 3)
})

tapply(outH0$n_eff, outH0$what, min)
tapply(outH1$n_eff, outH1$what, min)

tapply(outH0$Rhat, outH0$what, max)
tapply(outH1$Rhat, outH1$what, max)
