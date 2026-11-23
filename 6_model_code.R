# N-mixture model code
# Requires prior execution of:
# - 1_abundance_data
# - 2_rainfall_data 
# - 4_temperature_data
# - 5_covariates

# Species: 1 = E. satyrus, 2 = S. proboscideus, 3 = P. femoralis, 4 = P. opaca
# beta_hab_N = beta_soil; beta_graz = beta_dung

# Load required packages
library(nimble)
library(nimbleEcology)


enhanced_dynamic_nmix_code <- nimbleCode({
  
  # Initial abundance
  
  for(s in 1:nspecies) {
    
    log_lambda_first0[s] ~ dnorm(log(50), sd = 5)
    log_lambda0[s] ~ dnorm(log(5), sd = 5)
    beta_hab_N[s] ~ dnorm(0, sd = 2.5) # soil type
  }
  
  for(i in 1:nsites) {
    for(s in 1:nspecies) {
      lambda_first[i, s] <- exp(log_lambda_first0[s] + beta_hab_N[s] * hab[i])
      lambda[i, s]       <- exp(log_lambda0[s]       + beta_hab_N[s] * hab[i])
    }
  }
  
  # Detection probability 
  for(s in 1:nspecies) {
    logit_p0[s] ~ dnorm(qlogis(0.4), sd = 1)
    beta_p_temp[s] ~ dnorm(0, sd = 2.5) # maximum temperature
  }
  
  sigma_p ~ dunif(0, 2) 
  tau_p <- 1 / (sigma_p * sigma_p)
  
  
  # Growth rate
  for(s in 1:nspecies) {
    log_gamma0[s] ~ dnorm(0, sd = 2.5)
    gamma0[s] <- exp(log_gamma0[s])
    
    beta_rain[s] ~ dnorm(0, sd = 2.5) # rainfall     
    beta_dsr[s] ~ dnorm(0, sd = 2.5)  # antecedent dryness
    beta_temp[s] ~ dnorm(0, sd = 2.5) # temperature
    beta_graz[s] ~ dnorm(0, sd = 2.5) # dung resource environment
  }

  
  # Species correlations
  precision[1:nspecies, 1:nspecies] ~ dwish(Omega[1:nspecies, 1:nspecies], df)
  
  covariance[1:nspecies, 1:nspecies] <- inverse(
    precision[1:nspecies, 1:nspecies] + 1e-6 * identMat[1:nspecies, 1:nspecies]
  )
  
  for(s in 1:nspecies) {
    for(s2 in 1:nspecies) {
      correlation[s, s2] <- covariance[s, s2] /sqrt(covariance[s, s] * covariance[s2, s2])
    }
  }
  
  for(s in 1:nspecies) {
    mu_eps[s] <- 0
  }
  
  
  # State model
  for(t in 2:nperiod) {
    continueperiod[t] <- active[t] * active[t - 1]
    newdraw[t] <- active[t] * (1 - active[t - 1])
  }
  
  for(i in 1:nsites) {
    
    # First observed period
    for(s in 1:nspecies) {
      N_active[i, s, 1] ~ dpois(lambda_first[i, s])
      N[i, s, 1] <- N_active[i, s, 1] * active[1]
    }
    
    # Periods afterwards
    for(t in 2:nperiod) {
      eps_proc[i, 1:nspecies, t] ~ dmnorm(
        mu_eps[1:nspecies],
        prec = precision[1:nspecies, 1:nspecies])
      
      for(s in 1:nspecies) {
        
        log_gamma[i, s, t] <- log(gamma0[s]) +
          
          beta_rain[s] * rain_total[t] + 
          beta_dsr[s] * days_since_rain[t] * rain_total[t] +
          beta_graz[s] * graz[i] +
          beta_temp[s] * temp_total[t] +
          eps_proc[i, s, t]
        
        gamma_t[i, s, t] <- exp(log_gamma[i, s, t])
        
        N_active_mean[i, s, t] <- continueperiod[t] * N_active[i, s, t - 1] * gamma_t[i, s, t] +
          newdraw[t] * lambda[i, s] 
        
        N_active[i, s, t] ~ dpois(N_active_mean[i, s, t] + 0.001)
        N[i, s, t] <- N_active[i, s, t] * active[t]
        
      }
    }
    
    
    # Observation model
    for(s in 1:nspecies) {
      for(j in 1:nsurveys) {
        for(t in 1:nperiod) {
          
          eps_p[i, j, s, t] ~ dnorm(0, tau_p) 
          
          logit_p_eff[i, j, s, t] <- logit_p0[s] + 
            beta_p_temp[s] * temp_survey[t, j] +
            eps_p[i, j, s, t]
          
          p_eff[i, j, s, t] <- ilogit(logit_p_eff[i, j, s, t]) * active[t]
          y[i, j, s, t] ~ dbin(p_eff[i, j, s, t], N_active[i, s, t])
        }
      }
    }
  }
  
  
  # Derived quantities
  for(t in 1:nperiod) {
    for(s in 1:nspecies) {
      N_total[s, t] <- sum(N[1:nsites, s, t])
    }
  }
  
  # Population growth rates
  for(t in 2:nperiod) {
    for(s in 1:nspecies) {
      denom_same[s, t] <- max(N_total[s, t - 1], 1)
      denom_restart[s, t] <- max(N_total[s, last_active[t]], 1)
      
      total_growth[s, t] <- continueperiod[t] * (N_total[s, t] / denom_same[s, t]) +
        newdraw[t] * (N_total[s, t] / denom_restart[s, t])
    }
  }
  
  # Geometric mean across active periods
  for(s in 1:nspecies) {
    denom_annual[s] <- max(N_total[s, first_active], 1)
    annual_growth[s] <- step(n_active_periods - 1.5) *
      pow(N_total[s, last_active_period] / denom_annual[s],
          1 / (n_active_periods - 1))
  }
  
})



run_enhanced_dynamic_nmix <- function(y,
                                      nsurveys,
                                      active_periods,
                                      temp_total,
                                      rain_total,          
                                      temp_survey,
                                      days_since_rain,
                                      hab, 
                                      graz,
                                      n_iter   = 1000000,
                                      n_burnin = 100000,
                                      n_chains = 3,
                                      thin     = 100) {
  
  y <- y + 0L
  
  if (!is.array(y) || length(dim(y)) != 4) {
    stop("y must be a 4D array (sites x surveys x species x periods)")
  }
  if (length(active_periods) != dim(y)[4]) {
    stop("Length of active_periods must equal number of time periods")
  }
  
  inactive_periods <- which(active_periods == 0)
  if (length(inactive_periods) > 0) {
    for (t in inactive_periods) {
      if (any(y[, , , t] > 0, na.rm = TRUE)) {
        warning(paste("Non-zero observations found in inactive period", t))
      }
    }
  }
  
  
  nsites   <- dim(y)[1]
  nspecies <- dim(y)[3]
  nperiod  <- dim(y)[4]
  
  Omega_init <- diag(nspecies)
  df <- nspecies + 2
  identMat <- diag(nspecies)
  
  last_active <- rep(NA, nperiod)
  active_indices <- which(active_periods == 1)
  for (t in 1:nperiod) {
    if (active_periods[t] == 1) {
      prev_active <- active_indices[active_indices < t]
      last_active[t] <- ifelse(length(prev_active) > 0, max(prev_active), 1)
    } else {
      last_active[t] <- ifelse(t > 1, last_active[t - 1], 1)
    }
  }
  
  constants <- list(
    nsites             = nsites,
    nperiod            = nperiod,
    nsurveys           = nsurveys,
    nspecies           = nspecies,
    active             = active_periods,
    last_active        = last_active,
    first_active       = min(which(active_periods == 1)),
    last_active_period = max(which(active_periods == 1)),
    n_active_periods   = sum(active_periods),
    Omega              = Omega_init,
    df                 = df,
    identMat           = identMat,
    temp_total        = temp_total,
    rain_total         = rain_total,
    temp_survey        = temp_survey,
    days_since_rain    = days_since_rain, 
    graz               = graz, 
    hab                = hab
  )
  
  data <- list(y = y)
  
  # Initial values
  
  p_assumed <- 0.25
  
  inits_list <- list()
  
  for (chain in 1:n_chains) {
    
    N_active_init <- array(NA, dim = c(nsites, nspecies, nperiod))
    eps_p_init    <- array(0, dim = c(nsites, nsurveys, nspecies, nperiod))
    y_init        <- array(NA, dim = dim(y))
    
    precision_init <- diag(nspecies)
    Sigma_init <- solve(precision_init)
    eps_proc_init <- array(0, dim = c(nsites, nspecies, nperiod))
    
    
    for (i in 1:nsites) {
      for (t in 2:nperiod) {
        eps_proc_init[i, , t] <- MASS::mvrnorm(1, mu = rep(0, nspecies), Sigma = Sigma_init * 0.01)
      }
    }
    
    for (i in 1:nsites) {
      for (s in 1:nspecies) {
        for (t in 1:nperiod) {
          if (active_periods[t] == 1) {
            obs_max <- max(y[i, , s, t], na.rm = TRUE)
            if (!is.finite(obs_max) || obs_max == 0) obs_max <- 1
            N_active_init[i, s, t] <- max(obs_max * 3, obs_max + 2)
          } else {
            N_active_init[i, s, t] <- 0
          }
          
          for (j in 1:nsurveys) {
            if (is.na(y[i, j, s, t])) {
              if (active_periods[t] == 1) {
                y_init[i, j, s, t] <- rbinom(1, N_active_init[i, s, t], p_assumed)
              } else {
                y_init[i, j, s, t] <- 0
              }
            }
          }
        }
      }
    }
    
    
    inits_list[[chain]] <- list(
      log_lambda_first0      = rnorm(nspecies, log(50), 0.3),
      log_lambda0            = rnorm(nspecies, log(5), 0.3),
      logit_p0               = rnorm(nspecies, qlogis(p_assumed), 0.1),
      beta_p_temp            = rnorm(nspecies, 0, 0.1),
      sigma_p                = runif(1, 0.3, 0.8),
      beta_hab_N             = rnorm(nspecies, 0, 0.1),
      beta_graz              = rnorm(nspecies, 0, 0.1),
      log_gamma0             = rnorm(nspecies, 0, 0.5),
      beta_rain              = rnorm(nspecies, 0, 0.1),
      beta_dsr               = rnorm(nspecies, 0, 0.1),
      beta_temp             = rnorm(nspecies, 0, 0.5),
      N_active               = N_active_init,
      eps_proc               = eps_proc_init,
      eps_p                  = eps_p_init,
      precision              = precision_init,
      y                      = y_init
    )
  }
  
  params <- c("lambda",
              "logit_p0", 
              "beta_p_temp",  
              "sigma_p",
              "log_gamma0", 
              "beta_hab_N", 
              "beta_graz",
              "beta_rain", 
              "beta_dsr", 
              "beta_temp",
              "N_total", 
              "N_active", 
              "precision", 
              "total_growth", 
              "annual_growth", 
              "correlation")
  
  
  model <- nimbleModel(
    enhanced_dynamic_nmix_code,
    constants  = constants,
    data       = data,
    inits      = inits_list[[1]],
    dimensions = list(
      precision   = c(nspecies, nspecies),
      covariance  = c(nspecies, nspecies),
      correlation = c(nspecies, nspecies)
    )
  )
  
  cat("\n Diagnostics \n")
  
  model$calculate("log_lambda0")
  cat("log_lambda0:", model$getLogProb("log_lambda0"), "\n")
  
  model$calculate("logit_p0")
  cat("logit_p0:", model$getLogProb("logit_p0"), "\n")
  
  model$calculate("precision")
  cat("precision:", model$getLogProb("precision"), "\n")
  
  model$calculate("N_active")
  cat("N_active:", model$getLogProb("N_active"), "\n")
  
  model$calculate("eps_proc")
  cat("eps_proc:", model$getLogProb("eps_proc"), "\n")
  
  model$calculate("y")
  cat("y (observations):", model$getLogProb("y"), "\n")
  
  cat("\n Full model \n")
  full_lp <- model$calculate()
  cat("Initial log probability:", full_lp, "\n")
  
  if (!is.finite(full_lp)) {
    warning("Initial log probability is not finite. Running node-by-node diagnosis...")
    all_nodes <- model$getNodeNames(stochOnly = TRUE)
    bad_nodes <- c()
    for (node in all_nodes) {
      lp <- model$getLogProb(node)
      if (!is.finite(lp)) {
        bad_nodes <- c(bad_nodes, node)
      }
    }
    if (length(bad_nodes) > 0) {
      cat("  Number of non-finite nodes:", length(bad_nodes), "\n")
      cat("  First 20 problematic nodes:\n")
      for (bn in head(bad_nodes, 20)) {
        val <- tryCatch(model[[bn]], error = function(e) "ERROR")
        cat("    ", bn, "=", val, " logProb=", model$getLogProb(bn), "\n")
      }
    }
  }
  
  # configuration
  cmodel <- compileNimble(model)
  
  mcmc_conf <- configureMCMC(model, monitors = params, thin = thin, enableWAIC = TRUE)
  
  mcmc_conf$removeSamplers("logit_p0")
  for (s in 1:nspecies) {
    mcmc_conf$addSampler(
      target = paste0("logit_p0[", s, "]"),
      type   = "slice"
    )
  }
  
  for (s in 1:nspecies) {
    targets <- c(paste0("log_gamma0[", s, "]"),
                 paste0("beta_temp[",  s, "]"),
                 paste0("beta_rain[",  s, "]"),
                 paste0("beta_dsr[",   s, "]"),
                 paste0("beta_graz[",  s, "]"))
    mcmc_conf$removeSamplers(targets)
    mcmc_conf$addSampler(target = targets, type = "AF_slice")
  }
  
  mcmc  <- buildMCMC(mcmc_conf)
  cmcmc <- compileNimble(mcmc, project = model)
  
  cat("\nRunning MCMC with", n_chains, "chains...\n")
  cat("Species:", nspecies, "\n")
  cat("Sites:", nsites, "| Periods:", nperiod, "\n")
  cat("Active periods:", which(active_periods == 1), "\n")
  cat("Inactive periods:", which(active_periods == 0), "\n")
  
  samples <- runMCMC(
    cmcmc,
    niter    = n_iter,
    nburnin  = n_burnin,
    nchains  = n_chains,
    inits    = inits_list,
    summary  = TRUE,
    WAIC     = TRUE
  )
  
  return(list(
    samples        = samples,
    model          = model,
    constants      = constants,
    data           = data,
    WAIC           = samples$WAIC,
    active_periods = active_periods
  ))
}



# Run the model
results <- run_enhanced_dynamic_nmix(
  y               = C.full,           
  nsurveys        = 2,
  active_periods  = period,
  temp_total     = combined_df_earliest$temp_scaledall, # temperature
  rain_total      = combined_df_earliest$rain_scaled,  # rainfall
  days_since_rain = combined_df_earliest$log_dsr_scaled, # antecedent dryness
  temp_survey     = temp_survey_scaledmax, # temperature on detection
  hab             = hab,  #soil type
  graz            = dungavail_new, #dung resource environment
)

#saveRDS(results, file = "results.rds")