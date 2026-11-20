# Simulation study across scenarios
# Requires prior execution of:
# - Simulations file 1

# Input: simulation settings (number of sites, species, surveys, active periods, true parameter values) and MCMC settings
# Output: one .rds file per replicate in sim_results/runs, containing the simulated data, true values, and posterior estimates

# Load required packages
library(nimble)
library(MASS)

run_scenario <- function(scenario_name, sim_args, fit_args,
                         n_reps = 100, base_seed = 1000,
                         save_dir = "sim_results") {
  
  runs_dir <- file.path(save_dir, "runs")
  dir.create(runs_dir, showWarnings = FALSE, recursive = TRUE)
  
  for (r in seq_len(n_reps)) {
    seed <- base_seed + r
    message(sprintf("[%s] rep %d/%d (seed %d)", scenario_name, r, n_reps, seed))
    
    sim <- do.call(simulate_dynamic_nmix, c(sim_args, list(seed = seed)))
    
    set.seed(seed + 1L)
    fit <- tryCatch(
      do.call(run_dynamic_nmix, c(list(
        y = sim$y, nsurveys = sim$nsurveys, active_periods = sim$active_periods,
        temp_total = sim$temp_total, rain_total = sim$rain_total,
        days_since_rain = sim$days_since_rain, temp_survey = sim$temp_survey,
        hab = sim$hab, graz = sim$graz), fit_args)),
      error = function(e) structure(list(error = conditionMessage(e)),
                                    class = "fit_error")
    )
    
    record <- if (inherits(fit, "fit_error")) {
      message("  -> fit failed: ", fit$error)
      list(scenario = scenario_name, rep = r, seed = seed, sim = sim,
           status = "error", message = fit$error)
    } else {
      list(scenario = scenario_name, rep = r, seed = seed, sim = sim,
           status = "ok", summary = fit$samples$summary,
           samples = fit$samples$samples, WAIC = fit$WAIC)
    }
    
    saveRDS(record, file.path(runs_dir,
                              sprintf("%s_rep%03d.rds", scenario_name, r)))
  }
}


# SCENARIOS
scenario1 <- list(
  nsites            = 8,
  nspecies          = 4,
  nsurveys          = 2,
  active            = c(rep(1, 5), rep(0, 5), rep(1, 11), rep(0, 5), rep(1, 6)),
  lambda_first_mean = 50,
  lambda_mean       = 5,
  p0                = rep(0.4, 4),
  beta_p_temp       = rep(0, 4),
  sigma_p           = 0.6,
  gamma0            = rep(1.0, 4),
  beta_rain         = rep(0.5, 4),
  beta_dsr          = rep(0.5, 4),
  beta_temp         = rep(0.5, 4),
  beta_hab_N        = c(0, 1, 0.6, 0), 
  beta_graz         = rep(0, 4),
  Sigma_proc        = diag(0.1, 4)
)

scenario2 <- modifyList(scenario1, list(
  beta_p_temp = c(0, 0.5, 1.0, -0.5)
))

scenario3 <- modifyList(scenario1, list(
  p0  = rep(0.1, 4),      
  sigma_p = 1.2              
   ))

scenario4 <- modifyList(scenario1, list(
  Sigma_proc = matrix(c(
    0.10, 0.06, 0.04, 0,
    0.06, 0.10, 0.02, 0,
    0.04, 0.02, 0.10, 0,
    0,    0,    0,    0.10
  ), 4, 4)           
))

scenario5 <- modifyList(scenario1, list(
  gamma0 = rep(0.7, 4)
))

scenarios <- list(
  scenario1 = scenario1,
  scenario2 = scenario2,
  scenario3 = scenario3,
  scenario4 = scenario4,
  scenario5 = scenario5
)


fit_args <- list(n_iter = 400000, n_burnin = 50000, n_chains = 3, thin = 100)
n_reps   <- 50


for (k in seq_along(scenarios)) {
  run_scenario(
    scenario_name = names(scenarios)[k],
    sim_args      = scenarios[[k]],
    fit_args      = fit_args,
    n_reps        = n_reps,
    base_seed     = 1000 * k
  )
}
