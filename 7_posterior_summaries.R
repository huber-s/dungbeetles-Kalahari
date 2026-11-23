# Posterior estimates and data for results tables and figures
# Requires prior execution of 
# - 6_model_code

# Input: model output or .rds file
# beta_hab_N = beta_soil (soil type); beta_graz = beta_dung (dung resource environment)
# species: 1- Escarabaeus satyrus, 2- Scarabaeus proboscideus, 3- Pachylomera femoralis, 4- Pachylomera opaca

# Load required packages
library(coda)
library(posterior)
library(tidyverse)

#results <- readRDS("results.rds")
samples_list <- results$samples$samples
mcmc_list <- mcmc.list(lapply(samples_list, mcmc))
all_vars  <- coda::varnames(mcmc_list)

# posterior summaries and convergence diagnostics

params <- c("beta_hab_N","logit_p0", "beta_p_temp", "sigma_p",
            "log_gamma0", "beta_rain", "beta_dsr", "beta_temp", "beta_graz", "correlation",
            "N_total"
)

all <- grep(paste0("^(", paste(params, collapse = "|"), ")(\\[|$)"),
            all_vars, value = TRUE)

draws <- as_draws_array(mcmc_list[, all, drop = FALSE])

param_table <- summarise_draws(
  draws,
  mean     = mean,
  CI_low   = ~unname(quantile(.x, 0.025)),
  CI_upp   = ~unname(quantile(.x, 0.975)),
  rhat     = rhat,
  ess_bulk = ess_bulk,
  ess_tail = ess_tail
)
param_table <- as.data.frame(param_table)

param_table$parameter <- sub("\\[.*", "", param_table$variable)
param_table <- param_table[order(match(param_table$parameter, params)), ]
param_table <- param_table[, c("variable", "mean", "CI_low", "CI_upp",
                               "rhat", "ess_bulk", "ess_tail")]
rownames(param_table) <- NULL
param_table


# Detection probabilities per species and period

species_names <- c("E. sat", "S. prob", "P. fem", "P. opa")

all_samples <- do.call(rbind, samples_list)                 
logit_p0    <- all_samples[, grep("^logit_p0\\[",    colnames(all_samples))]
beta_p_temp <- all_samples[, grep("^beta_p_temp\\[", colnames(all_samples))]

p_table <- do.call(rbind, lapply(seq_along(species_names), function(s)
  do.call(rbind, lapply(which(period == 1), function(t) {
    temp <- na.omit(temp_survey_scaledmax[t, ])
    p    <- rowMeans(plogis(logit_p0[, s] + outer(beta_p_temp[, s], temp)))
    data.frame(species = species_names[s], period = t,
               mean    = mean(p),
               CI_low  = unname(quantile(p, 0.025)),
               CI_upp  = unname(quantile(p, 0.975)))
  }))))
rownames(p_table) <- NULL

print(p_table)


# Predicted apparent population growth rate - rainfall x antecedent dryness (days since rain)

post <- do.call(rbind, samples_list)
species_labels <- c("E. satyrus", "S. proboscideus", "P. femoralis", "P. opaca")

rain_mean <- mean(combined_df_earliest$rain_14to0)
rain_sd   <- sd(combined_df_earliest$rain_14to0)

log_dsr_all  <- log(combined_df_earliest$dsr + 1)
log_dsr_mean <- mean(log_dsr_all, na.rm = TRUE)
log_dsr_sd   <- sd(log_dsr_all,   na.rm = TRUE)

dat_rain <- combined_df_earliest |> filter(rain_14to0 > 0, !is.na(dsr))
z_obs    <- (log(dat_rain$dsr + 1) - log_dsr_mean) / log_dsr_sd

x_max <- 40
z_max <- (log(x_max + 1) - log_dsr_mean) / log_dsr_sd
z_seq <- seq(min(z_obs), z_max, length.out = 200)

rain_mm <- c(5, 30, 50)

pred_list <- list()
counter <- 1

for (s in 1:4) {
  for (r in rain_mm) {
    rain_z <- (r - rain_mean) / rain_sd
    lg0 <- post[, paste0("log_gamma0[", s, "]")]
    bR  <- post[, paste0("beta_rain[",  s, "]")]
    bD  <- post[, paste0("beta_dsr[",   s, "]")]
    g   <- sapply(z_seq, function(z) {exp(lg0 + bR * rain_z + bD * z * rain_z)})
    pred_list[[counter]] <- data.frame(species = factor(species_labels[s], levels = species_labels),
           rain    = factor(paste(r, "mm"), levels = paste(rain_mm, "mm")),
           dsr     = exp(z_seq * log_dsr_sd + log_dsr_mean) - 1,
           mean    = colMeans(g),
           lower   = apply(g, 2, quantile, 0.025),
           upper   = apply(g, 2, quantile, 0.975))
    counter <- counter + 1
  }
}

pred_df <- do.call(rbind, pred_list)
pred_df

# Predicted apparent population growth rate - temperature

temp_1 <- seq(min(combined_df_earliest$temp_scaledall, na.rm = TRUE),
                  max(combined_df_earliest$temp_scaledall, na.rm = TRUE),
                  length.out = 100)

pred_temp <- list()

for (s in 1:4) {
  
  loggamma0 <- post[, paste0("log_gamma0[", s, "]")]
  betat  <- post[, paste0("beta_temp[", s, "]")]
  
  preds <- sapply(temp_1, function(tv) {
    exp(loggamma0 + betat * tv)
  })
  pred_temp[[s]] <- data.frame(
    species = species_labels[s],
    temp    = temp_1,
    mean    = colMeans(preds),
    lower   = apply(preds, 2, quantile, 0.025),
    upper   = apply(preds, 2, quantile, 0.975)
  )
}

pred_temp1 <- do.call(rbind, pred_temp)
temp_mean <- mean(combined_df_earliest$temp_14to0, na.rm = TRUE)
temp_sd   <- sd(combined_df_earliest$temp_14to0, na.rm = TRUE)
pred_temp1$temp_c <- pred_temp1$temp * temp_sd + temp_mean

pred_temp1

