# Covariate preparation
# Requires prior execution of:
  # - Import abundance data
  # - Import rainfall data 
  # - Import temperature data

library(dplyr)
library(tidyr)

# Prepare all survey dates
combined_df <- unique(rbind(
  df[, c("occ", "date")],
  data.frame(
    occ  = c("26_2025", "26_2025", "29_2025","29_2025", "32_2025","32_2025", "36_2025","36_2025", "51_2025", "2_2026", "2_2026"),
    date = as.Date(c("2025-06-24","2025-06-27", "2025-07-15", "2025-07-18", "2025-08-05", "2025-08-08", "2025-09-02", "2025-09-05", "2025-12-19", "2026-01-06", "2026-01-09"
                     ))
    
  )))

combined_df <- combined_df[order(combined_df$date), ]
combined_df$period_num <- match(combined_df$occ, unique(combined_df$occ))

# Define active periods
period=c(rep(1,5),rep(0,5),rep(1,11),rep(0,5), rep(1,6))

# Define soil type (site-level)
hab=c(0,1,1,0,0,0,1,1) # 0 - white sand, 1 - red sand

# Define dung resource environment (site-level) # see file: Import camera trap data
dungavail_new <-(c(0.549951076,
                   0.483490957,
                   0.621883843,
                   0.430884164,
                   0.426642142,
                   0.426642142,
                   0.524534884,
                   0.524534884
))

dungavail_scaled_new <- (dungavail_new - mean(dungavail_new)) / sd(dungavail_new)
dungavail_scaled_new


# Function to aggregate weather variables
calc_weather_window <- function(sampling_date, weather_df, value_col, 
                                days_before_start, days_before_end,
                                agg_fun = mean, min_threshold = NA) {
  if (is.na(sampling_date)) return(NA_real_)
  
  window_start <- sampling_date - days(days_before_start)
  window_end   <- sampling_date - days(days_before_end)
  
  vals <- weather_df[[value_col]][weather_df$date >= window_start & weather_df$date <= window_end]
  
  if (!is.na(min_threshold)) vals <- vals[vals > min_threshold]
  
  agg_fun(vals, na.rm = TRUE)
}

temperature_df <- data.frame(date = all_temp$date, final_temp = all_temp$final_temp)
temperature_df_max <- data.frame(date = all_tempmax$date, final_temp = all_tempmax$final_temp)
rainfall_df <- data.frame(date = rain_daily_median$rainfalldate, MedianRainfall = rain_daily_median$MedianRainfall)

# Calculate mean air temperature over the 14 days preceding the first secondary survey
combined_df$temp_14to0 <- sapply(combined_df$date, calc_weather_window,
                                 weather_df = temperature_df, value_col = "final_temp",
                                 days_before_start = 14, days_before_end = 0, agg_fun = mean)

# Calculate maximum air temperature on the survey date and preceding day
combined_df$temp_1to0 <- sapply(combined_df$date, calc_weather_window,
                                weather_df = temperature_df_max, value_col = "final_temp",
                                days_before_start = 1, days_before_end = 0, agg_fun = mean)

# Calculate cumulative rainfall > 2mm over the 14 days preceding the first secondary survey
combined_df$rain_14to0 <- sapply(combined_df$date, calc_weather_window,
                                 weather_df = rainfall_df, value_col = "MedianRainfall",
                                 days_before_start = 14, days_before_end = 0,
                                 agg_fun = sum, min_threshold = 2)

# Calculate DSR (Days since rain)
combined_df$dsr <- sapply(combined_df$date, function(survey_date) {
  window_start <- survey_date - 14
  window_end   <- survey_date
  rain_window <- rain_daily_median[rain_daily_median$rainfalldate >= window_start & 
                                     rain_daily_median$rainfalldate <= window_end &
                                     rain_daily_median$MedianRainfall > 2, ]
  if (nrow(rain_window) == 0) return(NA_real_)
  first_rain_date <- min(rain_window$rainfalldate)
  
  rain <- rain_daily_median[rain_daily_median$rainfalldate < first_rain_date &
                              rain_daily_median$MedianRainfall > 2, ]
  if (nrow(rain) == 0) return(NA_real_)
  as.numeric(first_rain_date - max(rain$rainfalldate))
})


# Retain the first secondary survey date only and scale covariates
combined_df_earliest <- combined_df %>%
  arrange(date) %>%
  distinct(occ, .keep_all = TRUE)

combined_df_earliest$rain_scaled <- (combined_df_earliest$rain_14to0 - mean(combined_df_earliest$rain_14to0)) / sd(combined_df_earliest$rain_14to0)
combined_df_earliest$temp_scaledall <- (combined_df_earliest$temp_14to0 - mean(combined_df_earliest$temp_14to0)) / sd(combined_df_earliest$temp_14to0)

dsr_mean <- mean(combined_df_earliest$dsr, na.rm = TRUE)
dsr_sd <- sd(combined_df_earliest$dsr, na.rm = TRUE)
combined_df_earliest$dsr_scaled <- (combined_df_earliest$dsr - dsr_mean) / dsr_sd
combined_df_earliest$dsr_scaled[is.na(combined_df_earliest$dsr_scaled)] <- 0

combined_df_earliest$log_dsr <- log(combined_df_earliest$dsr + 1)
combined_df_earliest$log_dsr[is.na(combined_df_earliest$dsr)] <- 0
log_dsr_mean <- mean(combined_df_earliest$log_dsr[combined_df_earliest$log_dsr > 0], na.rm = TRUE)
log_dsr_sd <- sd(combined_df_earliest$log_dsr[combined_df_earliest$log_dsr > 0], na.rm = TRUE)
combined_df_earliest$log_dsr_scaled <- (combined_df_earliest$log_dsr - log_dsr_mean) / log_dsr_sd
combined_df_earliest$log_dsr_scaled[is.na(combined_df_earliest$days_since_rain)] <- 0

combined_df_earliest$log_dsr_scaled

# Survey-level temperature matrix

temp_survey_matmax <- combined_df %>%
  arrange(period_num, date) %>%
  group_by(period_num) %>%
  mutate(survey = row_number()) %>%
  ungroup() %>%
  select(period_num, survey, temp_1to0) %>%
  pivot_wider(
    names_from = survey,
    values_from = temp_1to0
  ) %>%
  select(-period_num) %>%
  as.matrix()


temp_survey_scaledmax <- (temp_survey_matmax - mean(temp_survey_matmax, na.rm = TRUE)) / 
  sd(temp_survey_matmax, na.rm = TRUE)
