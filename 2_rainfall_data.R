# Data preparation for rainfall data
# Input: raw rain gauge data
# Output: daily median rainfall across gauges

# Load required package
library(dplyr)

# Set working directory
setwd("/raw data/rainfall")

# Import raw rainfall data
rain <- read.csv(
  "rain_gauge_data_new.csv",
  sep = ",",
  stringsAsFactors = FALSE
)

rain$readingDate <- as.Date(rain$readingDate, format = "%Y-%m-%d")
rain$RainGaugeID <- as.factor(rain$RainGaugeID)
rain$RainfallMeasured <- as.numeric(rain$RainfallMeasured)

# Identify duplicate records
dup_combinations <- rain %>%
  dplyr::group_by(RainGaugeID, readingDate) %>%
  dplyr::filter(n() > 1) %>%
  dplyr::arrange(RainGaugeID, readingDate)

duplicates <- dup_combinations

# Remove exact duplicate records (same RainGaugeID, readingDate, and RainfallMeasured)
rain_cleaned <- rain %>%
  distinct(RainGaugeID, readingDate, RainfallMeasured, .keep_all = TRUE)

# Check for remaining duplicate records
duplicates1 <- rain_cleaned %>%
  group_by(RainGaugeID, readingDate) %>%
  filter(n() > 1) %>%
  arrange(RainGaugeID, readingDate)

# Remove consecutive duplicate readings caused by repeated gauge measurements
rain_cleaned2 <- rain_cleaned %>%
  arrange(RainGaugeID, readingDate) %>%
  group_by(RainGaugeID) %>%
  filter(RainfallMeasured == 0 |
           RainfallMeasured != lag(RainfallMeasured) |
           is.na(lag(RainfallMeasured))) %>%
  ungroup()

# Check for remaining duplicates
duplicates2 <- rain_cleaned2 %>%
  arrange(RainGaugeID, readingDate) %>%
  group_by(RainGaugeID) %>%
  mutate(next_rainfall = lead(RainfallMeasured)) %>%
  filter(RainfallMeasured == next_rainfall)

# Sum remaining records within each gauge and date
rain_final <- rain_cleaned2 %>%
  group_by(RainGaugeID, readingDate) %>%
  summarise(
    RainfallMeasured = sum(RainfallMeasured, na.rm = TRUE),
    .groups = 'drop'
  )

# Assign rainfall to the preceding day (reading date one day after the rainfall)
rain_final$rainfalldate <- rain_final$readingDate - 1 

# Calculate daily median rainfall across gauges
rain_daily_median <- rain_final %>%
  group_by(rainfalldate) %>%
  summarise(
    MedianRainfall = median(RainfallMeasured, na.rm = TRUE),
    nGauges = n(),
    .groups = "drop"
  ) %>%
  arrange(rainfalldate)
