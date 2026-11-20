# Data preparation for temperature data
# Input: raw weather station CSV files from two successive on-site weather stations
# Output: cleaned daily mean and maximum air temperature series

# Load required package
library(lubridate)

# Set working directory
setwd("/raw data/temperature/weather station data")

# Import raw weather station data
files <- list.files(pattern = "\\.csv$")

read_weather_csv <- function(file) {
  df <- read.csv(file, skip = 5, stringsAsFactors = FALSE, header = FALSE)
  colnames(df) <- df[1, ]
  df <- df[-1, ]
  rownames(df) <- NULL
  df[df == "--"] <- NA
  colnames(df)[1] <- "datetime"
  colnames(df)[2] <- "Temp"
  df$datetime <- as.POSIXct(df$datetime, format="%d/%m/%y %H:%M")
  df$date <- as.Date(df$datetime)
  df$hour <- hour(df$datetime)
  df$Temp <- as.numeric(as.character(df$Temp))
  return(df)
}

weather_list <- lapply(files, read_weather_csv) 
weather_all <- do.call(rbind, weather_list)

# Calculate daily temperature mean & max of the new weather station data (since 2024)
daily_meanWeather_all <- aggregate(Temp ~ date, data=weather_all, FUN = mean, na.rm = TRUE)
daily_maxWeather_all <- aggregate(Temp ~ date, data=weather_all, FUN = max, na.rm = TRUE)

# Add temperature data from the previous weather station
weather_updated <- read.csv("/raw data/temperature/weather_data_updated.csv", stringsAsFactors = FALSE)
weather_updated$date <- weather_updated$Timestamp
weather_updated$mean_temp <- rowMeans(weather_updated[, c("AirTempMax24", "AirTempMin24")], na.rm = TRUE)

weather_updated_new <- weather_updated[, c("date", "mean_temp")]
weather_updated_newmax <- weather_updated[, c("date", "AirTempMax24")]

# Combine the datasets
daily_weather <- merge(daily_meanWeather_all, weather_updated_new, by = "date", all = TRUE)
daily_weather <- daily_weather[order(daily_weather$date), ]

daily_weathermax <- merge(daily_maxWeather_all, weather_updated_newmax, by = "date", all = TRUE)
daily_weathermax <- daily_weathermax[order(daily_weathermax$date), ]

# Select the study period
temperature_2024 <- daily_weather[daily_weather$date >= as.Date("2023-12-01"), ]
temperature_2024max <- daily_weathermax[daily_weathermax$date >= as.Date("2023-12-01"), ]

all_temp <- temperature_2024
all_tempmax <- temperature_2024max

# Remove identified measurement errors on 2023-12-29 & 2024-04-28
# Use the new weather station data from 2024-12-22 onwards
datelist <- c(as.Date("2023-12-29"), as.Date("2024-04-28"))

all_temp$mean_temp[all_temp$date %in% datelist] <- NA
all_temp$mean_temp[all_temp$date >= as.Date("2024-12-22")] <- NA
all_temp$final_temp <- ifelse(!is.na(all_temp$mean_temp), all_temp$mean_temp, all_temp$Temp)

all_tempmax$AirTempMax24[all_tempmax$date %in% datelist] <- NA
all_tempmax$AirTempMax24[all_tempmax$date >= as.Date("2024-12-22")] <- NA
all_tempmax$final_temp <- ifelse(!is.na(all_tempmax$AirTempMax24), all_tempmax$AirTempMax24, all_tempmax$Temp)
