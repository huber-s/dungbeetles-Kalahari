# Data preparation for mammal activity from camera trap data
# Input: CSV files containing camera trap image records and camera activity per day, camera trap locations and dung beetle pitfall trap locations (gpkg)
# Output: mean species rates per site group around the dung beetle traps

# Load required packages
library(tidyverse)
library(sf)
library(terra)
library(geodata)

# Set working directory
setwd("/raw data/cameratraps")

cameradata <- read.csv("TT_output_imagerow_DF.csv", stringsAsFactors = FALSE)
camera_days <- read_csv("Camera_Activity_by_day_DF.csv")

# Coordenates of the camera traps
camtraps <- st_read("CamTrapsLocations.gpkg")
camtraps$ID <- seq_len(nrow(camtraps))

sites_id_df <- st_drop_geometry(camtraps)[, c("site", "ID")]
cameradata <- cameradata %>%
  left_join(sites_id_df[, c("site", "ID")], by = "site")

# Drop the cameras not in the study area (stations 1,6,12 and all >51)
cdata_sa <- cameradata[cameradata$ID <= 51 & !cameradata$ID %in% c(1,6,12), ]
cdata_sa$date = as.Date(cdata_sa$timestamp)
cdata_sa$timestamp <- ymd_hms(cdata_sa$timestamp)

# June 9th to October 19, 2023
start_date <- as.Date("2023-06-09")
end_date   <- as.Date("2023-10-19")

cdata_sa <- cdata_sa[cdata_sa$date >= start_date & cdata_sa$date <= end_date, ]

# Keep maximum counts per species for the five consecutive images taken within the 0.3s interval
species_cols <- grep("^image_.*_count$", names(cdata_sa), value = TRUE)

cdata_sa$consectime <- round(as.numeric(cdata_sa$timestamp)/0.3) * 0.3
cdata_sa$consectime <- as.POSIXct(cdata_sa$consectime, origin="1970-01-01", tz=attr(cdata_sa$timestamp, "tzone"))

consecresult <- aggregate(
  cdata_sa[, species_cols],
  by = list(site = cdata_sa$site, camera = cdata_sa$camera, ID = cdata_sa$ID, timestamp = cdata_sa$consectime),
  FUN = max, na.rm=TRUE
)

# Same for 30-minute intervals (independent observations)
consecresult$half_hour <- as.POSIXct(
  floor(as.numeric(consecresult$timestamp)/(30*60)) * (30*60),
  origin="1970-01-01",
  tz=attr(consecresult$timestamp, "tzone")
)

result_30min <- aggregate(
  consecresult[, species_cols],
  by = list(site = consecresult$site, camera = consecresult$camera, half_hour = consecresult$half_hour),
  FUN = max, na.rm=TRUE
)

# Counts per camera over the entire study period
counts_all <- aggregate(
  result_30min[, species_cols],
  by = list(site = result_30min$site, camera = result_30min$camera),
  FUN = sum,
  na.rm = TRUE
)

counts_all$ID <- match(counts_all$site, sites_id_df$site)

# Add active days per camera (days without images taken are considered as inactive)
camera_days$day <- as.Date(camera_days$day)
days_with_images <- camera_days[camera_days$day >= start_date & camera_days$day <= end_date & camera_days$Number_of_images > 0,]

dcount <- aggregate(day ~ camera, data = days_with_images, FUN = function(x) length(unique(x)))
names(dcount)[2] <- "activedays"
counts_all <- merge(counts_all, dcount, by = "camera", all.x = TRUE)


# Keep species of interest
species <- c("hartebeest", "kudu", "wildebeest", "cattle", 
            "oryx", "duiker", "steenbok", "springbok", "eland", "porcupine", "aardvark", "warthog"
            )

counts_all <- counts_all[, c(
  "site", "ID" ,"camera", "activedays",
  grep(paste0(species, collapse="|"), names(counts_all), value = TRUE, ignore.case = TRUE)
)]


# Counts/active days per camera

counts_all <- counts_all %>%
  mutate(
    across(
      ends_with("_count"),
      ~ ifelse(is.na(activedays) | activedays == 0,
               NA_real_,
               .x / activedays),
      .names = "{gsub('^image_|_count$', '', .col)}_rate"
    )
  )


# Average two cameras at the same location into one site estimate
rate_cols <- grep("_rate$", names(counts_all), value = TRUE)

site_means <- counts_all %>%
  group_by(site) %>%
  summarise(
    ID = first(ID),
    across(all_of(rate_cols), ~ mean(.x, na.rm = TRUE))
  )


camtraps_vect <- vect(camtraps)
subset_camtraps <- camtraps_vect[camtraps_vect$ID < 52, ] 

# Location of the dung beetle pitfall traps
dbtraps <- st_read("DB_pitfalls.gpkg")
dbtraps_vect <- vect(dbtraps)


# circles with certain radius around the DB pitfall traps
dbtraps_rad <- project(dbtraps_vect, "EPSG:32734")
rad1 <- buffer(dbtraps_rad, width =1000)
rad1_n  <- project(rad1, "EPSG:4326")


# Plot
zaf <- gadm(country = "ZAF", level = 1, resolution = 2,
            path = "./maps/")
plot(zaf, xlim = c(21.756, 21.9), ylim = c(-27.02, -26.92))
plot(rad1_n, border="blue", lwd=2, add=TRUE)
points(dbtraps_vect, col ="red", pch=19, cex=0.8) #dung beetle traps
points(subset_camtraps, col = "black", pch = 19, cex=0.8) #all camera traps within study area

text(subset_camtraps,
     labels = subset_camtraps$ID,         
     cex = 0.3,
     pos = 3)

# Define the camera traps that correspond to the dung beetle sites
site_groups <- list(
  "group2" = c(7, 8, 13),
  "group3" = c(4, 5),
  "group4" = c(25, 24, 18),
  "group1" = c(28,29,32),
  "group5" = c(39,40,44),
  "group8" = c(38,43),
  "group6" = c(48),
  "group7" = c(50,51)
)

counts_all_grouped <- counts_all %>%
  mutate(
    site_group = case_when(
      ID %in% site_groups$group1 ~ "group1",
      ID %in% site_groups$group2 ~ "group2",
      ID %in% site_groups$group3 ~ "group3",
      ID %in% site_groups$group4 ~ "group4",
      ID %in% site_groups$group5 ~ "group5",
      ID %in% site_groups$group6 ~ "group6",
      ID %in% site_groups$group7 ~ "group7",
      ID %in% site_groups$group8 ~ "group8",
      TRUE ~ NA_character_
    )
  )

counts_all_grouped <- counts_all_grouped %>% filter(!is.na(site_group))

# Compute mean rates per species for each group
rate_cols <- grep("_rate$", names(counts_all_grouped), value = TRUE)

group_means <- counts_all_grouped %>%
  group_by(site_group) %>%
  summarise(
    across(all_of(rate_cols), ~ mean(.x, na.rm = TRUE))
  )

show(group_means)
