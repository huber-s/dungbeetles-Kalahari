# Data preparation for dung beetle abundances
# Input: raw CSV files containing individual capture records
# Output: site x survey x species x period abundance array

# Load required package
library(lubridate)

# Set working directory
setwd("/raw data/abundance")

# Import and combine raw abundance data files
nfiles=list.files()
df.raw=NULL

for(i in 1:length(nfiles)){
  temp=read.csv(nfiles[i],na.strings = c("","NA"))
  colnames(temp)[1:10]=c("date", "time","site", "pot", "habitat","main_vegetation","species","stage","number","capture")
  temp=temp[!is.na(temp$date),]
  temp$date=as.Date(temp$date,format="%d/%m/%y")
  temp=temp[order(temp$date),]
  df.raw=rbind(df.raw,temp[,c("date", "site", "pot", "habitat","species","stage","number","capture")])
  rm(temp)
}

df.raw$stage=factor(df.raw$stage)
df.raw$species=factor(df.raw$species)

# Aggregate counts within sampling units
df=aggregate(number~species+stage+date+site+capture,data = df.raw, sum,na.action = na.pass)

# Assign sampling occasions
df$occ=paste(isoweek(df$date),year(df$date),sep="_")

# Assign dates to the same sampling occasion
df$occ[df$date<"2024-03-01"]= unique(df$occ[df$date=="2024-02-10"]) 
df$occ[df$date=="2024-02-10"]= unique(df$occ[df$date=="2024-02-14"]) 
df$occ[df$date=="2024-12-31"]= unique(df$occ[df$date=="2025-01-03"]) 
df$occ[df$date=="2025-09-27"]= unique(df$occ[df$date=="2025-10-01"]) 
df$occ[df$date=="2025-10-31"]= unique(df$occ[df$date=="2025-11-04"]) 

df=df[order(df$date),]

# Assign soil type (site-level)
df$habitat=NA
df$habitat[df$site%in%c(1,4,5,6)]="white sand"
df$habitat[df$site%in%c(2,3,7,8)]="red sand"
df$habitat=factor(df$habitat)

with(df[df$number>0&!is.na(df$number),],table(species))

# Retain adult beetles
df=df[df$stage=="Adult",]

# Define chronological sampling periods
manual_order <- data.frame(
  occ = c("6_2024","11_2024","14_2024","17_2024","20_2024","23_2024","26_2024",
          "29_2024", "32_2024", "35_2024", "38_2024", "44_2024", "47_2024", "50_2024",
          "1_2025","4_2025","7_2025","10_2025","13_2025","16_2025","20_2025",
          "23_2025","26_2025","29_2025", "32_2025", "36_2025","40_2025", "45_2025", "48_2025", "51_2025","2_2026", "5_2026"),
  period_num = 1:32
)

sites    <- sort(unique(df$site))
surveys  <- sort(unique(df$capture))
n.site   <- length(sites)
n.survey <- length(surveys)
n.period <- length(manual_order$period_num)

# Build abundance arrays per species
counts <- function(df, species_name, manual_order) {
  df.sub <- df[df$species == species_name, ]
  df.sub <- df.sub[order(df.sub$date), ]
  df.sub <- merge(df.sub, manual_order, by.x = "occ", by.y = "occ", all.x = TRUE)
  
  C <- array(NA, dim = c(n.site, n.survey, n.period),
             dimnames = list(site = sites, survey = surveys, period = 1:n.period))
  
  for (i in seq_along(sites)) {
    for (j in seq_along(surveys)) {
      sub_rows <- df.sub[df.sub$site == sites[i] & df.sub$capture == surveys[j], , drop = FALSE]
      vals <- rep(NA, n.period)
      vals[sub_rows$period_num] <- sub_rows$number
      C[i, j, ] <- vals
    }
  }
  return(C)
}

sp_names <- c("Escarabaeus satyrus", "Scarabaeus proboscideus", "Pachylomera femoralis", "Pachylomera opaca")

C.list <- lapply(sp_names, function(sp) {
  C <- counts(df, sp, manual_order)
  
  # Set the observed counts in inactive periods to 0
  C[,, c(6:10, 22:26)] <- 0
  return(C)
})

names(C.list) <- c("C.es", "C.sp", "C.pf", "C.po")

# Combine into a site x survey x species x period array
C.full <- array(NA, dim = c(n.site, n.survey, 4, n.period))
for (k in 1:4) C.full[,, k, ] <- C.list[[k]]

