# Copyright 2019 Province of British Columbia
# 
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at 
# 
# http://www.apache.org/licenses/LICENSE-2.0
# 
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

############################################################
# P1_daily_anchors.R
#
# Translation of daily_anchors.py (created by Steve Wilson)
#
# Creates one anchor per collar-day:
# Last caribou fix prior to local cutoff time
#
# Joanna Burgar
############################################################

library(sf)
library(tidyverse)
library(data.table)

############################################################
# USER SETTINGS
############################################################

INPUT_FILE <- "//sfp.idir.bcgov/home/perpetual/HCC_flight_data/HCC_data_share_14Sept2026.shp"

OUTPUT_STEM <- "daily_anchors"

COLLAR_FIELD <- "COLLAR_"
TIME_FIELD   <- "datetim"

Sys.setenv(TZ = "America/Vancouver")
TIMEZONE <- "America/Vancouver"

CUTOFF_HOUR <- 7 + 10/60     # 07:10

MAX_AGE_H <- 12

SEASON_MONTHS <- c(12,1,2,3,4) # Dec - April

############################################################

write_outputs <- function(anc,fixes_sf,output_stem){
  
  csv_out <-paste0(output_stem,".csv")
  
  gpkg_out <-paste0(output_stem,".gpkg")
  
  csv <- anc
  
  csv$cutoff_utc <-format(csv$cutoff_utc,"%Y-%m-%dT%H:%M:%SZ")
  
  csv$anchor_time_utc <-format(csv$anchor_time_utc,"%Y-%m-%dT%H:%M:%SZ")
  
  csv$next_fix_utc <-format(csv$next_fix_utc,"%Y-%m-%dT%H:%M:%SZ")
  
  write_csv(csv,csv_out)
  
  g <- st_as_sf(anc,coords=c("x","y"),crs=st_crs(fixes_sf))
  
  st_write(g,gpkg_out,layer="daily_anchors",delete_layer=TRUE,quiet=TRUE)
  
  cat("\nWrote:\n",csv_out,"\n","\n")
}

############################################################
# MAIN
############################################################
source("P_functions.R")


############################################################
# TESTING WITH ONE COLLAR

# fixes <- read_fixes(INPUT_FILE,COLLAR_FIELD,TIME_FIELD)
# collar_counts <- fixes |>st_drop_geometry() |>count(collar, sort = TRUE)
# head(collar_counts, 20)
# fixes_test <- fixes |>filter(collar == 82515)
# nrow(fixes_test)
# range(fixes_test$t)
# result <- build_anchors(fixes_test)
# head(result$anchors)
# anchors <- result$anchors
############################################################

fixes <- read_fixes(INPUT_FILE,COLLAR_FIELD,TIME_FIELD)

result <- build_anchors(fixes)

anchors <- result$anchors

report_anchors(anchors,result$n_all)
# ========================================
#   ANCHOR SUMMARY
# ========================================
#   
#   Collar-days considered: 59607 
# Anchors retained: 58189 
# Collars represented: 200 
# 
# fix_interval_h     n collars median_age_h p90_age_h
# <dbl> <int>   <int>     <dbl>     <dbl>
# 6     4294      16       3.15       3.16
# 8     13764     57       0.156      7.16
# 12    39767     124      3.15       3.16
# 15    347       2        1.16      10.2 
# 24    17        1        2.15       2.16
# 
# Anchors per season
# 
# 2020  2021  2022  2023  2024  2025  2026 
# 729  4338  8586 10668 10935 11736 11197 
 

write_outputs(anchors,fixes,OUTPUT_STEM)

