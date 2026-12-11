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
# P3_detect_encounters.R
#
# Translation of:
# 03_detect_encounters.py
#
# Joanna Burgar / Steve Wilson workflow
#
# First-pass translation:
#   - parameterized
#   - sensitivity-analysis ready
#   - modular functions
#
############################################################

library(sf)
library(tidyverse)
library(data.table)
library(lwgeom)

sf_use_s2(FALSE)

############################################################
# SETTINGS
############################################################

CRS_USE <- 3005

pars <- list(
  radius_km = 2.0,          # exposure distance
  hysteresis_m = 250,       # hysteresis for counting entries
  step_m = 25,              # densification step
  max_fix_interval_h = 12,  # anchor quality filter
  working_entries = 2,      # provisional arm assignment
  working_length_km = 8
)

ANCHOR_FILE <- "R_daily_anchors.csv"
FLIGHT_FILE <- "Outputs/flights_g10_j15_air60_t120_c0710.gpkg"

############################################################
# MAIN
############################################################
source("P_functions.R")

anchors <- read_anchors("R_daily_anchors.csv")
nrow(anchors)
names(anchors)
plot(st_geometry(anchors))

# check
summary(anchors$fix_interval_h)
range(anchors$anchor_time_utc,na.rm = TRUE)


## read_flights()
flights_obj <- read_flights("outputs/flights_g10_j15_air60_t120_c0710.gpkg")
flights <- flights_obj$flights
early_segments <- flights_obj$early_segments

# check
names(flights)
nrow(flights)
nrow(early_segments)
table(flights$timed)
table(flights$dense)

flights %>% st_drop_geometry() %>%
  select(track_id,operator,tail,timed,dense,thin_method,median_dt_s) %>%
  head()

class(st_geometry(flights))
class(flights$geom_t[[1]])
class(st_geometry(flights)[[1]])

## track_metrics()
# # check for one
# f <- flights[3, ]
# a <- anchors[1, ]
# xy <- st_coordinates(a); px <- xy[1]; py <- xy[2]
# 
# tm <- track_metrics(
#   track = st_geometry(f)[[1]],
#   px = px,py = py,radius_m = 1300,hyst_m = 250,step_m = 25,timed = f$timed,
#   t_start = f$t_first_airborne_utc,t_end = f$t_last_utc)
# tm
# 
# a_buf <- st_buffer(a, 1300)
# ggplot() + geom_sf(data = a_buf,fill = NA,colour = "red") +
#   geom_sf(data = f,colour = "blue",linewidth = 1) +
#   geom_sf(data = a,colour = "black",size = 2) +
#   theme_bw()
nrow(anchors)
nrow(anchor_buf)
nrow(flights)

radius_m <- 2500
anchor_buf <- st_buffer(anchors, radius_m + 250)
hits <- st_intersects(flights,anchor_buf)


############################################################
# SAVE
############################################################

write_csv(
  st_drop_geometry(encounters),
  "encounters.csv"
)

st_write(
  encounters,
  "encounters.gpkg",
  layer = "encounters",
  delete_layer = TRUE,
  quiet = TRUE
)

cat(
  "\nWrote encounters.csv and encounters.gpkg\n"
)

############################################################
# FUTURE SENSITIVITY GRID
############################################################

sensitivity_grid <- crossing(
  radius_km = c(1.3,2.0,3.4),
  working_entries = c(1,2,3),
  hysteresis_m = c(100,250,500),
  max_fix_interval_h = c(8,12,24)
)