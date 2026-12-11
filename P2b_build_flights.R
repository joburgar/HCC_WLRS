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
# P2b_build_flights.R
#
# Translation of build_flights.py (created by Steve Wilson)
#
# Bringing in heli data cleaned using P2a_build_heli_base.R
############################################################

library(sf)
library(tidyverse)
library(bcdata)
library(janitor)

############################################################
# SETTINGS
############################################################

Sys.setenv(TZ = "America/Vancouver")
TIMEZONE <- "America/Vancouver"

MAX_GAP_MIN <- 10

MAX_JUMP_KM <- 15

AIRBORNE_KMH <- 60

THIN_S <- 120

run_id <- paste0(
  "g", MAX_GAP_MIN,
  "_j", MAX_JUMP_KM,
  "_air", AIRBORNE_KMH,
  "_t", THIN_S,
  "_c0710"
)

############################################################
# READ HELI DATA
############################################################

heli <- readRDS("fl_processed/heli_base.rds")

############################################################
# BUILD FLIGHT SEGMENTS
############################################################

heli_dt <- heli %>% st_drop_geometry() %>%
  mutate(tail = if_else(is.na(tail) | tail == "","unknown",tail)) %>%
  arrange(operator,tail,date_local,t_utc) %>%
  group_by(operator,tail,date_local) %>%
  mutate(gap_min =as.numeric(difftime(t_utc,lag(t_utc),units = "mins")),
         step_m =sqrt((x - lag(x))^2 +(y - lag(y))^2),
         new_file =source_file != lag(source_file),
         break_track =is.na(gap_min) |gap_min > MAX_GAP_MIN |step_m > MAX_JUMP_KM * 1000,
         segment_id =cumsum(break_track)) %>%
  ungroup()
names(heli_dt)


############################################################
# LOAD STUDY AREA
############################################################

herds <- bcdc_get_data("2b217585-f48d-4d9f-b7ba-746909ac35ca") %>% clean_names() %>% filter(ecotype == "Mountain")
study_area <- herds %>%st_buffer(20000)
# herds %>% count(herd_name)

# ggplot() + geom_sf(data = study_area,fill = "grey90",colour = "black") +
#   geom_sf(data = flight_lines,aes(colour = operator),linewidth = 0.3,alpha = 0.6) +
#   theme_bw()
# 
# ggplot() +
#   geom_sf(data = study_area,fill = "grey95") +
#   geom_sf(data = flight_lines %>%slice_sample(n = 50),aes(colour = factor(segment_id)),linewidth = 0.5,show.legend = FALSE) +
#   theme_bw()

############################################################
# MAIN
############################################################
source("P_functions.R")

tracks_obj <- build_tracks(
  pts = heli_dt,
  max_gap_s = MAX_GAP_MIN * 60,
  max_jump_m = MAX_JUMP_KM * 1000,
  airborne_kmh = AIRBORNE_KMH,
  area = study_area,
  early_hour = 7 + 10/60,
  thin_s = THIN_S
)

range(tracks_obj$tracks$track_id)

range(tracks_obj$flights_thin$track_id)

sum(tracks_obj$tracks$track_id %in% tracks_obj$flights_thin$track_id)

table(tracks_obj$tracks$time_res)
table(tracks_obj$flights_thin$thin_method)

nrow(tracks_obj$tracks)
nrow(tracks_obj$flights_thin)
nrow(tracks_obj$early_segments)

names(tracks_obj)

valid <- st_is_valid(tracks_obj$flights_thin)
tracks_obj$flights_thin <- tracks_obj$flights_thin[valid, ]

############################################################
# EXPORT OUTPUTS
############################################################

output_dir <- "outputs"
if(!dir.exists(output_dir)){dir.create(output_dir)}

write_csv(st_drop_geometry(flight_lines),file.path(output_dir,paste0("tracks_", run_id, ".csv")))

gpkg_out <- file.path(output_dir,paste0("flights_", run_id, ".gpkg"))

flight_lines_xy   <- st_zm(tracks_obj$tracks)
flights_thin_xy   <- st_zm(tracks_obj$flights_thin)
early_segments_xy <- st_zm(tracks_obj$early_segments)

st_write(flight_lines_xy,gpkg_out,layer = "flights",delete_layer = TRUE,quiet = TRUE)
st_write(flights_thin_xy,gpkg_out,layer = "flights_thin",delete_layer = TRUE,quiet = TRUE)
st_write(early_segments_xy,gpkg_out,layer = "early_segments",delete_layer = TRUE,quiet = TRUE)

cat("\nWrote:", gpkg_out, "\n")
# Wrote: outputs/flights_g10_j15_air60_t120_c0710.gpkg 