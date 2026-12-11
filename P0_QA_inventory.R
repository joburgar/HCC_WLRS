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
# 05_QA_inventory.R
#
# Purpose:
# Summarize the caribou and helicopter datasets before
# encounter detection and modelling.
#
# This script provides:
#
# 1) Overall analysis inventory
# 2) Herd-level monitoring summary
# 3) Collar-level monitoring summary
# 4) Telemetry fix-rate summary
# 5) Flight activity summary
# 6) Altitude summary by operator
# 7) Potential exposure summary
#
# NOTE:
# "Exposure" here means a caribou anchor location that falls
# within a specified screening distance of ANY flight line.
#
# This is not yet an encounter metric.
# Actual encounter metrics are calculated in P3.
#
############################################################

library(sf)
library(tidyverse)

############################################################
# LOAD INPUT DATA
############################################################

# Daily caribou anchors (CSV)
anchors <- read_csv("R_daily_anchors.csv",show_col_types = FALSE)

# Convert anchors to spatial points
anchors <- st_as_sf(anchors,coords = c("x", "y"),crs = 3005,remove = FALSE)

# Helicopter flight lines (GeoPackage)
flight_file <- "Outputs/flights_g10_j15_air60_t120_c0710.gpkg"
flights_full <- st_read(flight_file,layer = "flights",quiet = TRUE)
flights_thin <- st_read(flight_file,layer = "flights_thin",quiet = TRUE) # Thinned flights (geometry for spatial analysis)

# JOIN FLIGHT ATTRIBUTES TO THINNED GEOMETRY
flight_lookup <- flights_full %>% st_drop_geometry() %>%
  select(track_id,operator,tail,date_local,season,time_res,t_first_utc,t_last_utc,length_km,median_dt_s)

flights <- flights_thin %>%
  left_join(flight_lookup,by = "track_id",relationship = "many-to-one") %>%
  mutate(date_local = as.Date(date_local),timed = time_res == "per_point",dense = !is.na(thin_method) &coalesce(median_dt_s, 0) <= 30)


# extract flight parameters from filename
flight_name <- basename(flight_file)
MAX_GAP_MIN  <- as.numeric(sub(".*_g([0-9]+)_.*", "\\1", flight_name))
MAX_JUMP_KM  <- as.numeric(sub(".*_j([0-9]+)_.*", "\\1", flight_name))
AIRBORNE_KMH <- as.numeric(sub(".*_air([0-9]+)_.*", "\\1", flight_name))
THIN_S       <- as.numeric(sub(".*_t([0-9]+)_.*", "\\1", flight_name))
ANCHOR_CUTOFF <- sub(".*_c([0-9]{2})([0-9]{2})\\.gpkg$", "\\1:\\2", flight_name)


# Helicopter GPS points
heli <- readRDS("fl_processed/heli_base.rds")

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
# LOAD HERD LOOKUP
############################################################

# collar_summary already contains herd_name and collar ID
# use it rather than redoing spatial joins

collar_lookup <- read_csv("Outputs/collar_summary.csv",show_col_types = FALSE) %>%
  filter(!is.na(herd_name)) %>%
  group_by(COLLAR_ID, winter, herd_name) %>%
  summarise(fixes = sum(fixes, na.rm = TRUE),.groups = "drop") %>%
  group_by(COLLAR_ID, winter) %>%
  slice_max(fixes, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(COLLAR_ID, winter, herd_name)

############################################################
# JOIN HERD TO ANCHORS
############################################################

anchors <- anchors %>%
  select(-any_of(c("COLLAR_ID", "herd_name", "winter"))) %>%
  mutate(COLLAR_ID = as.numeric(collar),month = lubridate::month(date_local),
    winter = case_when(
      month %in% c(11, 12) ~ lubridate::year(date_local) + 1,
      month %in% c(1, 2, 3, 4) ~ lubridate::year(date_local),
      TRUE ~ NA_real_)) %>%
  left_join(collar_lookup,by = c("COLLAR_ID", "winter"),relationship = "many-to-one")

# ############################################################
# # EXPORT COLLAR-WINTER HERD ASSIGNMENTS FOR REVIEW
# ############################################################
# 
# herd_assignment_review <- collar_lookup %>%
#   rename(assigned_herd = herd_name) %>%
#   left_join(read_csv("Outputs/collar_summary.csv",
#                      show_col_types = FALSE) %>%
#               filter(!is.na(herd_name)) %>%
#               group_by(COLLAR_ID, winter) %>%
#               summarise(total_fixes = sum(fixes, na.rm = TRUE),
#                         herds_recorded = paste(sort(unique(herd_name)),collapse = ", "),
#                         n_herds = n_distinct(herd_name),.groups = "drop"),
#             by = c("COLLAR_ID", "winter")) %>%
#   arrange(winter, assigned_herd, COLLAR_ID)
# 
# # Display summary
# print(herd_assignment_review, n = 30)
# 
# # Export for colleague review
# write_csv(herd_assignment_review,"Outputs/collar_winter_herd_assignments_review.csv")
# 
############################################################
# QA CHECK
############################################################

cat("\n")
cat("=====================================\n")
cat("HERD ASSIGNMENT QA\n")
cat("=====================================\n")
print(anchors %>%
        st_drop_geometry() %>%
        summarise(collars_total = n_distinct(collar),
                  collars_with_herd = n_distinct(collar[!is.na(herd_name)]),
                  collars_missing_herd = n_distinct(collar[is.na(herd_name)]))
)

anchors %>% st_drop_geometry() %>%
  summarise(total_anchors = n(),
            anchors_with_herd = sum(!is.na(herd_name)),
            anchors_missing_herd = sum(is.na(herd_name)))

############################################################
# CHECK DATE COVERAGE
############################################################

anchors %>% st_drop_geometry() %>%
  summarise(first_date = min(date_local, na.rm = TRUE),last_date = max(date_local, na.rm = TRUE),unique_days = n_distinct(date_local))

flights %>% st_drop_geometry() %>%
  summarise(total_flights = n(),missing_dates = sum(is.na(date_local)),
            first_date = min(date_local, na.rm = TRUE),last_date = max(date_local, na.rm = TRUE))

flights %>% st_drop_geometry() %>%
  summarise(first_date = min(date_local, na.rm = TRUE),last_date = max(date_local, na.rm = TRUE),unique_days = n_distinct(date_local))

# Check how many dates occur in both datasets
length(intersect(as.Date(anchors$date_local),as.Date(flights$date_local)))

############################################################
# SAME-DAY SPATIAL SCREENING
############################################################
SCREEN_RADIUS_M <- 5000

# Ensure dates match in format
anchors$date_local <- as.Date(anchors$date_local)
flights$date_local <- as.Date(flights$date_local)

# Ensure both datasets use BC Albers
anchors <- st_transform(anchors, 3005)
flights <- st_transform(flights, 3005)

# Create anchor buffers
anchor_buffers <- st_buffer(anchors,SCREEN_RADIUS_M)

# Find spatial intersections
matches <- st_intersects(anchor_buffers,flights)

# Retain only flights occurring on the same local date
anchor_overlap <- vapply(seq_along(matches),function(i) {
  flight_ids <- matches[[i]]
  if (length(flight_ids) == 0)
    return(FALSE)
  any(flights$date_local[flight_ids] == anchors$date_local[i],na.rm = TRUE)},
  logical(1)
)


anchors %>%
  st_drop_geometry() %>%
  mutate(overlap = anchor_overlap) %>%
  filter(overlap) %>%
  group_by(herd_name) %>%
  summarise(anchor_days = n(),collars = n_distinct(collar),median_fix_h = median(fix_interval_h),.groups = "drop") %>%
  arrange(desc(anchor_days))


############################################################
# OVERALL ANALYSIS INVENTORY
############################################################

analysis_inventory <- tibble(
  metric = c(
    "Herds represented",
    "Independent collars",
    "Collar-winters",
    "Anchor-days",
    "Mean fix interval (h)",
    "Median fix interval (h)",
    "Thinned flight tracks",
    "Operators",
    "Same-day anchor overlaps (1300 m)",
    "% anchor-days with same-day overlap",
    "Collars with same-day overlap"
  ),
  
  value = c(
    n_distinct(anchors$herd_name, na.rm = TRUE),
    n_distinct(anchors$collar),
    anchors %>%
      st_drop_geometry() %>%
      distinct(collar, winter) %>%
      nrow(),
    nrow(anchors),
    round(mean(anchors$fix_interval_h, na.rm = TRUE), 2),
    round(median(anchors$fix_interval_h, na.rm = TRUE), 2),
    nrow(flights),
    n_distinct(flights$operator, na.rm = TRUE),
    sum(anchor_overlap),
    round(100 * sum(anchor_overlap) / nrow(anchors), 2),
    
    anchors %>%
      st_drop_geometry() %>%
      mutate(overlap = anchor_overlap) %>%
      filter(overlap) %>%
      summarise(n = n_distinct(collar)) %>%
      pull(n)
  ))

analysis_inventory

############################################################
# HERD SUMMARY
############################################################

herd_summary <- anchors %>% st_drop_geometry() %>%
  mutate(overlap = anchor_overlap) %>%
  group_by(herd_name) %>%
  summarise(
    collars = n_distinct(collar),
    collar_winters = n_distinct(paste(collar, winter)),
    anchor_days = n(),
    mean_fix_h = round(mean(fix_interval_h, na.rm = TRUE), 2),
    median_fix_h = round(median(fix_interval_h, na.rm = TRUE), 2),
    overlap_anchor_days = sum(overlap),
    pct_overlap_anchor_days = round(100 * overlap_anchor_days / anchor_days, 1),
    overlap_collars = n_distinct(collar[overlap]),
    pct_overlap_collars = round(100 * overlap_collars / collars, 1),
    # Restrict to collars with fix intervals <= 12 h
    anchor_days_12h = sum(fix_interval_h <= 12, na.rm = TRUE),
    overlap_days_12h = sum(overlap & fix_interval_h <= 12, na.rm = TRUE),
    overlap_collars_12h = n_distinct(collar[overlap & !is.na(fix_interval_h) & fix_interval_h <= 12]),.groups = "drop") %>%
  arrange(desc(overlap_anchor_days))

herd_summary

############################################################
# COLLAR SUMMARY
############################################################

# Useful for checking whether exposure
# is spread across many individuals or
# concentrated among only a few collars.

collar_summary_analysis <- anchors %>%
  st_drop_geometry() %>%
  mutate(overlap = anchor_overlap) %>%
  group_by(herd_name, collar, winter) %>%
  summarise(
    anchor_days = n(),
    mean_fix_h = round(mean(fix_interval_h, na.rm = TRUE), 2),
    overlap_days = sum(overlap),
    pct_overlap = round(100 * overlap_days / anchor_days, 1),
    # Restrict to fix intervals <= 12 hours
    anchor_days_12h = sum(fix_interval_h <= 12, na.rm = TRUE),
    overlap_days_12h = sum(overlap & fix_interval_h <= 12, na.rm = TRUE),
    pct_overlap_12h = if_else(anchor_days_12h > 0,round(100 * overlap_days_12h / anchor_days_12h, 1),NA_real_),.groups = "drop") %>%
  arrange(herd_name, collar, winter)

collar_summary_analysis

############################################################
# FLIGHT SUMMARY
############################################################

flight_summary <- flights %>%
  st_drop_geometry() %>%
  group_by(operator) %>%
  summarise(
    flights = n(),
    operating_days = n_distinct(date_local),
    aircraft = n_distinct(tail),
    total_km = round(sum(length_km, na.rm = TRUE), 1),
    mean_track_km = round(mean(length_km, na.rm = TRUE), 1),
    median_track_km = round(median(length_km, na.rm = TRUE), 1),
    pct_timed = round(100 * mean(timed, na.rm = TRUE), 1),
    pct_dense = round(100 * mean(dense, na.rm = TRUE), 1),.groups = "drop") %>%
  arrange(desc(total_km))

flight_summary

############################################################
# ALTITUDE SUMMARY
############################################################

# Altitude values should be interpreted
# cautiously because altitude quality may
# vary among operators and source systems.

altitude_summary <- heli_dt %>%
  group_by(operator) %>% 
  summarise(gps_points = n(),
            mean_alt_m =round(mean(alt_m,na.rm = TRUE),0),
            median_alt_m =round(median(alt_m,na.rm = TRUE),0),
            p10_alt_m =round(quantile(alt_m,0.10,na.rm = TRUE),0),
            p90_alt_m =round(quantile(alt_m,0.90,na.rm = TRUE),0),
            .groups = "drop") %>%
  arrange(desc(gps_points))


############################################################
# SAVE QA RESULTS BY SCREENING DISTANCE
############################################################

qa_file <- "Outputs/QA/qa_screening_comparison.rds"
dir.create("Outputs/QA", recursive = TRUE, showWarnings = FALSE)

# Load existing results, if available
qa_results <- if (file.exists(qa_file)) {readRDS(qa_file)} else {
  list()
}

# Save results for current screening distance
screen_id <- paste0("screen_", SCREEN_RADIUS_M, "m")

qa_results[[screen_id]] <- list(
  screening_distance_m = SCREEN_RADIUS_M,
  analysis_inventory = analysis_inventory,
  herd_summary = herd_summary,
  collar_summary = collar_summary_analysis,
  flight_summary = flight_summary,
  altitude_summary = altitude_summary
)

# Save updated object
saveRDS(qa_results, qa_file)

cat("Saved QA results for", SCREEN_RADIUS_M, "m\n")

############################################################
# COMPARE QA RESULTS ACROSS SCREENING DISTANCES
############################################################

qa_results <- readRDS("Outputs/QA/qa_screening_comparison.rds")

# Combine all summaries across screening distances
inventory_comparison <- purrr::map_dfr(qa_results,~ mutate(.x$analysis_inventory,screening_distance_m = .x$screening_distance_m))
herd_comparison <- purrr::map_dfr(qa_results,~ mutate(.x$herd_summary,screening_distance_m = .x$screening_distance_m))
collar_comparison <- purrr::map_dfr(qa_results,~ mutate(.x$collar_summary,screening_distance_m = .x$screening_distance_m))
flight_comparison <- purrr::map_dfr(qa_results,~ mutate(.x$flight_summary,screening_distance_m = .x$screening_distance_m))
altitude_comparison <- purrr::map_dfr(qa_results,~ mutate(.x$altitude_summary,screening_distance_m = .x$screening_distance_m))

############################################################
# EXPORT COMPARISON TABLES
############################################################

write_csv(inventory_comparison,"Outputs/QA/inventory_comparison.csv")
write_csv(herd_comparison,"Outputs/QA/herd_comparison.csv")
write_csv(collar_comparison,"Outputs/QA/collar_comparison.csv")
write_csv(flight_comparison,"Outputs/QA/flight_comparison.csv")
write_csv(altitude_comparison,"Outputs/QA/altitude_comparison.csv")