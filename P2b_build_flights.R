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
# library(data.table)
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


build_tracks <- function(
    pts,
    max_gap_s,
    max_jump_m,
    airborne_kmh = 60,
    area = NULL,
    early_hour = 7 + 10/60,
    thin_s = 120,
    kml_dense_step_m = 150,
    kml_assumed_s = 1
){
  
  pts <- pts %>%
    mutate(
      tail = replace_na(tail, "unknown"),
      timed = !is.na(t_utc)
    )
  
  file_start <- pts %>%
    group_by(source_file) %>%
    summarise(.fs = min(t_utc, na.rm = TRUE))
  
  pts <- pts %>%
    left_join(file_start, by = "source_file") %>%
    arrange(
      operator,
      tail,
      date_local,
      .fs,
      source_file,
      t_utc
    )
  
  rows <- list()
  thin_rows <- list()
  early_rows <- list()
  
  untimed_pending <- list()
  op_dt <- list()
  
  n_keep <- max(1, round(thin_s / kml_assumed_s))
  
  aircraft_days <- split(
    pts,
    interaction(
      pts$operator,
      pts$tail,
      pts$date_local,
      drop = TRUE
    )
  )
  
  for(d in aircraft_days){
    
    op <- first(d$operator)
    tail <- first(d$tail)
    day <- first(d$date_local)
    
    xy <- as.matrix(d[, c("x","y")])
    
    #################################################
    # REMOVE DUPLICATE VERTICES
    #################################################
    
    keep <- c(
      TRUE,
      rowSums(abs(diff(xy))) > 0
    )
    
    d <- d[keep, ]
    xy <- xy[keep, , drop = FALSE]
    
    if(nrow(d) < 2)
      next
    
    #################################################
    # BREAKS
    #################################################
    
    z <- d$alt_m
    
    step <- c(
      NA,
      sqrt(rowSums(diff(xy)^2))
    )
    
    dt <- c(
      NA,
      as.numeric(diff(d$t_utc), units = "secs")
    )
    
    new_file <- c(
      TRUE,
      d$source_file[-1] != d$source_file[-nrow(d)]
    )
    
    brk <- (
      replace_na(step > max_jump_m, FALSE) |
        replace_na(dt > max_gap_s, FALSE) |
        replace_na(new_file, FALSE)
    )

    brk[1] <- TRUE
    
    part_id <- cumsum(brk)
    
    #################################################
    # ALTITUDE INTERPOLATION
    #################################################
    
    zf <- z
    
    for(p in unique(part_id)){
      
      ii <- which(part_id == p)
      
      ok <- is.finite(z[ii])
      
      if(any(ok) && !all(ok)){
        
        zf[ii] <- approx(
          x = ii[ok],
          y = z[ii][ok],
          xout = ii,
          method = "linear",
          rule = 2
        )$y
      }
    }
    
    n_alt_filled <-
      sum(is.finite(zf)) -
      sum(is.finite(z))
    
    sum(!is.finite(zf))
    xyz <- cbind(xy, zf)
    
    #################################################
    # GEOMETRY PARTS
    #################################################
    
    parts <- list()
    
    for(p in unique(part_id)){
      
      idx <- which(part_id == p)
      
      if(length(idx) >= 2){
        
        coords <- xyz[idx, ]

        if(anyNA(coords[,3])){
          coords <- coords[,1:2]
        }
        
        parts[[length(parts)+1]] <-
          st_linestring(as.matrix(coords))
                
        # parts[[length(parts)+1]] <-
        #   st_linestring(
        #     xyz[idx, ]
        #   )
      }
    }
    
    if(length(parts) == 0)
      next
    
    geom <- if(length(parts) == 1){
      
      parts[[1]]
      
    } else {
      
      st_multilinestring(
        lapply(parts, unclass)
      )
    }
    
    #################################################
    # TRACK METRICS
    #################################################
    
    within <- step[!brk]
    dts <- dt[!brk]
    
    spd <- ifelse(
      !brk & dt > 0,
      step / dt * 3.6,
      NA_real_
    )
    
    air <- which(spd > airborne_kmh)
    
    t_air <- if(length(air))
      d$t_utc[air[1]-1]
    else
      as.POSIXct(NA)
    
    #################################################
    # STUDY AREA
    #################################################
    
    in_area <- NA
    t_air_area <- as.POSIXct(NA)
    
    if(!is.null(area)){
      
      pts_sf <- st_as_sf(
        data.frame(x = xy[,1], y = xy[,2]),
        coords = c("x", "y"),
        crs = 3005
      )
      
      inside <- lengths(
        st_within(pts_sf, area)
      ) > 0
      
      in_area <- any(inside)
      
      if(length(air)){
        
        air_in <-
          air[
            inside[air] |
              inside[pmax(air-1,1)]
          ]
        
        if(length(air_in))
          t_air_area <- d$t_utc[air_in[1]-1]
      }
    }
    
    #################################################
    # EARLY SEGMENTS
    #################################################
    
    if(all(d$timed)){
      
      loc <- with_tz(d$t_utc, TIMEZONE)
      
      hr <-
        hour(loc) +
        minute(loc)/60 +
        second(loc)/3600
      
      seg <- which(
        !brk[-1] &
          hr[-length(hr)] < early_hour
      )
      
      for(i in seg){
        
        coords <- xyz[i:(i+1), ]
        
        if(anyNA(coords[,3])){coords <- coords[,1:2]}
        
        early_rows[[length(early_rows)+1]] <-
          st_sf(operator = op,tail = ifelse(tail=="unknown", NA, tail),
                date_local = day,t_start_utc = d$t_utc[i],
                geometry = st_sfc(st_linestring(as.matrix(coords)),crs = 3005))
        
        # early_rows[[length(early_rows)+1]] <-
        #   st_sf(
        #     operator = op,
        #     tail = ifelse(tail=="unknown", NA, tail),
        #     date_local = day,
        #     t_start_utc = d$t_utc[i],
        #     geometry = st_sfc(st_linestring(xyz[i:(i+1), ]),crs = 3005)
        #   )
      }
    }
    
    #################################################
    # THIN TIMED TRACKS
    #################################################
    
    track_id <- length(rows)
    
    if(all(d$timed)){
      
      ts <-
        as.numeric(
          d$t_utc - first(d$t_utc),
          units = "secs"
        )
      
      thin_parts <- list()
      
      for(pid in unique(part_id)){
        
        idx <- which(part_id == pid)
        
        b <- floor(
          (ts[idx] - ts[idx[1]]) /
            thin_s
        )
        
        sel <- idx[
          c(TRUE, diff(b) != 0)
        ]
        
        
        if(length(sel) >= 2){
          
          coords <- xyz[sel, ]
          
          if(anyNA(coords[,3])){
            coords <- coords[,1:2]
          }
          
          thin_parts[[length(thin_parts)+1]] <-
            st_linestring(as.matrix(coords))
          
        }  
      }
      
      if(length(thin_parts)){
        
        thin_geom <- if(length(thin_parts) == 1){
          
          thin_parts[[1]]
          
        } else {
          
          st_multilinestring(
            lapply(thin_parts, unclass)
          )
        }
        
        thin_rows[[length(thin_rows)+1]] <-
          st_sf(
            track_id = track_id,
            thin_method =
              paste0("time_", thin_s, "s"),
            n_points_thin =
              sum(
                sapply(
                  thin_parts,
                  nrow
                )
              ),
            geometry =
              st_sfc(
                thin_geom,
                crs = 3005
              )
          )
      }
    }
    
    #################################################
    # FINAL TRACK ROW
    #################################################
    
    rows[[length(rows)+1]] <-
      st_sf(
        track_id = track_id,
        operator = op,
        tail = ifelse(tail=="unknown", NA, tail),
        date_local = day,
        season = year(day) + (month(day) == 12),
        time_res =
          if(all(d$timed))
            "per_point"
        else if(!any(d$timed))
          "none"
        else
          "mixed",
        t_first_utc = min(d$t_utc, na.rm = TRUE),
        t_last_utc = max(d$t_utc, na.rm = TRUE),
        t_first_airborne_utc = t_air,
        t_first_airborne_area_utc = t_air_area,
        in_study_area = in_area,
        n_points = nrow(d),
        n_parts = length(parts),
        length_km =
          round(
            as.numeric(
              st_length(
                st_sfc(geom, crs=3005)
              )
            ) / 1000,
            2
          ),
        median_step_m =
          median(within, na.rm = TRUE),
        median_dt_s =
          median(dts, na.rm = TRUE),
        n_alt_filled =
          n_alt_filled,
        geometry =
          st_sfc(
            geom,
            crs = 3005
          )
      )
  }
  
  tracks <- do.call(rbind, rows)
  
  thin <- if(length(thin_rows))
    do.call(rbind, thin_rows)
  else
    st_sf()
  
  early <- if(length(early_rows))
    do.call(rbind, early_rows)
  else
    st_sf()
  
  list(
    tracks = tracks,
    flights_thin = thin,
    early_segments = early
  )
}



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