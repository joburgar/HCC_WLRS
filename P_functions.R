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

#############################################################
# Functions - translating Python to R
# 11 - December - 2026
# Joanna Burgar (adapted from Steve Wilson)
############################################################


#############################################################
# P1_daily_anchors.R
############################################################

read_fixes <- function(path,
                       collar_field,
                       time_field){
  
  cat("\nReading telemetry...\n")
  
  g <- st_read(path, quiet = TRUE)
  
  if(is.na(st_crs(g))){stop("Input layer has no CRS")}
  
  g <- g %>%
    rename(collar = all_of(collar_field),time_raw = all_of(time_field))
  
  g$collar <- as.integer(round(as.numeric(g$collar)))
  
  # Parse time as UTC
  g$t <- ymd_hms(as.character(g$time_raw),tz = "UTC")
  
  if(any(is.na(g$t))){stop("Failed to parse one or more timestamps")}
  
  g <- g %>% distinct(collar, t, .keep_all = TRUE) %>% arrange(collar, t)
  
  g
}

############################################################

calc_fix_interval <- function(fixes){
  fixes %>%
    st_drop_geometry() %>%
    arrange(collar, t) %>%
    group_by(collar) %>%
    mutate(dt_h = as.numeric(difftime(t,lag(t),units = "hours"))) %>%
    summarise(fix_interval_h =round(median(dt_h, na.rm = TRUE)),.groups = "drop")
}

# sched <- calc_fix_interval(fixes_test)

############################################################

create_candidate_days <- function(fixes){
  
  local_dates <- fixes %>%
    st_drop_geometry() %>%
    mutate(date_local =as.Date(with_tz(t, TIMEZONE))) %>%
    select(collar, date_local)
  
  d1 <- distinct(local_dates)
  
  d2 <- d1 %>%
    mutate(date_local = date_local + 1)
  
  bind_rows(d1, d2) %>%
    distinct() %>%
    filter(month(date_local) %in% SEASON_MONTHS)
}

# days <- create_candidate_days(fixes_test)
# head(days)
# nrow(days)
# range(days$date_local)

############################################################

build_cutoffs <- function(days){
  days %>%
    mutate(
      cutoff_local =ymd_hms(paste(date_local,sprintf("%02d:%02d:00",
                                                     floor(CUTOFF_HOUR),round((CUTOFF_HOUR %% 1) * 60))),tz = TIMEZONE),
      
      cutoff_utc =with_tz(cutoff_local,"UTC")) %>%
    arrange(cutoff_utc)
}


############################################################

build_anchors <- function(fixes){
  
  sched <- calc_fix_interval(fixes)
  days <- create_candidate_days(fixes)
  days <- build_cutoffs(days)
  
  ##########################################################
  # PREP DATA.TABLES
  ##########################################################
  
  fx <- fixes
  
  coords <- st_coordinates(fx)
  
  fx <- fx %>%
    mutate(x = coords[,1],y = coords[,2]) %>%
    st_drop_geometry()
  
  fx_dt <- as.data.table(fx %>%select(collar,t,x,y))
  
  days_dt <- as.data.table(days)
  
  setkey(fx_dt, collar, t)
  
  ##########################################################
  # LAST FIX BEFORE CUTOFF
  ##########################################################
  
  ##########################################################
  # LAST FIX BEFORE CUTOFF
  ##########################################################
  
  anc <- copy(days_dt)
  
  anc[, anchor_time_utc :=
        as.POSIXct(sapply(seq_len(.N),function(i){
          hits <- fx_dt[collar == anc$collar[i] & t < anc$cutoff_utc[i]]$t
          if(length(hits) == 0) return(NA)
          max(hits)}),
          origin = "1970-01-01",
          tz = "UTC")]
  
  anc[, anchor_age_h :=
        as.numeric(difftime(cutoff_utc,anchor_time_utc,units = "hours"))]
  
  ##########################################################
  # FIRST FIX AFTER CUTOFF
  ##########################################################
  
  anc[, next_fix_utc :=as.POSIXct(sapply(seq_len(.N),function(i){
    hits <- fx_dt[collar == anc$collar[i] &t >= anc$cutoff_utc[i]]$t
    if(length(hits) == 0) return(NA)min(hits)}),
    origin = "1970-01-01",tz = "UTC")]
  
  anc[, next_fix_gap_h :=as.numeric(difftime(next_fix_utc,anchor_time_utc,units = "hours"))]
  
  ##########################################################
  # ADDITIONAL METRICS
  ##########################################################
  
  anc[, next_fix_gap_h :=as.numeric(difftime(next_fix_utc,anchor_time_utc,units = "hours"))]
  anc[, anchor_time_local :=format(with_tz(anchor_time_utc,TIMEZONE),"%Y-%m-%d %H:%M:%S")]
  
  ##########################################################
  # SEASON LABEL
  ##########################################################
  
  anc[, season :=year(cutoff_utc) +ifelse(month(cutoff_utc) == 12,1,0)]
  # table(anc$season)
  # nrow(anc)
  # summary(anc$anchor_age_h)
  # summary(anc$next_fix_gap_h)
  # sum(is.na(anc$anchor_time_utc))
  # sum(is.na(anc$next_fix_utc))
  
  anc <- merge(anc,sched,by="collar",all.x=TRUE)
  # head(anc$fix_interval_h)
  # unique(anc$fix_interval_h)
  n_all <- nrow(anc)
  
  # FILTERING
  anc <- anc %>%
    filter(!is.na(anchor_time_utc),anchor_age_h <= MAX_AGE_H,!is.na(next_fix_utc))
  
  ##########################################################
  # ADD ANCHOR COORDINATES
  ##########################################################
  
  anchor_xy <- fx_dt[, .(collar,anchor_time_utc = t,x,y)]
  anc <- merge(anc,anchor_xy,by = c("collar", "anchor_time_utc"),all.x = TRUE)
  
  ##########################################################
  # FINAL FORMATTING
  ##########################################################
  anc <- anc %>%arrange(collar,date_local)
  
  return(list(anchors = anc,n_all = n_all))
}
############################################################

report_anchors <- function(anc, n_all){
  
  cat("\n")
  cat("========================================\n")
  cat("ANCHOR SUMMARY\n")
  cat("========================================\n")
  
  cat("\nCollar-days considered:",n_all,"\n")
  cat("Anchors retained:",nrow(anc),"\n")
  cat("Collars represented:",length(unique(anc$collar)),"\n\n")
  
  print(anc %>%
          group_by(fix_interval_h) %>%
          summarise(n = n(),collars=n_distinct(collar),
                    median_age_h=median(anchor_age_h),
                    p90_age_h=quantile(anchor_age_h,0.90),.groups="drop"))
  
  cat("\nAnchors per season\n")
  print(table(anc$season))
}

#############################################################
# P2b_build_flights.R
############################################################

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
    
    keep <- c(TRUE,rowSums(abs(diff(xy))) > 0)
    d <- d[keep, ]
    xy <- xy[keep, , drop = FALSE]
    if(nrow(d) < 2)
      next
    
    #################################################
    # BREAKS
    #################################################
    
    z <- d$alt_m
    
    step <- c(NA,sqrt(rowSums(diff(xy)^2)))
    
    dt <- c(NA,as.numeric(diff(d$t_utc), units = "secs"))
    
    new_file <- c(TRUE,d$source_file[-1] != d$source_file[-nrow(d)])
    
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

#############################################################
# P3_detect_encounters.R
############################################################

# READ ANCHORS

read_anchors <- function(path, max_interval_h = 12) {
  
  if (tools::file_ext(path) == "csv") {
    a <- readr::read_csv(path, show_col_types = FALSE)
    a <- sf::st_as_sf(a,coords = c("x", "y"),crs = 3005,remove = FALSE)
  } else {
    a <- sf::st_read(path, quiet = TRUE) |>
      sf::st_transform(3005)
  }
  a$date_local <- as.Date(a$date_local)
  a$anchor_time_utc <-lubridate::ymd_hms(a$anchor_time_utc,tz = "UTC")
  a <- a |>dplyr::filter(fix_interval_h <= max_interval_h)
  a
}

############################################################
# READ FLIGHT OBJECTS
read_flights <- function(gpkg_path) {
  
  ##########################################################
  # FULL FLIGHTS
  ##########################################################
  
  flights <- st_read(gpkg_path,layer = "flights",quiet = TRUE)
  flights$date_local <- as.Date(flights$date_local)
  flights$t_first_utc <-suppressWarnings(lubridate::ymd_hms(flights$t_first_utc,tz = "UTC"))
  flights$t_last_utc <-suppressWarnings(lubridate::ymd_hms(flights$t_last_utc,tz = "UTC"))
  flights$t_first_airborne_utc <-suppressWarnings(lubridate::ymd_hms(flights$t_first_airborne_utc,tz = "UTC"))
  flights$t_first_airborne_area_utc <-suppressWarnings(lubridate::ymd_hms(flights$t_first_airborne_area_utc,tz = "UTC"))
  flights <- flights %>%mutate(timed = time_res == "per_point")
  
  ##########################################################
  # THINNED FLIGHTS
  ##########################################################
  
  flights_thin <- st_read(gpkg_path,layer = "flights_thin",quiet = TRUE)
  thin_lookup <-flights_thin %>%st_drop_geometry() %>%select(track_id,thin_method) %>%
    mutate(geom_t = st_geometry(flights_thin))
  flights <-flights %>%left_join(thin_lookup,by = "track_id")
  
  ##########################################################
  # DENSE TRACK FLAG
  ##########################################################
  
  flights <- flights %>% mutate(dense =!is.na(thin_method) &coalesce(median_dt_s, 0) <= 30)
  
  ##########################################################
  # EARLY SEGMENTS
  ##########################################################
  
  early_segments <- st_read(gpkg_path,layer = "early_segments",quiet = TRUE)
  early_segments$date_local <-as.Date(early_segments$date_local)
  early_segments$t_start_utc <-suppressWarnings(lubridate::ymd_hms(early_segments$t_start_utc,tz = "UTC"))
  
  ##########################################################
  # RETURN
  ##########################################################
  
  list(flights = flights,early_segments = early_segments)
  
}

############################################################
# TRACK METRICS
# Every flight gets the same core metrics. 
# Timed flights get extra metrics. 
# KML-derived flights return NA for time-based metrics.

track_metrics <- function(track,px,py,radius_m,hyst_m = 250,step_m = 25,
                          timed = FALSE,t_start = NULL,t_end = NULL) 
{
  entries <- 0L
  length_m <- 0
  min_dist_m <- Inf
  
  exposure_time_s <- NA_real_
  activity_duration_s <- NA_real_
  
  #------------------------------------------------------
  # handle LINESTRING and MULTILINESTRING
  #------------------------------------------------------
  
  parts <- if (inherits(track, "MULTILINESTRING")) {
    st_cast(st_sf(geometry = st_sfc(track, crs = 3005)),"LINESTRING")$geometry
  } else {
    st_sfc(track, crs = 3005)
  }
  
  #------------------------------------------------------
  # Steve's metrics
  #------------------------------------------------------
  
  all_inside_times <- c()
  
  for (part in parts) {
    if (st_is_empty(part))
      next
    if (nrow(st_coordinates(part)) < 2)
      next
    dense <- st_segmentize(part,dfMaxLength = step_m)
    c <- st_coordinates(dense)[, 1:2, drop = FALSE]
    if (nrow(c) < 2)
      next
    d <- sqrt((c[,1] - px)^2 +(c[,2] - py)^2)
    min_dist_m <- min(min_dist_m,min(d, na.rm = TRUE))
    if (min(d, na.rm = TRUE) >radius_m + hyst_m)
      next
    mid_x <-(c[-1,1] + c[-nrow(c),1]) / 2
    mid_y <-(c[-1,2] + c[-nrow(c),2]) / 2
    seg_len <- sqrt(diff(c[,1])^2 +diff(c[,2])^2)
    inside_seg <-sqrt((mid_x - px)^2 +(mid_y - py)^2) <= radius_m
    length_m <-length_m +sum(seg_len[inside_seg])
    state_in <- FALSE
    
    for(v in d){
      if(!state_in && v <= radius_m){
        entries <- entries + 1L
        state_in <- TRUE
      } else if(state_in &&v > (radius_m + hyst_m))
      {
        state_in <- FALSE
      }
    }
    
    #--------------------------------------------------
    # Optional timing metrics
    #--------------------------------------------------
    
    if(timed && !is.null(t_start) && !is.null(t_end)){
      inside_vertices <- d <= radius_m
      all_inside_times <- c(all_inside_times,which(inside_vertices))
    }
  }
  
  #------------------------------------------------------
  # Timed-flight metrics
  #------------------------------------------------------
  
  if(timed && !is.null(t_start) &&!is.null(t_end) && is.finite(min_dist_m)) 
  {
    total_track_s <- as.numeric(difftime(t_end,t_start,units = "secs"))
    total_length_m <- as.numeric(st_length(st_sfc(track, crs = 3005)))
    if(total_length_m > 0){
      frac_inside <-length_m / total_length_m
      exposure_time_s <-frac_inside *total_track_s
      activity_duration_s <-exposure_time_s
    }
  }
  
  list(
    # Steve metrics
    entries = entries,
    length_m = length_m,
    # Additional metrics
    min_dist_m = ifelse(is.finite(min_dist_m),min_dist_m,NA_real_),
    # Timed-only metrics
    exposure_time_s = exposure_time_s,
    activity_duration_s = activity_duration_s
  )
}



