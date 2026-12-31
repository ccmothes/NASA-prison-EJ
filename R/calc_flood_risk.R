#' Calculate Flood Risk
#' 
#' Calculates flood sensitivity using current FEMA flood zone maps. Returns total area and % cover of
#' high risk flood zones (those with A or V categories) within a given polygon + buffer. This indicates
#' a 1% annual chance of flooding.
#' 
#' Pulls from FEMA's National Flood Hazard Layer (NFHL) REST service at:
#' https://hazards.fema.gov/arcgis/rest/services/public/NFHL/MapServer (layer 28, Flood Hazard Zones)
#' 
#' Each facility takes two steps. The first lists every zone that touches the buffer (no shapes), which
#' shows whether FEMA has mapped the area. The second downloads shapes for the high risk zones only.
#' Downloading every zone fails for many facilities because low risk (X) zones can be too large for the
#' FEMA server to return.
#' 
#' @param sf_obj    sf object with polygons of interest
#' @param dist      Distance (in meters) of buffer. Default 1000m.
#' @param id_column A string specifying the name of the unique facility identifier column
#'                  (e.g., "FACILITYID" for prisons, "object_id" for ICE detention facilities).
#'                  Default is "FACILITYID".
#' @param save      Logical, whether to save output
#' @param out_path  Character, directory path for saving files
#' @param verbose   Logical, whether to show progress messages
#' 
#' @return tibble with facility ID and flood risk values. Returns 0 when FEMA has assessed the area and
#' there are no high risk flood zones in the buffer. Returns 'NA' when:
#'   - the area is not in FEMA's digital flood map (no zones returned)
#'   - every zone is undetermined (Zone D), not included in the study, or open water
#'   - the FEMA request failed or was incomplete (IDs are listed at the end when verbose = TRUE)
#' 
calc_flood_risk <-
  function(sf_obj,
           dist = 1000,
           id_column = "FACILITYID",
           save = FALSE,
           out_path = NULL,
           verbose = TRUE) {
    
    # Input validation
    stopifnot(
      "sf_obj must be an sf object" = inherits(sf_obj, "sf"),
      "save is TRUE but out_path not provided" = !save || !is.null(out_path)
    )
    
    # buffer polygons to specified distance
    sf_obj <- sf_obj %>% 
      st_buffer(dist = dist)
    
    # match CRS to that of FEMA flood layer
    if (st_crs(sf_obj) != st_crs(4269)) {
      sf_obj <- st_transform(sf_obj, crs = 4269)
    }
    
    # Start timing
    start_time <- Sys.time()
    
    # Create progress bar
    if (verbose) {
      pb <- progress::progress_bar$new(
        format = "Processing flood risk [:bar] :percent (:current/:total) ETA: :eta",
        total = nrow(sf_obj),
        clear = FALSE,
        width = 80
      )
    }
    
    # zones where FEMA has not determined flood risk
    undetermined_zones <- c("D", "AREA NOT INCLUDED", "OPEN WATER", NA)
    
    # track why values are NA
    statuses <- character(nrow(sf_obj))
    
    # for each polygon....
    final_results <- map_dfr(seq_len(nrow(sf_obj)), function(i) {
      if (verbose) pb$tick()
      
      boundary <- sf_obj[i, ]
      facility_id <- boundary[[id_column]]
      
      # NA unless FEMA data shows otherwise
      area_m2 <- NA_real_
      percent <- NA_real_
      
      status <- tryCatch(
        {
          ## list all zones touching the buffer
          zones <- nfhl_list_zones(boundary)
          
          if (all(zones$FLD_ZONE %in% undetermined_zones)) {
            if (nrow(zones) == 0) "unmapped" else "undetermined"
          } else {
            ## high risk zones are those that start with A or V (1% annual chance of flooding). Uses
            ## the zone name since FEMA's own high risk flag (SFHA_TF) is wrong or blank in some counties
            high_risk <- zones %>%
              filter(str_detect(FLD_ZONE, "^(A|V)") & !FLD_ZONE %in% undetermined_zones)
            
            # equal area projection centered on the facility (large FEMA shapes often have small geometry
            # errors that can only be repaired in projected coordinates)
            bb <- st_bbox(boundary)
            local_crs <- st_crs(paste0(
              "+proj=laea +lat_0=", mean(bb[c("ymin", "ymax")]),
              " +lon_0=", mean(bb[c("xmin", "xmax")]),
              " +datum=NAD83 +units=m"
            ))
            boundary <- st_make_valid(st_transform(st_geometry(boundary), local_crs))
            
            flood_m2 <- 0
            
            if (nrow(high_risk) > 0) {
              floodRisk <- nfhl_get_shapes(high_risk$OBJECTID) %>%
                st_geometry() %>%
                st_transform(local_crs) %>%
                st_make_valid()
              
              # get overlapping areas
              floodArea <- st_intersection(floodRisk, boundary)
              flood_m2 <- sum(as.numeric(st_area(floodArea)))
            }
            
            boundary_m2 <- as.numeric(st_area(boundary))
            
            # assign together so an error above leaves both as NA
            percent <- flood_m2 / boundary_m2 * 100
            area_m2 <- flood_m2
            "assessed"
          }
        },
        error = function(e) {
          if (verbose) {
            message("\nWarning: Unable to get flood data for ", facility_id, ": ", conditionMessage(e))
          }
          "failed"
        }
      )
      
      statuses[i] <<- status
      
      df <- tibble(
        !!sym(id_column) := facility_id,
        flood_risk_area_m2 = area_m2,
        flood_risk_percent = percent
      )
      
      return(df)
    })
    
    # Save results
    if (save) {
      if (!dir.exists(out_path))
        dir.create(out_path, recursive = TRUE)
      
      filename <- file.path(out_path, paste0("flood_risk_", Sys.Date(), ".csv"))
      write_csv(final_results, filename)
      
      if (verbose) {
        message("Results saved to: ", filename)
      }
    }
    
    # Print timing
    if (verbose) {
      end_time <- Sys.time()
      total_time <- end_time - start_time
      message(
        "\nFlood risk processing completed in ",
        round(total_time, 2),
        " ",
        attr(total_time, "units")
      )
      message(
        "Assessed: ", sum(statuses == "assessed"),
        " | NA, not in FEMA's digital map: ", sum(statuses == "unmapped"),
        " | NA, undetermined risk: ", sum(statuses == "undetermined"),
        " | NA, request failed: ", sum(statuses == "failed")
      )
      if (any(statuses == "failed")) {
        message(
          "Rerun these facilities, their requests failed: ",
          paste(sf_obj[[id_column]][statuses == "failed"], collapse = ", ")
        )
      }
    }
    
    return(final_results)
  }


# Helper functions for the FEMA NFHL service -----------------------------------

#' Send a query to the NFHL Flood Hazard Zones layer
#' 
#' The service can report an error inside a response that otherwise looks successful, so the content is
#' checked too. Throws an error if every try fails.
#' 
#' @param params  named list of query parameters
#' @param tries   number of times to try the request
#' 
#' @return response body as text
#' 
nfhl_query <- function(params, tries = 3) {
  url <- "https://hazards.fema.gov/arcgis/rest/services/public/NFHL/MapServer/28/query"
  problem <- NULL
  
  for (k in seq_len(tries)) {
    if (k > 1) Sys.sleep(2 ^ k)
    
    body <- tryCatch(
      {
        # POST since buffer polygons are too long for a URL
        response <- httr::POST(url, body = params, encode = "form", httr::timeout(120))
        text <- httr::content(response, as = "text", encoding = "UTF-8")
        
        if (httr::status_code(response) != 200) {
          stop("FEMA returned HTTP status ", httr::status_code(response))
        }
        if (!str_detect(text, '"features"\\s*:')) {
          stop("FEMA returned an error: ", str_sub(text, 1, 200))
        }
        text
      },
      error = function(e) {
        problem <<- conditionMessage(e)
        NULL
      }
    )
    
    if (!is.null(body)) return(body)
  }
  
  stop(problem)
}


#' List all flood zones that touch a polygon, without their shapes
#' 
#' The service returns a limited number of records at a time, so this keeps requesting records after
#' the last ID received until the service reports there are no more. (Paging by record count repeats
#' records, because the service applies its limit before it trims results to the polygon.)
#' 
#' @param boundary  sf object with one polygon, in EPSG:4269
#' 
#' @return tibble with OBJECTID and FLD_ZONE. Has zero rows if the area is not in the digital map.
#' 
nfhl_list_zones <- function(boundary) {
  # convert to Esri rings, which need outer rings clockwise and holes counterclockwise
  polygons <- st_cast(st_geometry(boundary), "MULTIPOLYGON")[[1]]
  rings <- list()
  for (polygon in polygons) {
    for (r in seq_along(polygon)) {
      ring <- unname(polygon[[r]][, 1:2])
      n <- nrow(ring)
      # shift to start at zero to keep precision
      x <- ring[, 1] - ring[1, 1]
      y <- ring[, 2] - ring[1, 2]
      clockwise <- sum(x[-n] * y[-1] - x[-1] * y[-n]) < 0
      if (clockwise != (r == 1)) ring <- ring[n:1, ]
      rings <- c(rings, list(ring))
    }
  }
  if (length(rings) == 0) stop("facility has no geometry")
  
  geometry <- jsonlite::toJSON(
    list(rings = rings, spatialReference = list(wkid = jsonlite::unbox(4269))),
    digits = 8
  )
  
  zones <- tibble(OBJECTID = numeric(), FLD_ZONE = character())
  last_id <- -1
  
  repeat {
    page <- nfhl_query(list(
      geometry = as.character(geometry),
      geometryType = "esriGeometryPolygon",
      inSR = 4269,
      spatialRel = "esriSpatialRelIntersects",
      where = paste("OBJECTID >", format(last_id, scientific = FALSE)),
      outFields = "OBJECTID,FLD_ZONE",
      returnGeometry = "false",
      orderByFields = "OBJECTID",
      f = "json"
    )) %>%
      jsonlite::fromJSON()
    
    if (length(page$features) > 0) {
      zones <- bind_rows(zones, as_tibble(page$features$attributes[c("OBJECTID", "FLD_ZONE")]))
      last_id <- max(zones$OBJECTID)
    }
    
    if (!isTRUE(page$exceededTransferLimit)) break
    if (length(page$features) == 0) stop("FEMA zone list was incomplete")
  }
  
  if (anyDuplicated(zones$OBJECTID) > 0) stop("FEMA zone list had repeated records")
  
  return(zones)
}


#' Download flood zone shapes by ID
#' 
#' Requests a few shapes at a time. If a request fails it is split in half, since large shapes can be
#' too much for the FEMA server to return together. Throws an error if any shape is missing.
#' 
#' @param ids  OBJECTID values to download
#' 
#' @return sf object with one row per ID
#' 
nfhl_get_shapes <- function(ids) {
  if (length(ids) > 20) {
    groups <- split(ids, ceiling(seq_along(ids) / 20))
    return(bind_rows(lapply(groups, nfhl_get_shapes)))
  }
  
  shapes <- tryCatch(
    {
      text <- nfhl_query(
        list(
          objectIds = paste(format(ids, scientific = FALSE, trim = TRUE), collapse = ","),
          outFields = "OBJECTID,FLD_ZONE",
          returnGeometry = "true",
          # 6 decimal degrees is about 0.1 m. Full precision makes some shapes too large to return
          geometryPrecision = 6,
          f = "geoJSON"
        ),
        # only retry once it can't be split any further
        tries = if (length(ids) > 1) 1 else 3
      )
      
      file <- tempfile(fileext = ".geojson")
      on.exit(unlink(file), add = TRUE)
      writeLines(text, file, useBytes = TRUE)
      
      # remove GDAL's size limit for a single shape, some zones go over it
      old_limit <- Sys.getenv("OGR_GEOJSON_MAX_OBJ_SIZE", unset = NA)
      Sys.setenv(OGR_GEOJSON_MAX_OBJ_SIZE = "0")
      on.exit(
        if (is.na(old_limit)) Sys.unsetenv("OGR_GEOJSON_MAX_OBJ_SIZE")
        else Sys.setenv(OGR_GEOJSON_MAX_OBJ_SIZE = old_limit),
        add = TRUE
      )
      
      shapes <- sf::read_sf(file)
      if (!setequal(shapes$OBJECTID, ids)) stop("FEMA did not return every flood zone shape")
      shapes[, c("OBJECTID", "FLD_ZONE")]
    },
    error = function(e) {
      if (length(ids) == 1) stop(e)
      NULL
    }
  )
  
  if (is.null(shapes)) {
    half <- seq_len(length(ids) %/% 2)
    shapes <- bind_rows(nfhl_get_shapes(ids[half]), nfhl_get_shapes(ids[-half]))
  }
  
  return(shapes)
}
