# The purpose of this script is to take detailed polygons of coastlines and save them into more manageable files for each country.
# This script outputs 4 files per ISO3 code:
#   - A detailed polygon of the land in `iso3_polys_detailed`
#   - A polygon of the area up to 0.75 degrees from the coast in `iso3_polys_coastal_0.75deg`
#   - A polygon of the area up to 50km from the coast in `iso3_polys_coastal_50km`
#   - A less-detailed polygon of the land, suitable for plotting, in `iso3_polys_plotting`

library(tidyverse)
library(sf)
library(here)
library(qs2)

bigdata_path <- if (str_detect(here(), "mnt/rdsi")) {"/mnt/rdsi/raw_data"} else {"D:/raw_data"}

# This is a manually-curated list of country information designed to give nice bounding boxes for plotting
here("src/country_bboxes.R") %>% source()

c(
  file.path(bigdata_path, "openstreetmaps_land_polygons/iso3_polys_detailed"),
  file.path(bigdata_path, "openstreetmaps_land_polygons/iso3_polys_coastal_0.75deg"),
  file.path(bigdata_path, "openstreetmaps_land_polygons/iso3_polys_coastal_50km"),
  file.path(bigdata_path, "openstreetmaps_land_polygons/iso3_polys_plotting")
) %>% 
  walk(., dir.create, showWarnings = F)

# These are the mariculture-producting countries that were used in this analysis - not all coastal countries are represented here
land_isos <- data.frame(iso = c(
  "ALB", "ARE", "ARG", "AUS", "BGD", "BHR", "BLZ", "BRA", "BRN", "CAN", "CHL", "CHN", "COL", "CPV", "CRI", "CUB", "CYP", "DNK", "DOM", "DZA", "ECU", "EGY", "ESP", "EST", "FIN", "FJI", "FRA", "FRO", "GBR", "GEO", "GHA", "GLP", "GRC", "GTM", "GUM", "GUY", "HKG", "HND", "HRV", "IDN", "IND", "IRL", "IRN", "ISL", "ISR", "ITA", "JPN", "KEN", "KHM", "KIR", "KNA", "KOR", "KWT", "LBN", "LKA", "MAR", "MDG", "MDV", "MEX", "MLT", "MMR", "MNE", "MNP", "MOZ", "MTQ", "MUS", "MYS", "MYT", "NCL", "NGA", "NIC", "NOR", "NRU", "NZL", "OMN", "PAK", "PAN", "PER", "PHL", "PLW", "PNG", "PRK", "PRT", "PSE", "PYF", "QAT", "REU", "RUS", "SAU", "SEN", "SGP", "SLB", "SLV", "SUR", "SWE", "SYC", "THA", "TLS", "TUN", "TUR", "TUV", "TWN", "TZA", "USA", "VEN", "VNM", "VUT", "WSM", "ZAF"
)) %>% 
  mutate(
    detailed_land_file = file.path(bigdata_path, "openstreetmaps_land_polygons/iso3_polys_detailed", paste0(iso, ".qs")),
    coastal_file_deg   = file.path(bigdata_path, "openstreetmaps_land_polygons/iso3_polys_coastal_0.75deg", paste0(iso, ".qs")),
    coastal_file_km    = file.path(bigdata_path, "openstreetmaps_land_polygons/iso3_polys_coastal_50km", paste0(iso, ".qs")),
    plot_land_files    = file.path(bigdata_path, "openstreetmaps_land_polygons/iso3_polys_plotting", paste0(iso, ".qs"))
  ) %>% 
  group_by(iso) %>% 
  group_split()

# Functions for getting the polygons ---------------------------------------------------------------------------------------
# All these functions assume that s2 spherical geometry is already turned off.

# Buffer around the land polygons (in degrees, since s2 is off), read from the files saved above. 
make_coast_deg <- function(this_land, dist_m, tol) {
  land <- this_land |>
    st_geometry() |>
    st_collection_extract("POLYGON") %>% 
    st_cast("POLYGON")                       # one geometry per landmass/island

  # per-polygon bbox: xmin, ymin, xmax, ymax
  bbs   <- t(vapply(land, \(p) as.numeric(st_bbox(p)), numeric(4)))
  diag  <- sqrt((bbs[, 3] - bbs[, 1])^2 + (bbs[, 4] - bbs[, 2])^2)
  small <- diag < tol

  # big polygons: simplify as before
  big <- st_simplify(land[!small], dTolerance = tol, preserveTopology = TRUE)

  # small islands: bbox centre, snapped to the tolerance grid, deduplicated
  pieces <- big
  if (any(small)) {
    ctr <- cbind((bbs[small, 1] + bbs[small, 3]) / 2,
                 (bbs[small, 2] + bbs[small, 4]) / 2)
    ctr <- unique(round(ctr / tol) * tol)
    pts <- st_cast(st_sfc(st_multipoint(ctr), crs = st_crs(land)), "POINT")
    pieces <- c(big, pts)
  }
  rm(land, big); gc()

  pieces |>
    st_buffer(dist, nQuadSegs = 5) |>        # many small, independent buffers
    st_union() |>                            # STRtree-based cascaded union
    st_make_valid()
}

# After st_transform() back to 4326, put longitudes in [lon0-180, lon0+180] so nothing jumps across the antimeridian, then split at ±180 and shift back.
unwrap_lon <- function(x, lon0) {
  fix <- function(m) { m[, 1] <- lon0 + ((m[, 1] - lon0 + 180) %% 360) - 180; m }
  x <- st_sfc(
    lapply(x, \(g) structure(rapply(unclass(g), fix, how = "replace"), class = class(g))),
    crs = 4326
  )
  bb <- st_bbox(x)
  if (bb[["xmin"]] >= -180 && bb[["xmax"]] <= 180) return(x)

  parts <- lapply(c(-360, 0, 360), \(dx) {
    win <- st_as_sfc(st_bbox(c(xmin = -180 + dx, ymin = -90, xmax = 180 + dx, ymax = 90), crs = st_crs(4326)))
    p <- suppressMessages(st_intersection(x, win))
    p <- p[!st_is_empty(p)]
    if (length(p) == 0) return(NULL)
    st_set_crs(p - c(dx, 0), 4326)
  })
  do.call(c, Filter(Negate(is.null), parts))
}

# Buffer 50 km around the land polygons. A fixed buffer in degrees is a different ground distance at every latitude (1 deg longitude ~ 111 km * cos(lat)), so instead project each country to a local azimuthal equidistant CRS centred on it, buffer in metres, then transform back to lon/lat.
make_coast_m <- function(this_land, dist_m, tol_m, cell_deg = 5, nQuadSegs = 5) {
  land <- this_land |>
    st_geometry() |>
    st_collection_extract("POLYGON") %>% 
    st_cast("POLYGON") |>
    st_simplify(dTolerance = tol_m / 111320, preserveTopology = TRUE)     # pre-thin before cutting

  # Cut into grid cells 
  bb   <- st_bbox(land)
  grid <- st_make_grid(land, cellsize = cell_deg, offset = floor(bb[c("xmin", "ymin")] / cell_deg) * cell_deg)
  land <- suppressWarnings(suppressMessages(
    st_intersection(st_sf(geometry = land), st_sf(cell = seq_along(grid), geometry = grid))
  ))
  land <- land[st_dimension(land) == 2 & !st_is_empty(land), ]
  land <- suppressWarnings(st_collection_extract(land, "POLYGON"))

  # Buffer each cell in its own local projection
  cell_bufs <- lapply(split(st_geometry(land), land$cell), function(g) {
    i    <- as.integer(attr(g, "cell_id"))  # placeholder, set below
    g
  })
  cell_ids <- as.integer(names(cell_bufs))

  cell_bufs <- Map(function(g, i) {
    cb   <- st_bbox(grid[i])
    lon0 <- (cb[["xmin"]] + cb[["xmax"]]) / 2
    lat0 <- (cb[["ymin"]] + cb[["ymax"]]) / 2
    crs_loc <- st_crs(sprintf("+proj=aeqd +lat_0=%.6f +lon_0=%.6f +datum=WGS84 +units=m",
                              lat0, lon0))

    g <- g |> st_transform(crs_loc) |> st_cast("MULTIPOLYGON") |> st_cast("POLYGON")

    # small islands -> snapped points (in metres now)
    bbs   <- t(vapply(g, \(p) as.numeric(st_bbox(p)), numeric(4)))
    diag  <- sqrt((bbs[, 3] - bbs[, 1])^2 + (bbs[, 4] - bbs[, 2])^2)
    small <- diag < tol_m

    pieces <- st_simplify(g[!small], dTolerance = tol_m, preserveTopology = TRUE)
    if (any(small)) {
      ctr <- cbind((bbs[small, 1, drop = FALSE] + bbs[small, 3, drop = FALSE]) / 2,
                   (bbs[small, 2, drop = FALSE] + bbs[small, 4, drop = FALSE]) / 2)
      ctr <- unique(round(ctr / tol_m) * tol_m)
      pts <- st_cast(st_sfc(st_multipoint(ctr), crs = crs_loc), "POINT")
      pieces <- c(pieces, pts)
    }

    pieces |>
      st_buffer(dist_m, nQuadSegs = nQuadSegs) |>
      st_union() |>
      st_transform(4326) |>
      unwrap_lon(lon0)
  }, cell_bufs, cell_ids)

  rm(land); gc()

  do.call(c, cell_bufs) |>
    st_union() |>
    st_make_valid()
}

# The detailed polygons have far more vertices than is reasonable to view on a regular plot. Simplify to about one pixel (6.5 in wide at 300 dpi ~ 2000 px across the country's bbox), then validate the much smaller result so the output scripts can shift/split it without doing that themselves.
make_plot_land <- function(this_iso, this_land, px_across = 2000) {
  
  tol <- diff(bbox_lims(this_iso$iso)$xlim) / px_across

  land <- this_land |>
    st_geometry() |>
    st_collection_extract("POLYGON") |>
    st_cast("POLYGON")

  # Drop islands smaller than a pixel outright, they would simplify to slivers
  bbs  <- t(vapply(land, \(p) as.numeric(st_bbox(p)), numeric(4)))
  diag <- sqrt((bbs[, 3] - bbs[, 1])^2 + (bbs[, 4] - bbs[, 2])^2)
  land <- land[diag >= tol]

  land |>
    st_simplify(dTolerance = tol, preserveTopology = TRUE) |>
    st_union() |>
    st_make_valid()
}

# Loop through the countries -----------------------------------------------------------------------------------------------
# this_iso <- land_isos[[1]]
walk(
  land_isos,
  function(this_iso) {
    sf_use_s2(FALSE)

    # Get bbox data from manual list
    this_bbox <- bbox_lims(this_iso$iso)
    this_bbox <- st_bbox(c(
      xmin = this_bbox[['xlim']][1], xmax = this_bbox[['xlim']][2], 
      ymin = this_bbox[['ylim']][1], ymax = this_bbox[['ylim']][2]
    ), crs = st_crs(4326))

    # Read polygon and crop to bbox for each iso
    this_land <- st_read(
      file.path(bigdata_path, "openstreetmaps_land_polygons/land-polygons-split-4326/land_polygons.shp"),
      wkt_filter = st_as_text(st_as_sfc(this_bbox)),
      quiet = T
    )
    this_land <- st_crop(this_land, this_bbox)
    this_land <- st_union(this_land)          # merge the tiles the file is split into

    # Check it looks ok
    # ggplot() + geom_sf(data = this_land) + do.call(coord_sf, bbox_lims(this_iso$iso))

    # Save the detailed file
    qs_save(this_land, this_iso$detailed_land_file)

    # Buffer around the land polygons (in degrees, since s2 is off)
    dist <- 0.75
    tol  <- dist / 10

    # Save the coastal zone polygon (0.75 degrees)
    this_coast_deg <- make_coast_deg(this_land, dist = 0.75, tol = 0.75/10)    
    qs_save(this_coast_deg, this_iso$coastal_file_deg)

    # Save the coastal zone polygon (50km)
    this_coast_m   <- make_coast_m(this_land, dist_m = 50000, tol_m = 50000/10)    
    qs_save(this_coast_m, this_iso$coastal_file_km)

    # Save the simplified polygon for plotting
    this_land_plotting <- make_plot_land(this_iso, this_land, px_across = 2000)
    qs_save(this_land_plotting, this_iso$plot_land_files)

    # Check what the polygons look like
    # ggplot() + 
    #   geom_sf(data = this_coast_deg, fill = "blue", alpha = 0.5) + 
    #   geom_sf(data = this_coast_m, fill = "red", alpha = 0.25) + 
    #   geom_sf(data = this_land_plotting) +
    #   do.call(coord_sf, bbox_lims(this_iso$iso))
    
    sf_use_s2(TRUE)
  },
  .progress = T
)
