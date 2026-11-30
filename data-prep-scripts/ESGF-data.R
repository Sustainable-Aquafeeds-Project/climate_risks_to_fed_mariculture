# Extracting Earth System Grid Federation data and bias correcting it using NASA MUR data

library(tidyverse)
library(terra)
library(ncdf4)
library(sf)
library(here)

bigdata_path <- if (str_detect(here(), "mnt/rdsi")) {"/mnt/rdsi/raw_data"} else {"D:/raw_data"}

# Extracting data -----------------------------------------------------------------------------------------------------
# Takes raw NC files from Earth Consortium and saves one raster per date. 
# Rasters can be gapfilled to compensate for the gaps reated by comforming the curvilinear grid to a flat raster. This will produce some "land" cells which have SST values, but as long as you don't try to extract an SST value from a location on land it'll be fine.
# This process takes 10-12 minutes per file and there are 85 files (2015-2099), so ~14 hours in total.
ncs_list <- file.path(bigdata_path, "ESGF/EC-Earth3P-HR/raw_ncs") %>% 
  list.files(full.names = T, recursive = T, pattern = "tos_Oday_EC-Earth3P-HR_highres-future_r3i1p2f1_gn_") %>% 
  sort()

overwrite <- F

# Inspect the files
# highres_nc <- nc_open(ncs_list[1])
# highres_nc
# nc_close(highres_nc)

walk(
  ncs_list,
  function(nc_file) {
    highres_nc <- nc_open(nc_file)

    # Get times
    time_raw  <- ncvar_get(highres_nc, "time")
    time_units <- ncatt_get(highres_nc, "time", "units")$value
    # "days since 1900-01-01 00:00:00"
    origin <- as_datetime(sub("days since ", "", time_units))
    dates  <- as_date(origin + duration(time_raw, "days"))

    tif_nms <- file.path(bigdata_path, "ESGF/EC-Earth3P-HR/extracted_rasts", paste0("tos_Oday_EC-Earth3P-HR_highres-future_r3i1p2f1_gn_", dates, ".tif"))
    lyrs_todo <- if (overwrite) {
      seq_along(tif_nms)
    } else {
      which(!file.exists(tif_nms))
    }

    if (length(lyrs_todo) > 0) {
      lon  <- ncvar_get(highres_nc, "longitude")   # [1442, 1050]
      lat  <- ncvar_get(highres_nc, "latitude")
      # all_tos <- ncvar_get(highres_nc, "tos")
      # nc_close(highres_nc)

      template <- rast(resolution = 0.25, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "EPSG:4326")

      walk(
        lyrs_todo,
        function(lyr) { 
          df <- data.frame(
            lon = as.vector(lon),
            lat = as.vector(lat),
            tos = as.vector(ncvar_get(highres_nc, "tos", start = c(1,1,lyr), count = c(-1,-1,1)))
          )
          df$lon <- ifelse(df$lon > 180, df$lon - 360, df$lon)
          pts <- vect(df, geom = c("lon", "lat"), crs = "EPSG:4326")
          r <- rasterize(pts, template, field = "tos", fun = "mean")
          names(r) <- dates[lyr]
          # plot(r)

          # Gapfill the raster - note that this will give some (coastal) land cells SST values!
          # gfr <- focal(
          #   r, 
          #   w = matrix(c(0,1,0,1,-4,1,0,1,0), nrow=3), 
          #   fun = "mean", 
          #   na.policy = "only", 
          #   na.rm = T
          # )
          # plot(gfr)

          writeRaster(gfr, tif_nms[lyr], overwrite = T)
        },
        .progress = T
      )

      nc_close(highres_nc)

    }
  },
  .progress = T
)

# Mean year 2015-2024 -------------------------------------------------------------------------------------------------
files <- file.path(bigdata_path, "ESGF/EC-Earth3P-HR/extracted_rasts") %>% 
  list.files(full.names = TRUE, recursive = T) %>% 
  sort() %>% 
  str_subset(paste0(2015:2024, collapse = "|"))

files_by_doy <- tibble(filenames = files) %>%
  mutate(
    date = str_extract(filenames, "\\d{4}-\\d{2}-\\d{2}") %>% as.Date(),
    doy = yday(date) %>% as.integer(),
    month_day = format(date, "%m-%d"),
    leap_year = leap_year(date)
  ) %>%
  mutate(
    # For leap years, Feb 29 gets converted to Feb 28
    month_day = if_else(month_day == "02-29", "02-28", month_day),
    doy_adjusted = case_when(
      leap_year & doy >= 60 ~ doy-1,
      T ~ doy
    ) %>% as.integer()
  ) %>%
  group_by(doy_adjusted, month_day) %>%
  summarise(
    filenamess = list(filenames),
    .groups = "drop"
  ) %>%
  arrange(doy_adjusted)

destpath <- file.path(bigdata_path, "ESGF/EC-Earth3P-HR/meanyear_uncorrected_2015_2024")
dir.create(destpath, showWarnings = F)

# Loop through each DOY and create average (gapfilled?) SST raster
for (i in seq_len(nrow(files_by_doy))) {
  current_doy <- files_by_doy$doy_adjusted[i]
  current_date <- files_by_doy$month_day[i]
  current_files <- files_by_doy$filenamess[[i]]
  
  cat("\nProcessing DOY", current_doy, "(", current_date, ") - ", length(current_files), "files\n")
  
  raster_stack <- rast(current_files)
  mean_raster <- app(raster_stack, "mean", na.rm = T)

  # # Gapfill raster - WARNING: will give some land cells SST!
  # mean_gf_raster <- focal(
  #   mean_raster, 
  #   w = matrix(c(0,1,0,1,-4,1,0,1,0), nrow=3), 
  #   fun = "mean", 
  #   na.policy = "only", 
  #   na.rm = T
  # )

  writeRaster(
    mean_raster, 
    file.path(destpath, paste0("tos_Oday_EC-Earth3P-HR_highres-future_r3i1p2f1_gn_meanyear_2015_2024_", current_date, ".tif")),
    datatype = "FLT4S",
    gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2", "ZLEVEL=3"), # compression for space
    overwrite = TRUE
  )
}
