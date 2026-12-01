# =============================================================================
# 04_temperature.R -- Monthly temperature anomalies per cluster
# Source set by TEMP_SOURCE in 00_config.R:
#   "terraclimate" (default): TerraClimate monthly tmax and tmin (~4 km,
#       Abatzoglou et al. 2018). Mean temperature = (tmax + tmin) / 2.
#       Downloaded automatically, no account needed. Only Ghana is requested
#       from the THREDDS subset service (two small files).
#   "era5": ERA5-Land monthly mean 2 m temperature (0.1 deg). Needs the file
#       data/climate/era5land_t2m_monthly.nc (CDS web form) or a CDS API key.
# Output: derived/temp_long.rds (cluster x month: tmean in degC, anomaly)
#         derived/era5_ltm.tif   (long-term mean temperature raster for maps;
#                                 file name kept for compatibility)
# -----------------------------------------------------------------------------
# MANUAL FALLBACK for TerraClimate (only if both automatic routes fail):
# open the subset page in a browser, e.g.
#   http://thredds.northwestknowledge.net:8080/thredds/ncss/agg_terraclimate_tmax_1958_CurrentYear_GLOBE.nc/dataset.html
# tick "tmax", bounding box north 11.25, west -3.4, east 1.3, south 4.6,
# time 1991-01-01 to 2023-12-31, output NetCDF; save as
# data/climate/terraclimate_tmax_ghana.nc. Repeat for "tmin".
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

yr0 <- TEMP_REF_YEARS[1]; yr1 <- as.integer(format(CLIM_END, "%Y"))
bb  <- GHANA_BBOX
dir.create(DIR_CLIM, recursive = TRUE, showWarnings = FALSE)

# ---- 1a. TerraClimate download ---------------------------------------------------
dl <- function(url, dest) {
  ok <- tryCatch({ download.file(url, dest, mode = "wb", quiet = TRUE); TRUE }, error = function(e) FALSE)
  ok && file.exists(dest) && file.size(dest) > 10000 &&
    !inherits(try(rast(dest), silent = TRUE), "try-error")
}
get_terraclimate <- function(var, dest) {
  if (file.exists(dest)) return(invisible(TRUE))
  q <- sprintf(paste0("?var=%s&north=%.2f&west=%.2f&east=%.2f&south=%.2f&disableProjSubset=on",
                      "&horizStride=1&time_start=%d-01-01T00:00:00Z&time_end=%d-12-31T00:00:00Z",
                      "&timeStride=1&accept=netcdf"), var, bb["ymax"], bb["xmin"], bb["xmax"], bb["ymin"], yr0, yr1)
  for (srv in TERRA_SERVERS) {                       # route 1: subset service (two mirrors)
    msg("TerraClimate", var, "via", sub("/thredds.*", "", srv))
    if (dl(paste0(sprintf(srv, var), q), dest)) return(invisible(TRUE))
  }
  msg("subset service unavailable; downloading yearly global files and cropping (slower)")
  e <- ext(bb[c("xmin", "xmax", "ymin", "ymax")]); parts <- list()
  for (y in yr0:yr1) {                                # route 2: yearly files, cropped
    tmp <- tempfile(fileext = ".nc")
    if (!dl(sprintf(TERRA_YEARLY, var, y), tmp)) stop("Could not download TerraClimate ", var, " ", y,
                                                     ". See the manual fallback at the top of this script.")
    r <- crop(rast(tmp), e); tt <- time(r)
    parts[[as.character(y)]] <- r; unlink(tmp); msg("  ", var, y)
  }
  r <- rast(parts)
  writeCDF(r, dest, varname = var, unit = "degC", overwrite = TRUE)
  invisible(TRUE)
}

# ---- 1b. Read monthly mean temperature (degC) as a raster stack with dates --------
read_temp <- function() {
  if (TEMP_SOURCE == "terraclimate") {
    for (v in names(TERRA_FILES)) get_terraclimate(v, TERRA_FILES[[v]])
    tx <- rast(TERRA_FILES[["tmax"]]); tn <- rast(TERRA_FILES[["tmin"]])
    if (nlyr(tx) != nlyr(tn)) stop("tmax and tmin have different numbers of months")
    tt <- time(tx)
    r <- (tx + tn) / 2
  } else if (TEMP_SOURCE == "era5") {
    if (!file.exists(ERA5_FILE)) {
      if (!TEST_MODE && requireNamespace("ecmwfr", quietly = TRUE) && nzchar(CDS_KEY)) {
        ecmwfr::wf_set_key(key = CDS_KEY)
        req <- list(dataset_short_name = "reanalysis-era5-land-monthly-means",
                    product_type = "monthly_averaged_reanalysis", variable = "2m_temperature",
                    year = as.character(yr0:yr1), month = sprintf("%02d", 1:12), time = "00:00",
                    area = unname(bb[c("ymax", "xmin", "ymin", "xmax")]), data_format = "netcdf",
                    download_format = "unarchived", target = basename(ERA5_FILE))
        ecmwfr::wf_request(req, path = dirname(ERA5_FILE))
      } else stop("ERA5 file not found: ", ERA5_FILE)
    }
    r <- rast(ERA5_FILE); tt <- time(r)
    if (global(r[[1]], "mean", na.rm = TRUE)[1, 1] > 200) r <- r - 273.15     # K -> degC
  } else stop("TEMP_SOURCE must be 'terraclimate' or 'era5'")
  if (is.null(tt) || all(is.na(tt))) {
    tt <- seq(as.Date(paste0(yr0, "-01-01")), by = "month", length.out = nlyr(r))
    warning("No time stamps in temperature file; assuming monthly layers from Jan ", yr0)
  }
  list(r = r, dates = as.Date(format(as.Date(tt), "%Y-%m-01")))
}
tm <- read_temp(); t_r <- tm$r; tt <- tm$dates
msg("temperature source:", TEMP_SOURCE, "|", nlyr(t_r), "months,", format(min(tt)), "to", format(max(tt)),
    "| resolution", paste(round(res(t_r), 3), collapse = " x "), "deg")
rng <- global(t_r[[1]], "range", na.rm = TRUE)
if (rng[1, 1] < 5 || rng[1, 2] > 45) warning("Unusual temperature range for Ghana: check units")

# ---- 2. Long-term mean raster (covariate for maps) -----------------------------------
ref <- which(as.integer(format(tt, "%Y")) >= TEMP_REF_YEARS[1] & as.integer(format(tt, "%Y")) <= TEMP_REF_YEARS[2])
writeRaster(mean(t_r[[ref]]), file.path(DIR_DER, "era5_ltm.tif"), overwrite = TRUE)

# ---- 3. Cluster series and anomalies --------------------------------------------------
buf_main <- readRDS(file.path(DIR_DER, "buffers_main.rds"))
m <- extract_layers(t_r, buf_main)
# coastal clusters can fall outside land pixels: use nearest pixel centroid value
miss <- which(rowSums(is.na(m)) == ncol(m))
if (length(miss)) {
  cen <- suppressWarnings(st_centroid(buf_main[miss, ]))
  cells <- as.data.frame(t_r[[1]], xy = TRUE, na.rm = TRUE)
  for (i in seq_along(miss)) {
    xy <- st_coordinates(cen[i, ]); j <- which.min((cells$x - xy[1])^2 + (cells$y - xy[2])^2)
    m[miss[i], ] <- as.numeric(extract(t_r, matrix(c(cells$x[j], cells$y[j]), ncol = 2)))
  }
  msg(length(miss), "clusters used the nearest land pixel")
}
temp_long <- data.frame(cluster_id = rep(buf_main$cluster_id, times = ncol(m)),
                        date = rep(tt, each = nrow(m)), t2m = as.vector(m)) |>
  mutate(cal_m = as.integer(format(date, "%m")), yr = as.integer(format(date, "%Y"))) |>
  group_by(cluster_id, cal_m) |>
  mutate(t_anom = t2m - mean(t2m[yr >= TEMP_REF_YEARS[1] & yr <= TEMP_REF_YEARS[2]], na.rm = TRUE)) |>
  ungroup() |> select(cluster_id, date, t2m, t_anom)

saveRDS(temp_long, file.path(DIR_DER, "temp_long.rds"))
write.csv(temp_long |> summarise(mean_t = mean(t2m, na.rm = TRUE), sd_anom = sd(t_anom, na.rm = TRUE),
                                 missing = sum(is.na(t2m))),
          file.path(DIR_QC, "temperature_check.csv"), row.names = FALSE)
msg("temperature saved:", n_distinct(temp_long$cluster_id), "clusters,", n_distinct(temp_long$date), "months")
