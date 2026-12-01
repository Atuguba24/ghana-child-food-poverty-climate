# =============================================================================
# 04_era5_temperature.R -- ERA5-Land monthly 2 m temperature anomalies per cluster
# Output: derived/temp_long.rds (cluster x month: t2m in degC, anomaly)
#         derived/era5_ltm.tif   (1991-2020 mean temperature, for maps)
# -----------------------------------------------------------------------------
# DOWNLOAD (once). Option A, in R with ecmwfr (needs a free CDS account; put
# your personal access token in .Renviron as CDS_API_KEY=xxxx):
#   ecmwfr::wf_set_key(key = Sys.getenv("CDS_API_KEY"))
#   req <- list(dataset_short_name = "reanalysis-era5-land-monthly-means",
#     product_type = "monthly_averaged_reanalysis", variable = "2m_temperature",
#     year = as.character(1991:2023), month = sprintf("%02d", 1:12), time = "00:00",
#     area = c(11.25, -3.4, 4.6, 1.3), data_format = "netcdf",
#     download_format = "unarchived", target = basename(ERA5_FILE))
#   ecmwfr::wf_request(req, path = dirname(ERA5_FILE))
# Option B: download the same selection from the CDS web form and save it as
# data/climate/era5land_t2m_monthly.nc
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

if (!file.exists(ERA5_FILE)) {
  if (!TEST_MODE && requireNamespace("ecmwfr", quietly = TRUE) && nzchar(CDS_KEY)) {
    ecmwfr::wf_set_key(key = CDS_KEY)
    req <- list(dataset_short_name = "reanalysis-era5-land-monthly-means",
                product_type = "monthly_averaged_reanalysis", variable = "2m_temperature",
                year = as.character(1991:2023), month = sprintf("%02d", 1:12), time = "00:00",
                area = unname(GHANA_BBOX[c("ymax", "xmin", "ymin", "xmax")]), data_format = "netcdf",
                download_format = "unarchived", target = basename(ERA5_FILE))
    ecmwfr::wf_request(req, path = dirname(ERA5_FILE))
  } else stop("ERA5 file not found: ", ERA5_FILE, " (see download notes at top of script)")
}

t2m <- rast(ERA5_FILE)
tt  <- time(t2m)
if (is.null(tt) || all(is.na(tt))) {
  tt <- seq(as.Date("1991-01-01"), by = "month", length.out = nlyr(t2m))
  warning("No time stamps in ERA5 file; assuming monthly layers from Jan 1991")
}
tt <- as.Date(format(as.Date(tt), "%Y-%m-01"))
if (global(t2m[[1]], "mean", na.rm = TRUE)[1, 1] > 200) t2m <- t2m - 273.15   # Kelvin -> degC

ref <- which(as.integer(format(tt, "%Y")) >= TEMP_REF_YEARS[1] & as.integer(format(tt, "%Y")) <= TEMP_REF_YEARS[2])
writeRaster(mean(t2m[[ref]]), file.path(DIR_DER, "era5_ltm.tif"), overwrite = TRUE)

buf_main <- readRDS(file.path(DIR_DER, "buffers_main.rds"))
tm <- extract_layers(t2m, buf_main)
temp_long <- data.frame(cluster_id = rep(buf_main$cluster_id, times = ncol(tm)),
                        date = rep(tt, each = nrow(tm)), t2m = as.vector(tm)) |>
  mutate(cal_m = as.integer(format(date, "%m")), yr = as.integer(format(date, "%Y"))) |>
  group_by(cluster_id, cal_m) |>
  mutate(t_anom = t2m - mean(t2m[yr >= TEMP_REF_YEARS[1] & yr <= TEMP_REF_YEARS[2]], na.rm = TRUE)) |>
  ungroup() |> select(cluster_id, date, t2m, t_anom)

saveRDS(temp_long, file.path(DIR_DER, "temp_long.rds"))
msg("temperature saved:", n_distinct(temp_long$cluster_id), "clusters,", n_distinct(temp_long$date), "months")
