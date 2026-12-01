# =============================================================================
# 03_chirps_spi.R -- Download CHIRPS monthly rainfall, compute SPI per cluster
# Output: derived/spi_long.rds  (cluster x month: rain, spi3, spi6, spi12 for
#         main buffers and spi6 for 10 km rural buffers)
#         derived/chirps_ltm.tif (1981-2010 mean annual rainfall, for maps)
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

months <- seq(CLIM_START, CLIM_END, by = "month")
dir_ch <- file.path(DIR_CLIM, "chirps")
dir.create(dir_ch, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Download (real data only; ~1-2 GB, done once) -----------------------------
# Files: chirps-v2.0.YYYY.MM.tif(.gz) from the CHIRPS Africa monthly archive.
# Each file is cropped to Ghana right after download to keep the folder small.
fname <- function(d) sprintf("chirps-v2.0.%s.%s.tif", format(d, "%Y"), format(d, "%m"))
try_dl <- function(url, dest) {
  res <- tryCatch(download.file(url, dest, mode = "wb", quiet = TRUE),
                  error = function(e) conditionMessage(e), warning = function(w) conditionMessage(w))
  if (identical(res, 0L) && file.exists(dest) && file.size(dest) > 1000) return("ok")
  if (is.character(res)) res else paste("download status", res)
}
options(timeout = max(600, getOption("timeout")))        # allow 10 minutes per request
ghana_ext <- ext(GHANA_BBOX[c("xmin", "xmax", "ymin", "ymax")])

# Route A (default): NOAA CoastWatch ERDDAP copy of CHIRPS v2.0 monthly, 0.05 deg.
# One request per year returns only the Ghana box (~0.5 MB), saved as monthly GeoTIFFs
# with the same names as route B, so the rest of the script is unchanged.
get_year_erddap <- function(y) {
  todo <- months[as.integer(format(months, "%Y")) == y]
  if (all(file.exists(file.path(dir_ch, fname(todo))))) return(invisible("ok"))
  nc <- tempfile(fileext = ".nc"); st <- "not tried"
  for (lat in list(c(GHANA_BBOX["ymin"], GHANA_BBOX["ymax"]), c(GHANA_BBOX["ymax"], GHANA_BBOX["ymin"]))) {
    q <- sprintf("precip[(%d-01-01T00:00:00Z):1:(%d-12-31T00:00:00Z)][(%.3f):1:(%.3f)][(%.3f):1:(%.3f)]",
                 y, y, lat[1], lat[2], GHANA_BBOX["xmin"], GHANA_BBOX["xmax"])
    st <- try_dl(paste0(CHIRPS_ERDDAP, ".nc?", utils::URLencode(q, reserved = TRUE)), nc)
    if (st == "ok") break                                # ERDDAP needs latitude in the stored order
  }
  if (st != "ok") return(st)
  r <- rast(nc); crs(r) <- "EPSG:4326"
  tt <- as.Date(time(r))
  # ERDDAP snaps the requested end date to the nearest time step, which can add
  # January of the next year: keep only the months of year y
  keep <- which(as.integer(format(tt, "%Y")) == y)
  r <- r[[keep]]; tt <- tt[keep]
  tt <- as.Date(format(tt, "%Y-%m-01"))                # file names use the first of the month
  if (length(tt) != length(todo)) return(paste("expected", length(todo), "months, got", length(tt)))
  r[r < 0] <- NA
  # Convert to mm per month if the server stores a daily rate (units "mm/day")
  u <- tryCatch(units(r)[1], error = function(e) "")
  per_day <- grepl("day", u, ignore.case = TRUE) ||
             (!nzchar(u) && global(sum(r), "mean", na.rm = TRUE)[1, 1] < 150)  # annual sum < 150 => daily rate
  if (per_day) {
    ndays <- as.integer(format(seq(tt[1], by = "month", length.out = length(tt) + 1)[-1] - 1, "%d"))
    r <- r * ndays
  }
  r <- crop(r, ghana_ext)
  for (k in seq_along(tt)) writeRaster(r[[k]], file.path(dir_ch, fname(tt[k])), overwrite = TRUE)
  unlink(nc)
  msg("downloaded", y, "(", length(tt), "months", if (per_day) ", converted mm/day -> mm/month", ")")
  invisible("ok")
}

# Route B: UCSB Climate Hazards Center archive, one Africa-wide file per month
get_month_chc <- function(d) {
  out <- file.path(dir_ch, fname(d))
  if (file.exists(out)) return("ok")
  gz <- tempfile(fileext = ".tif.gz")
  st <- try_dl(paste0(CHIRPS_URL, fname(d), ".gz"), gz)
  if (st != "ok") { gz <- tempfile(fileext = ".tif"); if (try_dl(paste0(CHIRPS_URL, fname(d)), gz) == "ok") st <- "ok" }
  if (st != "ok") return(st)
  tif <- if (grepl("\\.gz$", gz)) R.utils::gunzip(gz, remove = TRUE, overwrite = TRUE) else gz
  r <- crop(rast(tif), ghana_ext); r[r < 0] <- NA       # -9999 = missing
  writeRaster(r, out, overwrite = TRUE); unlink(tif)
  msg("downloaded", fname(d)); "ok"
}

if (!TEST_MODE) {
  msg("CHIRPS source:", CHIRPS_SOURCE)
  n_fail <- 0
  units_list <- if (CHIRPS_SOURCE == "erddap") sort(unique(as.integer(format(months, "%Y")))) else as.list(months)
  if (CHIRPS_SOURCE != "erddap" && !requireNamespace("R.utils", quietly = TRUE))
    stop("Please run install.packages('R.utils') first")
  for (u in units_list) {
    st <- if (CHIRPS_SOURCE == "erddap") get_year_erddap(u) else get_month_chc(u)
    if (!identical(st, "ok")) {
      n_fail <- n_fail + 1
      msg("FAILED", if (CHIRPS_SOURCE == "erddap") u else fname(u), "->", st)
      if (n_fail >= 3 && length(list.files(dir_ch, "\\.tif$")) == 0)
        stop("CHIRPS downloads are failing (", st, ").\n",
             if (CHIRPS_SOURCE == "erddap")
               paste0("Check that ", CHIRPS_ERDDAP, ".html opens in your browser, or switch source with ",
                      "Sys.setenv(CFP_CHIRPS = 'chc')")
             else paste0("Check that ", CHIRPS_URL, " opens in your browser, or switch source with ",
                         "Sys.setenv(CFP_CHIRPS = 'erddap')"))
    }
  }
}

files <- file.path(dir_ch, fname(months))
if (!all(file.exists(files))) stop("Missing CHIRPS files: ", sum(!file.exists(files)))
chirps <- rast(files)
names(chirps) <- format(months, "%Y-%m")

# ---- 2. Long-term mean annual rainfall raster (covariate for maps) ------------------
ref_idx <- which(as.integer(format(months, "%Y")) >= SPI_REF_YEARS[1] & as.integer(format(months, "%Y")) <= SPI_REF_YEARS[2])
ltm <- mean(chirps[[ref_idx]], na.rm = TRUE) * 12
writeRaster(ltm, file.path(DIR_DER, "chirps_ltm.tif"), overwrite = TRUE)

# ---- 3. Cluster rainfall series and SPI ----------------------------------------------
spi_for <- function(buffers, scales) {
  rain <- extract_layers(chirps, buffers)                       # clusters x months
  res <- lapply(seq_len(nrow(rain)), function(i) {
    x <- rain[i, ]
    df <- data.frame(cluster_id = buffers$cluster_id[i], date = months, rain = x)
    for (k in scales) df[[paste0("spi", k)]] <- spi_gamma(x, k, as.integer(format(CLIM_START, "%Y")), SPI_REF_YEARS)
    df
  })
  bind_rows(res)
}
buf_main <- readRDS(file.path(DIR_DER, "buffers_main.rds"))
buf_r10  <- readRDS(file.path(DIR_DER, "buffers_rural10.rds"))
msg("computing SPI for", nrow(buf_main), "clusters")
spi_main <- spi_for(buf_main, SPI_SCALES)
spi_r10  <- spi_for(buf_r10, SPI_MAIN) |> select(cluster_id, date, spi6_r10 = paste0("spi", SPI_MAIN))
spi_long <- left_join(spi_main, spi_r10, by = c("cluster_id", "date"))

# QC: SPI should be ~N(0,1) over the reference period
qc <- spi_long |> filter(as.integer(format(date, "%Y")) <= SPI_REF_YEARS[2]) |>
  summarise(across(starts_with("spi"), list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE))))
write.csv(qc, file.path(DIR_QC, "spi_reference_period_check.csv"), row.names = FALSE)
print(qc)

# Optional cross-check against the SPEI package (if installed)
if (requireNamespace("SPEI", quietly = TRUE)) {
  one <- spi_main |> filter(cluster_id == first(cluster_id))
  s2 <- as.numeric(SPEI::spi(ts(one$rain, start = c(1981, 1), frequency = 12), 6,
                             ref.start = c(SPI_REF_YEARS[1], 1), ref.end = c(SPI_REF_YEARS[2], 12), verbose = FALSE)$fitted)
  msg("correlation with SPEI::spi (one cluster):", round(cor(one$spi6, s2, use = "complete"), 3))
}
saveRDS(spi_long, file.path(DIR_DER, "spi_long.rds"))
msg("SPI saved")
