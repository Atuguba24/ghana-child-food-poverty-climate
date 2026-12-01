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
if (!TEST_MODE) {
  ghana_ext <- ext(GHANA_BBOX[c("xmin", "xmax", "ymin", "ymax")])
  for (d in as.list(months)) {
    out <- file.path(dir_ch, fname(d))
    if (file.exists(out)) next
    url <- paste0(CHIRPS_URL, fname(d), ".gz"); gz <- tempfile(fileext = ".tif.gz")
    ok <- tryCatch({ download.file(url, gz, mode = "wb", quiet = TRUE); TRUE }, error = function(e) FALSE)
    if (!ok) {                               # some months are stored uncompressed
      url <- paste0(CHIRPS_URL, fname(d)); gz <- tempfile(fileext = ".tif")
      ok <- tryCatch({ download.file(url, gz, mode = "wb", quiet = TRUE); TRUE }, error = function(e) FALSE)
    }
    if (!ok) { warning("could not download ", fname(d)); next }
    tif <- if (grepl("\\.gz$", gz)) R.utils::gunzip(gz, remove = TRUE, overwrite = TRUE) else gz
    r <- crop(rast(tif), ghana_ext); r[r < 0] <- NA       # -9999 = missing
    writeRaster(r, out, overwrite = TRUE); unlink(tif)
    msg("downloaded", fname(d))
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
