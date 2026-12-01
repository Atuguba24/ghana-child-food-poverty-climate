# =============================================================================
# 05_link_analytic.R -- Link each child to climate exposure timed to interview
# Output: derived/analytic.rds  (one row per child, all rounds)
#   spi3/spi6/spi12   : SPI ending in the month BEFORE interview (lag 1)
#   spi6_lagX         : SPI-6 ending X months before interview (X = 2..3)
#   spi6_e<k>         : SPI-6 ending k months relative to interview, k=-12..12
#                       (k >= 6 = window entirely after interview: placebo)
#   spi6_lead         : SPI-6 for the 6 months after interview (placebo, = e6)
#   spi6_r10          : SPI-6 (lag 1) using 10 km rural buffers
#   t_anom6           : mean temperature anomaly over the 6 months before interview
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

kids     <- readRDS(file.path(DIR_DER, "children.rds"))
clusters <- readRDS(file.path(DIR_DER, "clusters.rds")) |> st_drop_geometry()
spi      <- readRDS(file.path(DIR_DER, "spi_long.rds"))
temp     <- readRDS(file.path(DIR_DER, "temp_long.rds"))

kids <- kids |>
  mutate(int_date = make_date(int_year, int_month, 1)) |>
  inner_join(clusters |> select(cluster_id, DISTRICT, gadm_region = REGION, urban, lon, lat), by = "cluster_id")
msg("children with valid cluster coordinates:", nrow(kids))

spi_at <- function(offset, var) {
  key <- data.frame(cluster_id = kids$cluster_id, date = kids$int_date %m+% months(offset))
  left_join(key, spi |> select(cluster_id, date, v = all_of(var)), by = c("cluster_id", "date"))$v
}
kids$spi3  <- spi_at(-1, "spi3")
kids$spi6  <- spi_at(-1, "spi6")
kids$spi12 <- spi_at(-1, "spi12")
kids$spi6_lag2 <- spi_at(-2, "spi6")
kids$spi6_lag3 <- spi_at(-3, "spi6")
kids$spi6_r10  <- spi_at(-1, "spi6_r10")
kids$rain_lag1 <- spi_at(-1, "rain")
for (k in -12:12) kids[[paste0("spi6_e", ifelse(k < 0, paste0("m", -k), k))]] <- spi_at(k, "spi6")
kids$spi6_lead <- kids$spi6_e6

# temperature anomaly: mean over the TEMP_WINDOW months before interview
tw <- lapply(seq_len(TEMP_WINDOW), function(L) {
  key <- data.frame(cluster_id = kids$cluster_id, date = kids$int_date %m-% months(L))
  left_join(key, temp |> select(cluster_id, date, t_anom), by = c("cluster_id", "date"))$t_anom
})
kids$t_anom6 <- rowMeans(do.call(cbind, tw), na.rm = FALSE)

kids <- kids |> mutate(
  spi6_neg  = -spi6,                                   # + = drier; effect per 1-SD drier
  spi6_cat  = relevel(cut(spi6, c(-Inf, -1, 1, Inf), labels = c("Drought", "Normal", "Wet")), ref = "Normal"),
  round_f   = factor(round),
  int_month_f = factor(int_month),
  DISTRICT  = factor(DISTRICT))

miss <- kids |> group_by(round) |> summarise(missing_spi6 = sum(is.na(spi6)), missing_temp = sum(is.na(t_anom6)))
print(miss); write.csv(miss, file.path(DIR_QC, "missing_exposure.csv"), row.names = FALSE)
saveRDS(kids, file.path(DIR_DER, "analytic.rds"))
msg("analytic dataset saved:", nrow(kids), "children")
