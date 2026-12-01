# =============================================================================
# simulate_test_data.R -- Fake GDHS + climate inputs for testing the pipeline
# -----------------------------------------------------------------------------
# Creates sim_data/ with files that have the SAME STRUCTURE as the real inputs
# (Stata KR/HR files with DHS-style labels, GE shapefiles, CHIRPS-style monthly
# GeoTIFFs, an ERA5-Land-style NetCDF, boundaries and covariate rasters).
# A true drought effect is built in (+4 percentage points of severe child food
# poverty per 1-SD drop in SPI-6) so you can check the models recover it.
# Run from the project root:  Rscript sim/simulate_test_data.R
# =============================================================================
source("R/00_functions.R")
NORTH_REGIONS <- c("Northern", "Upper East", "Upper West")
set.seed(42)
SIM <- "sim_data"
for (d in file.path(SIM, c("dhs", "climate/chirps", "geo"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Geography -----------------------------------------------------------
outline <- matrix(c(-3.25,5.00, -2.00,4.75, -0.50,5.30, 1.20,6.10, 0.60,7.50, 0.50,8.80,
                    0.05,10.00, 0.05,11.10, -1.00,11.00, -2.80,10.90, -2.90,9.80,
                    -2.50,8.20, -3.20,6.60, -3.25,5.00), ncol = 2, byrow = TRUE)
ghana <- st_sf(name = "Ghana", geometry = st_sfc(st_polygon(list(outline)), crs = 4326))
grid  <- st_make_grid(ghana, cellsize = 0.45)
dist  <- st_intersection(st_sf(geometry = grid), ghana) |> st_collection_extract("POLYGON")
dist  <- dist[as.numeric(st_area(st_transform(dist, 32630))) > 3e8, ]
cen   <- suppressWarnings(st_coordinates(st_centroid(dist)))
region_of <- function(x, y) dplyr::case_when(
  y > 10.2 & x < -1.6 ~ "Upper West", y > 10.2 ~ "Upper East", y > 8.6 ~ "Northern",
  y > 7.2 & x < -1.0 ~ "Brong Ahafo", y > 7.0 ~ "Volta", y > 6.2 & x < -1.6 ~ "Ashanti",
  y > 6.2 & x >= -0.6 ~ "Volta", y > 6.0 ~ "Eastern", x < -2.0 ~ "Western",
  x < -0.6 ~ "Central", TRUE ~ "Greater Accra")
dist$REGION   <- region_of(cen[, 1], cen[, 2])
dist$DISTRICT <- sprintf("District %03d", seq_len(nrow(dist)))
dist <- dist[, c("REGION", "DISTRICT")]
regions <- dist |> group_by(REGION) |> summarise(.groups = "drop")
st_write(ghana,   file.path(SIM, "geo/country.gpkg"),   delete_dsn = TRUE, quiet = TRUE)
st_write(regions, file.path(SIM, "geo/regions.gpkg"),   delete_dsn = TRUE, quiet = TRUE)
st_write(dist,    file.path(SIM, "geo/districts.gpkg"), delete_dsn = TRUE, quiet = TRUE)

# ---- 2. Climate rasters -------------------------------------------------------
tmpl  <- rast(xmin = -3.40, xmax = 1.30, ymin = 4.60, ymax = 11.25, res = 0.05, crs = "EPSG:4326")
lat   <- init(tmpl, "y"); lon <- init(tmpl, "x")
months <- seq(as.Date("1981-01-01"), as.Date("2023-12-01"), by = "month")
latv <- values(lat)[, 1]; lonv <- values(lon)[, 1]
north <- pmin(pmax((latv - 7.5) / 2.5, 0), 1)                     # 0 south -> 1 north
for (i in seq_along(months)) {
  m <- as.integer(format(months[i], "%m"))
  uni <- 230 * exp(-((m - 8)^2) / 4)                               # unimodal peak Aug
  bim <- 160 * exp(-((m - 5.5)^2) / 2) + 110 * exp(-((m - 10)^2) / 1.5)
  clim <- north * uni + (1 - north) * bim + 8
  a <- rnorm(3, 0, c(0.30, 0.12, 0.10))                            # large-scale anomaly
  anom <- exp(a[1] + a[2] * (latv - 8) + a[3] * (lonv + 1))
  v <- clim * anom * rgamma(length(latv), shape = 30, rate = 30)
  r <- setValues(tmpl, pmax(v, 0))
  writeRaster(r, file.path(SIM, "climate/chirps", sprintf("chirps-v2.0.%s.%s.tif",
              format(months[i], "%Y"), format(months[i], "%m"))), overwrite = TRUE, datatype = "FLT4S")
}
# ERA5-Land-style temperature (Kelvin), 0.1 deg, 1991-2023, NetCDF with time
t_tmpl <- rast(xmin = -3.40, xmax = 1.30, ymin = 4.60, ymax = 11.25, res = 0.1, crs = "EPSG:4326")
tm <- seq(as.Date("1991-01-01"), as.Date("2023-12-01"), by = "month")
tlat <- values(init(t_tmpl, "y"))[, 1]
tl <- lapply(seq_along(tm), function(i) {
  m <- as.integer(format(tm[i], "%m")); yr <- as.integer(format(tm[i], "%Y"))
  v <- 299 + 0.6 * (tlat - 8) + 2.2 * cos(2 * pi * (m - 3) / 12) + 0.02 * (yr - 1991) + rnorm(1, 0, 0.4)
  setValues(t_tmpl, v + rnorm(length(v), 0, 0.05))
})
t2m <- rast(tl); names(t2m) <- paste0("t2m_", seq_along(tm)); time(t2m) <- tm
writeCDF(t2m, file.path(SIM, "climate/era5land_t2m_monthly.nc"), varname = "t2m",
         unit = "K", longname = "2 metre temperature", overwrite = TRUE)

# TerraClimate-style tmax / tmin (degC), ~0.05 deg, 1991-2023, NetCDF with time
tc_tmpl <- rast(xmin = -3.40, xmax = 1.30, ymin = 4.60, ymax = 11.25, res = 0.05, crs = "EPSG:4326")
tclat <- values(init(tc_tmpl, "y"))[, 1]
tmean_l <- lapply(seq_along(tm), function(i) {
  m <- as.integer(format(tm[i], "%m")); yr <- as.integer(format(tm[i], "%Y"))
  setValues(tc_tmpl, 26 + 0.6 * (tclat - 8) + 2.2 * cos(2 * pi * (m - 3) / 12) + 0.02 * (yr - 1991) +
              rnorm(1, 0, 0.4) + rnorm(length(tclat), 0, 0.15) + 0.3 * sin(tclat * 3 + i / 5))
})
tmean_r <- rast(tmean_l)
tmax_r <- tmean_r + 5; tmin_r <- tmean_r - 5
time(tmax_r) <- tm; time(tmin_r) <- tm
writeCDF(tmax_r, file.path(SIM, "climate/terraclimate_tmax_ghana.nc"), varname = "tmax", unit = "degC", overwrite = TRUE)
writeCDF(tmin_r, file.path(SIM, "climate/terraclimate_tmin_ghana.nc"), varname = "tmin", unit = "degC", overwrite = TRUE)

# Covariate rasters for the spatial model
pop <- setValues(t_tmpl, exp(4 + 1.5 * sin(values(init(t_tmpl, "x"))[, 1] * 2) + rnorm(ncell(t_tmpl), 0, 0.8)))
tt  <- setValues(t_tmpl, pmax(20, 60 + 40 * (tlat - 5) + rnorm(ncell(t_tmpl), 0, 30)))
writeRaster(pop, file.path(SIM, "geo/population.tif"), overwrite = TRUE)
writeRaster(tt,  file.path(SIM, "geo/travel_time.tif"), overwrite = TRUE)

# ---- 3. Survey rounds ---------------------------------------------------------
rounds <- list(
  list(year = 2003, ncl = 400, mstart = "2003-07-01", mend = "2003-11-01", phase = 4, kr = "GHKR4BFL", hr = "GHHR4BFL", ge = "GHGE4BFL"),
  list(year = 2008, ncl = 410, mstart = "2008-09-01", mend = "2008-11-01", phase = 5, kr = "GHKR5AFL", hr = "GHHR5AFL", ge = "GHGE5AFL"),
  list(year = 2014, ncl = 420, mstart = "2014-09-01", mend = "2014-12-01", phase = 7, kr = "GHKR72FL", hr = "GHHR72FL", ge = "GHGE71FL"),
  list(year = 2022, ncl = 600, mstart = "2022-10-01", mend = "2023-01-01", phase = 8, kr = "GHKR8CFL", hr = "GHHR8CFL", ge = "GHGE8AFL"))

reg10 <- c("Western","Central","Greater Accra","Volta","Eastern","Ashanti","Brong Ahafo","Northern","Upper East","Upper West")
reg16 <- c("Western","Central","Greater Accra","Volta","Eastern","Ashanti","Western North","Ahafo","Bono","Bono East","Oti","Northern","Savannah","North East","Upper East","Upper West")
to16 <- function(r10, x, y) dplyr::case_when(
  r10 == "Western" & y > 6.0 ~ "Western North", r10 == "Brong Ahafo" & x < -2.2 ~ "Ahafo",
  r10 == "Brong Ahafo" & y > 7.9 ~ "Bono East", r10 == "Brong Ahafo" ~ "Bono",
  r10 == "Volta" & y > 7.6 ~ "Oti", r10 == "Northern" & y > 9.9 ~ "North East",
  r10 == "Northern" & x < -1.4 ~ "Savannah", TRUE ~ r10)

lab <- function(x, labs) haven::labelled(x, labels = labs)
yn  <- c(no = 0, yes = 1, `don't know` = 8)
food_labels_v <- c(v411 = "gave child tinned, powdered or fresh milk", v411a = "gave child baby formula",
  v412a = "gave child fortified baby food (cerelac, etc)", v412c = "gave child soup/clear broth",
  v413 = "gave child other liquids", v414a = "gave child koko/porridge (country specific)",
  v414e = "gave child bread, noodles, other made from grains", v414f = "gave child potatoes, cassava, or other tubers",
  v414g = "gave child eggs", v414h = "gave child meat (beef, pork, lamb, chicken, etc)",
  v414i = "gave child pumpkin, carrots, squash (yellow or orange inside)", v414j = "gave child any dark green leafy vegetables",
  v414k = "gave child mangoes, papayas, other vitamin a fruits", v414l = "gave child any other fruits",
  v414m = "gave child liver, heart, other organs", v414n = "gave child fish or shellfish",
  v414o = "gave child food made from beans, peas, lentils, nuts", v414p = "gave child cheese, yogurt, other milk products")
food_labels_m <- c(m37h = "times given tinned, powdered or fresh animal milk", m37f = "times gave child commercially produced baby formula",
  m37m = "times given pumpkin, carrots, red/yel yams, red sweet pot.", m37n = "times given any green leafy vegetables",
  m37o = "times given mango, papaya or other vit a rich fruits", m37q = "times given food made from local grain",
  m37r = "times given food made from local roots/tuber", m37u = "times gave child other fruits/vegetables",
  m37v = "times gave child meat, poultry, fish, shellfish, eggs", m37w = "times gave child legumes (lentils, beans, peanuts)",
  m37x = "times gave child cheese/yogurt", m37a = "times gave child plain water", m37s = "times gave child eggs, fi - naoultry")

chirps_files <- list.files(file.path(SIM, "climate/chirps"), full.names = TRUE)
chirps <- rast(chirps_files)
for (R in rounds) {
  msg("simulating round", R$year)
  # clusters
  pts <- st_sample(ghana, R$ncl) |> st_sf(geometry = _)
  xy  <- st_coordinates(pts)
  urban <- rbinom(R$ncl, 1, ifelse(xy[, 2] > 8.6, 0.2, 0.45))
  r10 <- region_of(xy[, 1], xy[, 2])
  rname <- if (R$year == 2022) to16(r10, xy[, 1], xy[, 2]) else r10
  rset  <- if (R$year == 2022) reg16 else reg10
  ge <- st_sf(DHSCLUST = seq_len(R$ncl), LATNUM = xy[, 2], LONGNUM = xy[, 1],
              URBAN_RURA = ifelse(urban == 1, "U", "R"), geometry = st_geometry(pts))
  ge$LATNUM[c(5, 77, 200)] <- 0; ge$LONGNUM[c(5, 77, 200)] <- 0         # missing coords
  st_write(ge, file.path(SIM, "dhs", paste0(R$ge, ".shp")), delete_dsn = TRUE, quiet = TRUE)

  # interview month per cluster
  mseq <- seq(as.Date(R$mstart), as.Date(R$mend), by = "month")
  int_date <- sample(mseq, R$ncl, replace = TRUE)
  # true SPI-6 at month before interview (from the simulated rasters)
  buf <- make_buffers(st_sf(urban = urban == 1, geometry = st_geometry(pts)))
  rain <- extract_layers(chirps, buf)
  spi6 <- t(apply(rain, 1, spi_gamma, k = 6, start_year = 1981))
  col  <- match(int_date %m-% months(1), months)
  true_spi <- spi6[cbind(seq_len(R$ncl), col)]

  # households, women, children
  kr <- list(); hr <- list(); cid <- 0
  for (c in seq_len(R$ncl)) {
    nh <- 22
    wealth_c <- if (urban[c] == 1) 3.6 else if (xy[c, 2] > 8.6) 1.8 else 2.7
    for (h in seq_len(nh)) {
      wq <- pmin(pmax(round(rnorm(1, wealth_c, 1)), 1), 5)
      land <- rbinom(1, 1, ifelse(urban[c] == 1, 0.2, 0.75))
      hr[[length(hr) + 1]] <- data.frame(hv001 = c, hv002 = h, hv244 = land, hv246 = rbinom(1, 1, ifelse(land == 1, 0.6, 0.2)))
      if (runif(1) > 0.45) next                                     # ~55% have a child <5
      cid <- cid + 1
      nkids <- sample(1:2, 1, prob = c(0.75, 0.25))
      ages <- sort(sample(0:59, nkids)); medu <- sample(0:3, 1, prob = c(0.35, 0.2, 0.38, 0.07))
      for (k in seq_len(nkids)) {
        age <- ages[k]; alive <- rbinom(1, 1, 0.96); with_m <- rbinom(1, 1, 0.95)
        int_cmc <- (as.integer(format(int_date[c], "%Y")) - 1900) * 12 + as.integer(format(int_date[c], "%m"))
        kr[[length(kr) + 1]] <- data.frame(
          caseid = sprintf("%5d%4d  2", c, h), v001 = c, v002 = h, v003 = 2, bidx = k, midx = k,
          v005 = round(1e6 * runif(1, 0.5, 1.8)), v006 = as.integer(format(int_date[c], "%m")),
          v007 = as.integer(format(int_date[c], "%Y")), v008 = int_cmc,
          v012 = sample(16:48, 1), v022 = match(r10[c], reg10) * 2 - (urban[c] == 0),
          v023 = match(r10[c], reg10) * 2 - (urban[c] == 0),
          v024 = match(rname[c], rset), v025 = ifelse(urban[c] == 1, 1, 2), v106 = medu,
          v136 = sample(2:12, 1), v157 = sample(0:3, 1), v158 = sample(0:3, 1), v159 = sample(0:3, 1),
          v190 = wq, v717 = sample(c(0, 1, 4, 5, 7, 9), 1, prob = c(0.2, 0.15, 0.3, 0.05, 0.25, 0.05)),
          b0 = rbinom(1, 1, 0.03), b3 = int_cmc - age, b4 = sample(1:2, 1), b5 = alive, b9 = ifelse(with_m == 1, 0, 4),
          b19 = age, bord = sample(1:6, 1), m4 = ifelse(age < 20 & runif(1) < 0.8, 95, 93),
          spi_true = true_spi[c], north = as.integer(r10[c] %in% NORTH_REGIONS), urban = urban[c])
      }
    }
  }
  kr <- bind_rows(kr); hr <- bind_rows(hr)

  # diet for youngest living child <24 m living with mother (DHS skip pattern)
  elig <- kr$midx == 1 & kr$b5 == 1 & kr$b9 == 0 & kr$b19 < 24
  # latent probability of eating each group; drier (lower SPI) -> fewer groups
  base <- -1.15 + 0.08 * pmin(kr$b19, 18) + 0.25 * (kr$v190 - 3) + 0.3 * kr$urban - 0.35 * kr$north
  eff  <- 0.28 * kr$spi_true                         # tuned to ~+4 pp severe CFP per -1 SD
  grp_p <- function(shift) plogis(base + eff + shift)
  sim_item <- function(p) ifelse(elig, ifelse(runif(nrow(kr)) < 0.01, 8, rbinom(nrow(kr), 1, p)), NA)
  items <- list(
    grains = sim_item(grp_p(1.5)), tubers = sim_item(grp_p(-0.3)), legumes = sim_item(grp_p(-1.2)),
    milk = sim_item(grp_p(-1.6)), formula = sim_item(grp_p(-2.5)), yog = sim_item(grp_p(-2.8)),
    meat = sim_item(grp_p(-1.4)), organ = sim_item(grp_p(-2.6)), fish = sim_item(grp_p(-0.2)),
    eggs = sim_item(grp_p(-1.3)), pumpkin = sim_item(grp_p(-1.8)), dgl = sim_item(grp_p(-0.6)),
    mango = sim_item(grp_p(-1.2)), othfruit = sim_item(grp_p(-0.9)), fort = sim_item(grp_p(-1.5)),
    koko = sim_item(grp_p(0.2)), water = sim_item(grp_p(3)), broth = sim_item(grp_p(-0.5)))
  if (R$year == 2003) {                                  # "times given" counts
    cnt <- function(x) ifelse(is.na(x) | x == 8, x, ifelse(x == 1, sample(1:4, length(x), TRUE), 0))
    kr$m37a <- cnt(items$water); kr$m37f <- cnt(items$formula); kr$m37h <- cnt(items$milk)
    kr$m37m <- cnt(items$pumpkin); kr$m37n <- cnt(items$dgl); kr$m37o <- cnt(items$mango)
    kr$m37q <- cnt(pmax(items$grains, items$koko)); kr$m37r <- cnt(items$tubers); kr$m37u <- cnt(items$othfruit)
    kr$m37v <- cnt(pmax(items$meat, items$fish, items$eggs, items$organ)); kr$m37w <- cnt(items$legumes)
    kr$m37x <- cnt(items$yog); kr$m37s <- NA_real_
    for (v in names(food_labels_m)) attr(kr[[v]], "label") <- food_labels_m[[v]]
    kr$b19 <- NULL
  } else {
    kr$v411 <- items$milk; kr$v411a <- items$formula; kr$v412a <- items$fort; kr$v412c <- items$broth
    kr$v413 <- items$water; kr$v414a <- items$koko; kr$v414e <- items$grains; kr$v414f <- items$tubers
    kr$v414g <- items$eggs; kr$v414h <- items$meat; kr$v414i <- items$pumpkin; kr$v414j <- items$dgl
    kr$v414k <- items$mango; kr$v414l <- items$othfruit; kr$v414m <- items$organ; kr$v414n <- items$fish
    kr$v414o <- items$legumes; kr$v414p <- items$yog
    for (v in names(food_labels_v)) { kr[[v]] <- lab(kr[[v]], yn); attr(kr[[v]], "label") <- food_labels_v[[v]] }
    if (R$year == 2008) kr$b19 <- NULL
  }
  kr$v024 <- lab(kr$v024, setNames(seq_along(rset), tolower(rset)))
  kr$v717 <- lab(kr$v717, c(`not working` = 0, `professional/technical/managerial` = 1, `agricultural - self employed` = 4,
                            `agricultural - employee` = 5, `services` = 7, `unskilled manual` = 9))
  kr$v025 <- lab(kr$v025, c(urban = 1, rural = 2))
  kr$m4   <- lab(kr$m4, c(`ever breastfed, not currently breastfeeding` = 93, `still breastfeeding` = 95))
  attr(kr$v024, "label") <- "region"; attr(kr$v717, "label") <- "respondent's occupation (grouped)"
  kr$spi_true <- NULL; kr$north <- NULL; kr$urban <- NULL
  write_dta(kr, file.path(SIM, "dhs", paste0(R$kr, ".DTA")))
  if (R$year %in% c(2003, 2008)) hr <- hr[, c("hv001", "hv002")]      # older rounds lack land/livestock
  write_dta(hr, file.path(SIM, "dhs", paste0(R$hr, ".DTA")))
}
msg("simulation complete")
