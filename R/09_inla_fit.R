# =============================================================================
# 09_inla_fit.R -- Bayesian geostatistical model (INLA-SPDE), cf. Burkina Faso
#                  DHS Working Paper 202, extended to three survey rounds
# Part A (no INLA needed): cluster data, covariate rasters, 5 km prediction grid
# Part B (needs R-INLA):   mesh, non-spatial vs spatial models, posterior table,
#                          posterior samples on the grid, 10-fold cross-validation
# Outputs:
#   derived/grid.rds, derived/inla_inputs.rds, derived/inla_results.rds
#   figures/fig24_mesh, tables/tableS_inla_posterior, tables/tableS_model_comparison
# Install R-INLA (not on CRAN):
#   install.packages("INLA", repos = c(getOption("repos"),
#     INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

an  <- readRDS(file.path(DIR_DER, "analytic.rds")) |> filter(round %in% MAIN_ROUNDS)
bnd <- readRDS(file.path(DIR_DER, "boundaries.rds"))
cl  <- readRDS(file.path(DIR_DER, "clusters.rds"))
buf <- readRDS(file.path(DIR_DER, "buffers_main.rds"))
ROUNDS <- sort(unique(an$round))

# ---- A1. Covariate rasters ----------------------------------------------------------
# Long-term rainfall and temperature come from scripts 03-04. Travel time to the
# nearest city (Nelson et al. 2019) and population (GPWv4) come from geodata.
get_cov_rasters <- function() {
  f_tt <- file.path(DIR_GEO, "travel_time.tif"); f_pop <- file.path(DIR_GEO, "population.tif")
  if (!all(file.exists(c(f_tt, f_pop)))) {
    if (!requireNamespace("geodata", quietly = TRUE)) stop("Install 'geodata' or provide ", f_tt, " and ", f_pop)
    e <- ext(GHANA_BBOX[c("xmin", "xmax", "ymin", "ymax")])
    tt  <- geodata::travel_time(to = "city", size = 1, up = TRUE, path = DIR_GEO)
    pop <- geodata::population(year = 2020, res = 0.5, path = DIR_GEO)
    writeRaster(crop(tt, e), f_tt, overwrite = TRUE); writeRaster(crop(pop, e), f_pop, overwrite = TRUE)
  }
  list(rain = rast(file.path(DIR_DER, "chirps_ltm.tif")), temp = rast(file.path(DIR_DER, "era5_ltm.tif")),
       travel = rast(f_tt), pop = rast(f_pop))
}
cov_r <- get_cov_rasters()

# ---- A2. Cluster-level outcome (weighted prevalence -> effective counts) ------------
obs <- an |> group_by(round, cluster_id) |>
  summarise(n = n(), prev = weighted.mean(cfp_severe, wt, na.rm = TRUE), .groups = "drop") |>
  mutate(y = round(n * prev)) |>
  left_join(st_drop_geometry(cl) |> select(cluster_id, lon, lat, urban), by = "cluster_id")
b_obs <- buf[match(obs$cluster_id, buf$cluster_id), ]
cov_cl <- data.frame(
  rain   = exact_extract(cov_r$rain, b_obs, "mean", progress = FALSE),
  temp   = exact_extract(cov_r$temp, b_obs, "mean", progress = FALSE),
  travel = exact_extract(cov_r$travel, b_obs, "mean", progress = FALSE),
  pop    = exact_extract(cov_r$pop, b_obs, "mean", progress = FALSE))

# ---- A3. Prediction grid (~5 km) inside Ghana ------------------------------------------
tmpl <- rast(ext(GHANA_BBOX[c("xmin", "xmax", "ymin", "ymax")]), resolution = GRID_RES_DEG, crs = "EPSG:4326")
tmpl <- mask(setValues(tmpl, 1), vect(bnd$country))
cells <- as.data.frame(tmpl, xy = TRUE, na.rm = TRUE)[, c("x", "y")]
cov_g <- data.frame(rain = extract(cov_r$rain, cells, method = "bilinear")[, 2],
                    temp = extract(cov_r$temp, cells, method = "bilinear")[, 2],
                    travel = extract(cov_r$travel, cells, method = "bilinear")[, 2],
                    pop = extract(cov_r$pop, cells, method = "bilinear")[, 2])
ok <- complete.cases(cov_g); cells <- cells[ok, ]; cov_g <- cov_g[ok, ]
pts <- st_as_sf(cells, coords = c("x", "y"), crs = 4326); pts$cell_i <- seq_len(nrow(pts))
dj  <- st_join(pts, bnd$districts[, c("DISTRICT", "REGION")], join = st_intersects)
dj  <- dj[!duplicated(dj$cell_i), ]                       # cells on a border: keep first match
cells$DISTRICT <- dj$DISTRICT[match(pts$cell_i, dj$cell_i)]
miss <- is.na(cells$DISTRICT)
if (any(miss)) cells$DISTRICT[miss] <- bnd$districts$DISTRICT[st_nearest_feature(pts[miss, ], bnd$districts)]
cells$pop_w <- pmax(cov_g$pop, 0)

# standardise covariates with cluster means/SDs (log for travel time and population)
tr <- function(df) data.frame(rain = df$rain, temp = df$temp, travel = log1p(df$travel), pop = log1p(df$pop))
Xc <- tr(cov_cl); Xg <- tr(cov_g)
mu <- colMeans(Xc, na.rm = TRUE); sdv <- apply(Xc, 2, sd, na.rm = TRUE)
Xc <- as.data.frame(scale(Xc, mu, sdv)); Xg <- as.data.frame(scale(Xg, mu, sdv))
keep <- complete.cases(Xc) & obs$n > 0
obs <- obs[keep, ]; Xc <- Xc[keep, ]
grid <- list(cells = cells, X = Xg, rounds = ROUNDS, res = GRID_RES_DEG)
saveRDS(grid, file.path(DIR_DER, "grid.rds"))
saveRDS(list(obs = obs, X = Xc, mu = mu, sd = sdv), file.path(DIR_DER, "inla_inputs.rds"))
msg("grid:", nrow(cells), "cells; clusters for INLA:", nrow(obs))

# ---- PART B: R-INLA ---------------------------------------------------------------------
if (!requireNamespace("INLA", quietly = TRUE)) {
  msg("R-INLA is not installed: stopping after Part A. Install INLA (see header) and re-run.")
  quit(save = "no", status = 0)
}
suppressPackageStartupMessages({ library(INLA); library(fmesher) })

to_km <- function(lon, lat) st_coordinates(st_transform(st_as_sf(data.frame(lon, lat), coords = c("lon", "lat"), crs = 4326), CRS_KM))
coords  <- to_km(obs$lon, obs$lat)
gcoords <- to_km(cells$x, cells$y)
country_km <- st_transform(st_union(bnd$country), CRS_KM)

# Mesh: max edge 25 km inside Ghana, 150 km in the extension; cutoff 5 km
mesh <- fm_mesh_2d_inla(loc = coords, boundary = list(fm_as_segm(country_km)),
                        max.edge = c(25, 150), cutoff = 5, offset = c(10, 150))
msg("mesh nodes:", mesh$n)
png(file.path(DIR_FIG, "fig24_mesh.png"), width = 6, height = 6, units = "in", res = FIG_DPI)
par(mar = c(1, 1, 2, 1)); plot(mesh, main = "Triangulation mesh for the SPDE model")
plot(st_geometry(country_km), add = TRUE, border = "#B2182B", lwd = 1.5)
points(coords, pch = 19, cex = 0.25, col = "#2166AC"); dev.off()

spde <- inla.spde2.pcmatern(mesh, prior.range = c(50, 0.5), prior.sigma = c(1, 0.01))
nT <- length(ROUNDS); t_obs <- match(obs$round, ROUNDS)
idx <- inla.spde.make.index("s", n.spde = spde$n.spde, n.group = nT)
A   <- inla.spde.make.A(mesh, loc = coords, group = t_obs, n.group = nT)
rd  <- model.matrix(~ factor(obs$round))[, -1, drop = FALSE]; colnames(rd) <- paste0("r", ROUNDS[-1])
eff_fixed <- data.frame(b0 = 1, Xc, rd)
FIXED <- names(eff_fixed)

make_stack <- function(y) inla.stack(data = list(y = y, n = obs$n), A = list(A, 1),
                                     effects = list(idx, eff_fixed), tag = "est")
stk <- make_stack(obs$y)
f_ns <- as.formula(paste("y ~ 0 +", paste(FIXED, collapse = " + ")))
f_sp <- update(f_ns, . ~ . + f(s, model = spde, group = s.group,
                               control.group = list(model = "ar1", hyper = list(rho = list(prior = "pc.cor1", param = c(0, 0.9))))))
ctrl_fix <- list(mean = 0, prec = 0.001)
run <- function(f, stk, mode = NULL) inla(f, family = "binomial", Ntrials = inla.stack.data(stk)$n,
  data = inla.stack.data(stk), control.predictor = list(A = inla.stack.A(stk), compute = TRUE, link = 1),
  control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
  control.fixed = ctrl_fix, control.mode = if (is.null(mode)) list() else list(theta = mode, restart = TRUE))
fit_ns <- run(f_ns, stk)
fit_sp <- run(f_sp, stk)

# ---- B1. Model comparison and posterior table -----------------------------------------
lcpo <- function(f) -sum(log(f$cpo$cpo), na.rm = TRUE)
comp <- data.frame(Model = c("Non-spatial", "Spatio-temporal (SPDE, AR1 across rounds)"),
                   DIC = c(fit_ns$dic$dic, fit_sp$dic$dic), WAIC = c(fit_ns$waic$waic, fit_sp$waic$waic),
                   `-sum log CPO` = c(lcpo(fit_ns), lcpo(fit_sp)), check.names = FALSE)
comp[, -1] <- round(comp[, -1], 1)
save_table(comp, "tableS_model_comparison", title = "Supplementary Table. Comparison of non-spatial and spatial models",
           note = "Lower values indicate better fit/predictive performance.")
sf_ <- fit_sp$summary.fixed
cov_lab <- c(b0 = "Intercept (log-odds)", rain = "Long-term annual rainfall (per SD)", temp = "Long-term temperature (per SD)",
             travel = "Travel time to nearest city, log (per SD)", pop = "Population density, log (per SD)")
post <- data.frame(Parameter = ifelse(rownames(sf_) %in% names(cov_lab), cov_lab[rownames(sf_)], paste("Survey round", sub("r", "", rownames(sf_)))),
                   `Posterior OR (95% CrI)` = ifelse(rownames(sf_) == "b0",
                      fmt_ci(sf_$mean, sf_$`0.025quant`, sf_$`0.975quant`),
                      fmt_ci(exp(sf_$mean), exp(sf_$`0.025quant`), exp(sf_$`0.975quant`))), check.names = FALSE)
hp <- fit_sp$summary.hyperpar
post <- rbind(post, data.frame(Parameter = c("Spatial range (km)", "Spatial SD", "Temporal correlation (rho)"),
                               `Posterior OR (95% CrI)` = fmt_ci(hp$mean, hp$`0.025quant`, hp$`0.975quant`), check.names = FALSE))
save_table(post, "tableS_inla_posterior", title = "Supplementary Table. Posterior estimates from the spatio-temporal model",
           note = "Odds ratios for covariates; intercept on the log-odds scale; hyperparameters on their natural scale.")

# ---- B2. Posterior samples on the grid ------------------------------------------------
sel <- c(list(s = 0), setNames(as.list(rep(1, length(FIXED))), FIXED))
samp <- inla.posterior.sample(N_POST_SAMPLES, fit_sp, selection = sel, seed = SEED)
rn <- rownames(samp[[1]]$latent)
lat_m <- do.call(cbind, lapply(samp, function(x) x$latent[, 1]))
field <- lat_m[grep("^s:", rn), , drop = FALSE]
beta  <- lat_m[match(paste0(FIXED, ":1"), rn), , drop = FALSE]
eta <- lapply(seq_len(nT), function(t) {
  Ag <- inla.spde.make.A(mesh, loc = gcoords, group = rep(t, nrow(gcoords)), n.group = nT)
  rdg <- matrix(0, nrow(gcoords), ncol(rd)); if (t > 1) rdg[, t - 1] <- 1
  Xp <- cbind(1, as.matrix(grid$X), rdg)
  as.matrix(Ag %*% field) + Xp %*% beta
})
names(eta) <- ROUNDS

# ---- B3. 10-fold cross-validation by cluster ----------------------------------------------
fold <- sample(rep(seq_len(CV_FOLDS), length.out = nrow(obs)))
cv <- bind_rows(lapply(seq_len(CV_FOLDS), function(k) {
  yk <- obs$y; yk[fold == k] <- NA
  fk <- run(f_sp, make_stack(yk), mode = fit_sp$mode$theta)
  ii <- inla.stack.index(make_stack(yk), "est")$data
  fv <- fk$summary.fitted.values[ii, ]
  data.frame(cluster_id = obs$cluster_id[fold == k], round = obs$round[fold == k], n = obs$n[fold == k],
             obs_prev = obs$prev[fold == k], pred_mean = fv$mean[fold == k],
             pred_lo = fv$`0.025quant`[fold == k], pred_hi = fv$`0.975quant`[fold == k], fold = k)
}))

saveRDS(list(eta = eta, obs = obs, cv = cv, mock = FALSE), file.path(DIR_DER, "inla_results.rds"))
msg("INLA fit complete")
