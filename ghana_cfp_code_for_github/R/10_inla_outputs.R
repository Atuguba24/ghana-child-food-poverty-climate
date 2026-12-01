# =============================================================================
# 10_inla_outputs.R -- Maps and summaries from the spatio-temporal model
# (cf. Burkina Faso DHS WP202 Figs 5-9, extended to three rounds)
#   fig18_predicted_prevalence   posterior mean prevalence, 5 km grid, by round
#   fig19_uncertainty            posterior SD, by round
#   fig20_district_prevalence    population-weighted district prevalence
#   fig21_exceedance             P(district prevalence > threshold)
#   fig22_hotspots               persistent / emerging / receding hotspots
#   fig23_validation             cross-validated observed vs predicted prevalence
#   tables: tableS_district_estimates(.csv), table4_hotspot_districts, tableS_cv_metrics
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

grid <- readRDS(file.path(DIR_DER, "grid.rds"))
bnd  <- readRDS(file.path(DIR_DER, "boundaries.rds"))
res_f <- file.path(DIR_DER, "inla_results.rds")
cells <- grid$cells; ROUNDS <- grid$rounds

# ---- Stand-in posterior draws for TEST MODE only (when R-INLA is unavailable) -------
if (!file.exists(res_f)) {
  if (!TEST_MODE) stop("Run 09_inla_fit.R first (needs R-INLA).")
  msg("TEST MODE: building stand-in posterior draws (NOT a model fit)")
  inp <- readRDS(file.path(DIR_DER, "inla_inputs.rds")); obs <- inp$obs
  lg <- function(p) qlogis(pmin(pmax(p, 0.02), 0.98))
  idw <- function(tx, ty, sx, sy, v, k = 15) {
    sapply(seq_along(tx), function(i) { d <- sqrt((sx - tx[i])^2 + (sy - ty[i])^2); o <- order(d)[1:k]
      w <- 1 / (d[o] + 0.05)^2; sum(w * v[o]) / sum(w) })
  }
  eta <- list(); cv <- list()
  for (r in ROUNDS) {
    o <- obs[obs$round == r, ]
    m <- idw(cells$x, cells$y, o$lon, o$lat, lg(o$prev))
    dmin <- sapply(seq_len(nrow(cells)), function(i) min(sqrt((o$lon - cells$x[i])^2 + (o$lat - cells$y[i])^2)))
    sdv <- 0.15 + 0.6 * dmin / max(dmin)
    eta[[as.character(r)]] <- m + matrix(rnorm(nrow(cells) * N_POST_SAMPLES), ncol = N_POST_SAMPLES) * sdv
    loo <- sapply(seq_len(nrow(o)), function(i) plogis(idw(o$lon[i], o$lat[i], o$lon[-i], o$lat[-i], lg(o$prev[-i]))))
    cv[[as.character(r)]] <- data.frame(cluster_id = o$cluster_id, round = r, n = o$n, obs_prev = o$prev,
                                        pred_mean = loo, pred_lo = plogis(qlogis(loo) - 0.6), pred_hi = plogis(qlogis(loo) + 0.6))
  }
  saveRDS(list(eta = eta, obs = obs, cv = bind_rows(cv), mock = TRUE), res_f)
}
res <- readRDS(res_f)
cap <- if (isTRUE(res$mock)) "TEST RUN: stand-in draws, not model output." else
  "Bayesian spatio-temporal model (INLA-SPDE); 5 km grid."

# ---- 1. Cell-level summaries ----------------------------------------------------------------
cellsum <- bind_rows(lapply(ROUNDS, function(r) {
  p <- plogis(res$eta[[as.character(r)]])
  data.frame(cells[, c("x", "y", "DISTRICT")], round = r, mean = rowMeans(p) * 100,
             sd = apply(p, 1, sd) * 100, exceed = rowMeans(p > EXCEED_THRESHOLD))
}))
brk <- c(0, 10, 20, 30, 40, 50, 100)
cellsum$mean_cat <- cut(cellsum$mean, brk, include.lowest = TRUE,
                        labels = c("0-10", "10-20", "20-30", "30-40", "40-50", ">50"))
bb <- st_bbox(bnd$country)
base_map <- function() list(geom_sf(data = bnd$regions, fill = NA, colour = "grey25", linewidth = 0.25, inherit.aes = FALSE),
                            coord_sf(expand = FALSE), theme_map())

p18 <- ggplot(cellsum) + geom_tile(aes(x, y, fill = mean_cat), width = grid$res, height = grid$res) +
  facet_wrap(~round, nrow = 1) + scale_fill_brewer(palette = "YlOrRd", drop = FALSE, name = "Predicted severe CFP (%)") +
  base_map() + map_furniture(bb) + labs(title = "Predicted prevalence of severe child food poverty", caption = cap) +
  guides(fill = guide_legend(nrow = 1))
save_fig(p18, "fig18_predicted_prevalence", w = 9.5, h = 4.8)

p19 <- ggplot(cellsum) + geom_tile(aes(x, y, fill = sd), width = grid$res, height = grid$res) +
  facet_wrap(~round, nrow = 1) + scale_fill_viridis_c(option = "mako", direction = -1, name = "Posterior SD (percentage points)") +
  base_map() + labs(title = "Uncertainty of predicted prevalence", caption = cap)
save_fig(p19, "fig19_uncertainty", w = 9.5, h = 4.8)

# ---- 2. District aggregation (population-weighted, from draws) ------------------------------
dist_ids <- sort(unique(cells$DISTRICT))
dist_est <- bind_rows(lapply(ROUNDS, function(r) {
  p <- plogis(res$eta[[as.character(r)]])
  w <- cells$pop_w; w[!is.finite(w)] <- 0
  bind_rows(lapply(dist_ids, function(dd) {
    ii <- which(cells$DISTRICT == dd); ww <- w[ii]; if (sum(ww) == 0) ww <- rep(1, length(ii))
    s <- colSums(p[ii, , drop = FALSE] * ww) / sum(ww)          # one value per posterior draw
    data.frame(DISTRICT = dd, round = r, mean = mean(s) * 100, lo = quantile(s, 0.025) * 100,
               hi = quantile(s, 0.975) * 100, p_exceed = mean(s > EXCEED_THRESHOLD))
  }))
}))
dist_est$hotspot <- dist_est$p_exceed > HOTSPOT_PROB
# Pattern = the exact set of rounds in which the district was a hotspot (pre-specified rule:
# P(prevalence > threshold) > HOTSPOT_PROB). "Persistent" = hotspot in every round.
pat_lab <- function(hot_rounds) {
  if (length(hot_rounds) == 0) return("Not a hotspot")
  if (length(hot_rounds) == length(ROUNDS)) return("Persistent (all rounds)")
  if (length(hot_rounds) == 1) return(paste(hot_rounds, "only"))
  paste(hot_rounds, collapse = " and ")
}
combos <- c("Persistent (all rounds)",
            unlist(lapply((length(ROUNDS) - 1):1, function(k) apply(combn(ROUNDS, k), 2, function(r) pat_lab(r)))),
            "Not a hotspot")
hs <- dist_est |> group_by(DISTRICT) |>
  summarise(n_hot = sum(hotspot), pattern = pat_lab(round[hotspot])) |>
  mutate(pattern = factor(pattern, levels = combos))
msg("hotspot patterns (districts):"); print(table(hs$pattern)[table(hs$pattern) > 0])

# Exploratory (not pre-specified): districts persistently ABOVE THE NATIONAL LEVEL of the same
# round, which separates a stable geography from changes in the national level.
rel <- bind_rows(lapply(ROUNDS, function(r) {
  p <- plogis(res$eta[[as.character(r)]])
  w <- cells$pop_w; w[!is.finite(w)] <- 0
  nat <- colSums(p * w) / sum(w)                                 # national mean, per draw
  bind_rows(lapply(dist_ids, function(dd) {
    ii <- which(cells$DISTRICT == dd); ww <- w[ii]; if (sum(ww) == 0) ww <- rep(1, length(ii))
    s <- colSums(p[ii, , drop = FALSE] * ww) / sum(ww)
    data.frame(DISTRICT = dd, round = r, ratio = mean(s / nat), p_above = mean(s > nat))
  }))
}))
dist_est <- left_join(dist_est, rel, by = c("DISTRICT", "round"))
rel_hs <- dist_est |> group_by(DISTRICT) |>
  summarise(n_above = sum(p_above > HOTSPOT_PROB), mean_ratio = mean(ratio)) |>
  mutate(rel_pattern = factor(case_when(n_above == length(ROUNDS) ~ "Above national level in all rounds",
                                        n_above > 0 ~ "Above national level in some rounds",
                                        TRUE ~ "Not consistently above national level"),
                              levels = c("Above national level in all rounds", "Above national level in some rounds",
                                         "Not consistently above national level")))
msg("districts above the national level (P > ", HOTSPOT_PROB, ") in all rounds: ",
    sum(rel_hs$n_above == length(ROUNDS)), " of ", nrow(rel_hs))
hs <- left_join(hs, rel_hs, by = "DISTRICT")
write.csv(left_join(dist_est, hs |> select(DISTRICT, pattern, rel_pattern), by = "DISTRICT"),
          file.path(DIR_TAB, "tableS_district_estimates.csv"), row.names = FALSE)

dsf <- bnd$districts |> select(DISTRICT) |> inner_join(dist_est, by = "DISTRICT")
dsf$mean_cat <- cut(dsf$mean, brk, include.lowest = TRUE, labels = c("0-10", "10-20", "20-30", "30-40", "40-50", ">50"))
p20 <- ggplot(dsf) + geom_sf(aes(fill = mean_cat), colour = "white", linewidth = 0.1) +
  facet_wrap(~round, nrow = 1) + scale_fill_brewer(palette = "YlOrRd", drop = FALSE, name = "Predicted severe CFP (%)") +
  base_map() + labs(title = "Predicted prevalence of severe child food poverty by district",
                    caption = paste(cap, "Population-weighted district means.")) + guides(fill = guide_legend(nrow = 1))
save_fig(p20, "fig20_district_prevalence", w = 9.5, h = 4.8)

p21 <- ggplot(dsf) + geom_sf(aes(fill = p_exceed), colour = "white", linewidth = 0.1) +
  facet_wrap(~round, nrow = 1) +
  scale_fill_stepsn(colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"), breaks = c(0.2, 0.4, 0.6, 0.8),
                    limits = c(0, 1), name = sprintf("P(prevalence > %d%%)", EXCEED_THRESHOLD * 100)) +
  base_map() + labs(title = "Exceedance probability by district", caption = cap)
save_fig(p21, "fig21_exceedance", w = 9.5, h = 4.8)

hsf <- bnd$districts |> select(DISTRICT) |> left_join(hs, by = "DISTRICT")
pal <- c("#67000D", "#A50F15", "#EF3B2C", "#FC9272", "#FDD0A2", "#C6DBEF", "#9ECAE1", "#6BAED6")
pat_cols <- setNames(c(pal[seq_len(length(combos) - 1)], "grey88"), combos)   # fixed colour per pattern
pat_cols <- pat_cols[names(pat_cols) %in% as.character(hs$pattern)]           # legend shows only patterns present
p22 <- ggplot(hsf) + geom_sf(aes(fill = pattern), colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = pat_cols, name = NULL, na.value = "white", na.translate = FALSE) +
  base_map() + map_furniture(bb) +
  labs(title = "Hotspots of severe child food poverty, 2008-2022",
       caption = sprintf("Hotspot: P(prevalence > %d%%) > %.1f. %s", EXCEED_THRESHOLD * 100, HOTSPOT_PROB, cap)) +
  theme(legend.position = "right") + guides(fill = guide_legend(ncol = 1))
save_fig(p22, "fig22_hotspots", w = 7, h = 6)

p22b <- ggplot(hsf) + geom_sf(aes(fill = rel_pattern), colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = c(`Above national level in all rounds` = "#A50F15",
                               `Above national level in some rounds` = "#FC9272",
                               `Not consistently above national level` = "grey88"),
                    name = NULL, na.value = "white", na.translate = FALSE) +
  base_map() + map_furniture(bb) +
  labs(title = "Districts persistently above the national level, 2008-2022",
       caption = sprintf("Exploratory (not pre-specified): P(district prevalence > national prevalence\nof the same round) > %.1f in every round. %s", HOTSPOT_PROB, cap)) +
  theme(legend.position = "right") + guides(fill = guide_legend(ncol = 1))
save_fig(p22b, "figS22_relative_hotspots", w = 7, h = 6)

top <- dist_est |> filter(round == max(ROUNDS)) |> left_join(hs |> select(DISTRICT, pattern, mean_ratio, rel_pattern), by = "DISTRICT") |>
  arrange(desc(mean)) |> slice_head(n = 20) |>
  transmute(District = DISTRICT, `Predicted % (95% CrI), latest round` = fmt_ci(mean, lo, hi, 1),
            `P(> threshold)` = sprintf("%.2f", p_exceed), `Hotspot rounds` = as.character(pattern),
            `Ratio to national level (mean of rounds)` = sprintf("%.2f", mean_ratio),
            `Above national level` = as.character(rel_pattern))
save_table(top, "table4_hotspot_districts", title = "Table 4. Twenty districts with the highest predicted severe child food poverty, latest round",
           note = paste("Population-weighted posterior means from the spatio-temporal model.", cap))

# ---- 3. Validation (cf. Burkina Faso Fig 9) ---------------------------------------------------
cv <- res$cv
# Observed cluster proportions rest on few children (often 2-6), so an interval for the
# underlying prevalence will rarely contain them. Predictive intervals add binomial sampling:
# prevalence drawn from a logit-normal matching the posterior 2.5% and 97.5% quantiles,
# then cases ~ Binomial(n, prevalence).
set.seed(SEED)
pp <- t(mapply(function(lo, hi, n) {
  lo <- min(max(lo, 1e-4), 1 - 1e-4); hi <- min(max(hi, 1e-4), 1 - 1e-4)
  mu <- (qlogis(lo) + qlogis(hi)) / 2; sdl <- max((qlogis(hi) - qlogis(lo)) / 3.92, 1e-6)
  y <- rbinom(2000, n, plogis(rnorm(2000, mu, sdl))) / n
  quantile(y, c(0.025, 0.975))
}, cv$pred_lo, cv$pred_hi, cv$n))
cv$pp_lo <- pp[, 1]; cv$pp_hi <- pp[, 2]
met <- cv |> group_by(round) |>
  summarise(r = cor(obs_prev, pred_mean), p = cor.test(obs_prev, pred_mean)$p.value,
            rmse = sqrt(weighted.mean((obs_prev - pred_mean)^2, n)) * 100,
            coverage_latent = mean(obs_prev >= pred_lo & obs_prev <= pred_hi),
            coverage = mean(obs_prev >= pp_lo - 1e-9 & obs_prev <= pp_hi + 1e-9), clusters = n())
save_table(met |> transmute(Round = round, Clusters = clusters, `Pearson r` = sprintf("%.2f", r), p = fmt_p(p),
                            `RMSE (pp)` = sprintf("%.1f", rmse), `95% predictive interval coverage` = sprintf("%.2f", coverage),
                            `95% credible interval coverage (prevalence only)` = sprintf("%.2f", coverage_latent)),
           "tableS_cv_metrics", title = "Supplementary Table. Ten-fold cross-validation of the spatio-temporal model",
           note = paste("Held-out clusters predicted from models fitted to the remaining folds.",
                        "Predictive intervals include binomial sampling variation given the number of children in each cluster;",
                        "credible intervals for the underlying prevalence are expected to under-cover observed cluster proportions.", cap))
lab_m <- met |> mutate(txt = sprintf("r = %.2f, p %s\nRMSE = %.1f pp", r, ifelse(p < 0.001, "< 0.001", paste("=", signif(p, 2))), rmse))
p23 <- ggplot(cv, aes(pred_mean * 100, obs_prev * 100)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
  geom_point(aes(size = n), alpha = 0.35, colour = "#2166AC", stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#B2182B", linewidth = 0.5) +
  geom_text(data = lab_m, aes(x = 2, y = 97, label = txt), inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.6) +
  facet_wrap(~round, nrow = 1) + coord_equal(xlim = c(0, 100), ylim = c(0, 100)) +
  scale_size_continuous(range = c(0.5, 2.5), name = "Children in cluster") +
  labs(x = "Predicted prevalence, held-out (%)", y = "Observed prevalence (%)",
       title = "Cross-validated predicted vs observed prevalence of severe child food poverty") + theme_paper()
# Region-level validation: few children aged 6-23 months per cluster (often 3-6)
# make cluster-level comparisons noisy, so also pool held-out predictions by region.
an_r <- readRDS(file.path(DIR_DER, "analytic.rds")) |> distinct(cluster_id, region)
cvr <- cv |> left_join(an_r, by = "cluster_id") |> group_by(round, region) |>
  summarise(obs = weighted.mean(obs_prev, n) * 100, pred = weighted.mean(pred_mean, n) * 100, n = sum(n), .groups = "drop")
met_r <- cvr |> group_by(round) |> summarise(r = cor(obs, pred), rmse = sqrt(weighted.mean((obs - pred)^2, n)))
p23b <- ggplot(cvr, aes(pred, obs)) + geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") +
  geom_point(aes(size = n), colour = "#2166AC", alpha = 0.7) +
  geom_text(aes(label = region), size = 2, vjust = -0.9, check_overlap = TRUE) +
  geom_text(data = met_r, aes(x = 2, y = 68, label = sprintf("r = %.2f\nRMSE = %.1f pp", r, rmse)), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = 2.6) +
  facet_wrap(~round, nrow = 1) + coord_equal(xlim = c(0, 70), ylim = c(0, 70)) +
  scale_size_continuous(range = c(1, 4), name = "Children in region") +
  labs(x = "Predicted prevalence, held-out (%)", y = "Observed prevalence (%)", title = "Region level") + theme_paper()
p23 <- (p23 + labs(title = "Cluster level")) / p23b +
  plot_annotation(title = "Cross-validated predicted vs observed prevalence of severe child food poverty", caption = cap)
save_fig(p23, "fig23_validation", w = 9, h = 8)
msg("spatial outputs done")
