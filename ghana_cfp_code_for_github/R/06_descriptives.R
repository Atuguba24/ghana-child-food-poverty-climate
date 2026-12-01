# =============================================================================
# 06_descriptives.R -- Table 1, descriptive figures and observed maps
# Figures (output/figures):
#   fig01_flowchart            STROBE participant flow
#   fig02_prevalence_trend     severe / moderate / any CFP by round (95% CI)
#   fig03_food_groups          % consuming each food group, by round
#   fig04_dds_distribution     dietary diversity score distribution
#   fig05_region_round         severe CFP by region and round (95% CI)
#   fig06_gradients            severe CFP by age, wealth, residence, livelihood
#   fig07_observed_maps        observed cluster prevalence of severe CFP (2008-2022)
#   figS07_observed_map_2003   same for 2003 (harmonised 7-group score; supplement)
#   fig08_interview_months     fieldwork timing by round
#   fig09_spi_exposure         SPI-6 distribution + cluster SPI-6 maps
#   fig10_spi_timeseries       national SPI-6, 2000-2023, fieldwork shaded
#   fig11_temp_anomaly         distribution of 6-month temperature anomaly
# Tables (output/tables): table1_characteristics, tableS_prevalence_by_round
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

an  <- readRDS(file.path(DIR_DER, "analytic.rds"))
bnd <- readRDS(file.path(DIR_DER, "boundaries.rds"))
cl  <- readRDS(file.path(DIR_DER, "clusters.rds"))
main <- an |> filter(round %in% MAIN_ROUNDS)
bb  <- st_bbox(bnd$country)

des_main <- svydesign(ids = ~cluster_id, strata = ~strata_id, weights = ~wt, data = main, nest = TRUE)
des_all  <- svydesign(ids = ~cluster_id, strata = ~strata_id, weights = ~wt, data = an, nest = TRUE)

# ---- Fig 1: flow chart ----------------------------------------------------------------
flow <- read.csv(file.path(DIR_QC, "sample_flow.csv"))
final <- an |> count(round, name = "analytic")
flow <- left_join(flow, final, by = "round")
steps <- c("KR records (children born in last 5 years)", "Alive at interview", "Living with mother",
           "Youngest child <24 months", "Aged 6-23 months", "Any 24-h dietary recall data",
           "Cluster with valid GPS coordinates (analytic sample)")
fl <- flow |> select(round, kr_records, alive, with_mother, youngest_lt24, age_6_23, any_diet_data, analytic) |>
  pivot_longer(-round, names_to = "step", values_to = "n") |>
  mutate(step_i = as.integer(factor(step, levels = c("kr_records", "alive", "with_mother", "youngest_lt24",
                                                    "age_6_23", "any_diet_data", "analytic"))),
         label = steps[step_i])
lab_df <- fl |> group_by(step_i, label) |>
  summarise(txt = paste0(label[1], "\n", paste(sprintf("%d: %s", round, format(n, big.mark = ",")), collapse = "   ")), .groups = "drop")
p1 <- ggplot(lab_df, aes(x = 0, y = -step_i)) +
  geom_segment(data = lab_df[-nrow(lab_df), ], aes(x = 0, xend = 0, y = -step_i - 0.25, yend = -step_i - 0.72),
               arrow = arrow(length = unit(0.15, "cm")), colour = "grey40") +
  do.call(geom_label, c(list(mapping = aes(label = txt), size = 2.6, label.padding = unit(0.3, "lines"),
                             fill = c(rep("white", nrow(lab_df) - 1), "#DEEBF7")),
                        # border width argument was renamed in ggplot2 3.5.0
                        if (utils::packageVersion("ggplot2") >= "3.5.0") list(linewidth = 0.3) else list(label.size = 0.3))) +
  xlim(-1, 1) + theme_void() +
  labs(title = "Selection of the analytic sample, by survey round",
       caption = "2003 enters only the harmonised seven-group sensitivity analysis.") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
        plot.caption = element_text(hjust = 0.5, size = 8),
        plot.margin = margin(10, 15, 10, 15))
save_fig(p1, "fig01_flowchart", w = 6.5, h = 6)

# ---- Table 1 -----------------------------------------------------------------------------
vars <- c("age_grp", "sex", "bord_c", "mage_c", "medu", "mocc", "media", "wealth", "residence",
          "ag_hh", "north", "spi6_cat")
labs <- c("Child age (months)", "Child sex", "Birth order", "Maternal age (years)", "Maternal education",
          "Maternal occupation", "Weekly media exposure", "Household wealth quintile", "Residence",
          "Household agricultural livelihood", "Zone", "SPI-6 before interview")
t1 <- desc_table(an, vars, labs)
nrow_n <- an |> count(round)
hdr <- c("Characteristic", "Level", paste0(nrow_n$round, " (n=", format(nrow_n$n, big.mark = ","), ")"))
names(t1) <- hdr
cont <- an |> group_by(round) |> summarise(
  dds = sprintf("%.2f (%.2f)", weighted.mean(coalesce(dds8, dds7), wt), sd(coalesce(dds8, dds7))),
  t = sprintf("%.2f (%.2f)", weighted.mean(t_anom6, wt), sd(t_anom6)),
  s = sprintf("%.2f (%.2f)", weighted.mean(spi6, wt), sd(spi6)))
add <- data.frame(a = c("Dietary diversity score, mean (SD)*", "SPI-6, mean (SD)", "Temperature anomaly (degC), mean (SD)"),
                  b = "", rbind(cont$dds, cont$s, cont$t))
names(add) <- hdr
# outcome rows: unweighted n with the outcome (weighted %); 8-group outcomes are not defined for 2003
out_row <- function(v, lab) {
  r <- an |> group_by(round) |>
    summarise(txt = if (all(is.na(.data[[v]])) || (v != "cfp7_severe" && all(is.na(dds8)))) "-" else
      sprintf("%s (%.1f)", format(sum(.data[[v]] == 1, na.rm = TRUE), big.mark = ","),
              100 * weighted.mean(.data[[v]], wt, na.rm = TRUE)))
  setNames(data.frame(lab, "", t(r$txt)), hdr)
}
outc <- rbind(setNames(data.frame("Child food poverty (outcome)", "", t(rep("", nrow(nrow_n)))), hdr),
              out_row("cfp_severe", "Severe (0-2 of 8 groups)"),
              out_row("cfp_moderate", "Moderate (3-4 of 8 groups)"),
              out_row("cfp_any", "Any (0-4 of 8 groups)"),
              out_row("cfp7_severe", "Severe, harmonised 7-group score (0-2 groups)"))
outc[-1, 2] <- outc[-1, 1]; outc[-1, 1] <- ""
t1 <- rbind(t1, outc, add)
save_table(t1, "table1_characteristics",
           title = "Table 1. Characteristics of children aged 6-23 months, by survey round",
           note = paste("Values are unweighted n (survey-weighted %), unless stated; n are unweighted counts and percentages are survey-weighted.",
                        "*Eight-group score for 2008-2022; seven-group harmonised score for 2003. SPI-6: drought <= -1, wet >= 1."))

# ---- Prevalence by round (Fig 2) ------------------------------------------------------------
prev <- bind_rows(lapply(c(cfp_severe = "Severe (0-2 groups)", cfp_moderate = "Moderate (3-4 groups)",
                           cfp_any = "Any (0-4 groups)") |> names(), function(v) {
  r <- svy_prop(des_main, v, "round"); r$outcome <- v; r }))
prev$outcome <- factor(prev$outcome, c("cfp_severe", "cfp_moderate", "cfp_any"),
                       c("Severe (0-2 groups)", "Moderate (3-4 groups)", "Any (0-4 groups)"))
p7 <- svy_prop(des_all, "cfp7_severe", "round") |> mutate(outcome = "Severe, harmonised 7-group (incl. 2003)")
write.csv(bind_rows(prev, p7), file.path(DIR_TAB, "tableS_prevalence_by_round.csv"), row.names = FALSE)
p2 <- ggplot(prev, aes(factor(round), est * 100, fill = factor(round))) +
  geom_col(width = 0.65) + geom_errorbar(aes(ymin = ci_l * 100, ymax = ci_u * 100), width = 0.18, linewidth = 0.4) +
  geom_text(aes(y = ci_u * 100 + 2.5, label = sprintf("%.1f", est * 100)), size = 2.6) +
  facet_wrap(~outcome) + scale_fill_manual(values = ROUND_COLS, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Weighted prevalence (%)", title = "Child food poverty among children aged 6-23 months, Ghana") +
  theme_paper()
save_fig(p2, "fig02_prevalence_trend", w = 7.5, h = 3.4)

# ---- Fig 3: food groups -----------------------------------------------------------------------
fg <- c(bm = "Breastmilk", grains_roots = "Grains, roots, tubers", legumes_nuts = "Pulses, nuts, seeds",
        dairy = "Dairy", flesh = "Flesh foods", eggs = "Eggs", vita_fv = "Vitamin A-rich fruit & veg",
        other_fv = "Other fruit & veg")
fgd <- bind_rows(lapply(names(fg), function(v) { r <- svy_prop(des_main, v, "round"); r$group <- fg[[v]]; r }))
fgd$group <- factor(fgd$group, rev(fg))
p3 <- ggplot(fgd, aes(est * 100, group, colour = factor(round))) +
  geom_pointrange(aes(xmin = ci_l * 100, xmax = ci_u * 100), position = position_dodge(width = 0.6), size = 0.25) +
  scale_colour_manual(values = ROUND_COLS, name = "Survey round") +
  labs(x = "Children consuming the food group in the previous 24 h (%)", y = NULL,
       title = "Food groups consumed by children aged 6-23 months") + theme_paper()
save_fig(p3, "fig03_food_groups", w = 6.5, h = 4.5)

# ---- Fig 4: DDS distribution -----------------------------------------------------------------
dd <- main |> group_by(round, dds8) |> summarise(w = sum(wt)) |> group_by(round) |> mutate(pct = 100 * w / sum(w))
p4 <- ggplot(dd, aes(factor(dds8), pct, fill = dds8 <= 2)) + geom_col(width = 0.75) +
  facet_wrap(~round, nrow = 1) +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey65"), labels = c("3-8 groups", "0-2 groups (severe)"), name = NULL) +
  labs(x = "Number of food groups (of 8)", y = "Children (%)", title = "Dietary diversity score by survey round") + theme_paper()
save_fig(p4, "fig04_dds_distribution", w = 7.5, h = 3.2)

# ---- Fig 5: region x round -------------------------------------------------------------------
rr <- svy_prop(des_main, "cfp_severe", c("round", "region"))
ord <- rr |> group_by(region) |> summarise(m = mean(est)) |> arrange(m) |> pull(region)
p5 <- ggplot(rr, aes(est * 100, factor(region, ord), colour = factor(round))) +
  geom_pointrange(aes(xmin = pmax(ci_l, 0) * 100, xmax = ci_u * 100), position = position_dodge(width = 0.6), size = 0.25) +
  scale_colour_manual(values = ROUND_COLS, name = "Survey round") +
  labs(x = "Severe child food poverty (%)", y = NULL, title = "Severe child food poverty by region",
       caption = "2022 regions recoded to the ten pre-2018 regions.") + theme_paper()
save_fig(p5, "fig05_region_round", w = 6.5, h = 4.8)

# ---- Fig 6: gradients ---------------------------------------------------------------------------
gr <- bind_rows(
  svy_prop(des_main, "cfp_severe", c("round", "age_grp")) |> rename(level = age_grp) |> mutate(dim = "Child age (months)"),
  svy_prop(des_main, "cfp_severe", c("round", "wealth")) |> rename(level = wealth) |> mutate(dim = "Wealth quintile"),
  svy_prop(des_main, "cfp_severe", c("round", "residence")) |> rename(level = residence) |> mutate(dim = "Residence"),
  svy_prop(des_main, "cfp_severe", c("round", "ag_hh")) |> rename(level = ag_hh) |> mutate(dim = "Household livelihood"))
gr$level <- factor(gr$level, unique(gr$level))
p6 <- ggplot(gr, aes(level, est * 100, colour = factor(round), group = factor(round))) +
  geom_line(position = position_dodge(width = 0.4), linewidth = 0.4) +
  geom_pointrange(aes(ymin = pmax(ci_l, 0) * 100, ymax = ci_u * 100), position = position_dodge(width = 0.4), size = 0.2) +
  facet_wrap(~dim, scales = "free_x", nrow = 1) + scale_colour_manual(values = ROUND_COLS, name = "Survey round") +
  labs(x = NULL, y = "Severe child food poverty (%)", title = "Gradients in severe child food poverty") +
  theme_paper() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig(p6, "fig06_gradients", w = 9, h = 3.8)

# ---- Fig 7: observed cluster prevalence maps (cf. Burkina Faso Figs 2-4) ---------------------------
obs <- an |> group_by(round, cluster_id, lon, lat) |>
  summarise(n = n(), prev = 100 * weighted.mean(cfp7_severe * (round == 2003) + coalesce(cfp_severe, 0L) * (round != 2003), wt)) |>
  ungroup() |> mutate(prev_cat = cut(prev, c(-0.1, 10, 20, 30, 40, 50, 100),
                                     labels = c("0-10", "10-20", "20-30", "30-40", "40-50", "50-100")))
obs_map <- function(dat, title, ncol_facets) {
  ggplot() +
    geom_sf(data = bnd$regions, fill = "grey97", colour = "grey55", linewidth = 0.25) +
    geom_point(data = dat, aes(lon, lat, fill = prev_cat, size = n), shape = 21, colour = "grey20", stroke = 0.15, alpha = 0.9) +
    facet_wrap(~round, nrow = 1, labeller = labeller(round = function(x) ifelse(x == "2003", "2003 (7-group score)", x))) +
    scale_fill_brewer(palette = "YlOrRd", name = "Observed severe CFP (%)", drop = FALSE) +
    scale_size_continuous(range = c(0.4, 2.2), name = "Children in cluster") +
    coord_sf(expand = FALSE) + map_furniture(bb) +
    labs(title = title, caption = "Each circle is a survey cluster (displaced location).") + theme_map() +
    theme(plot.title = element_text(face = "bold", size = 11, margin = margin(b = 12)),
          strip.text = element_text(face = "bold", margin = margin(t = 4, b = 4))) +
    guides(fill = guide_legend(nrow = 1, override.aes = list(size = 3)), size = guide_legend(nrow = 1))
}
p7m <- obs_map(filter(obs, round %in% MAIN_ROUNDS), "Observed prevalence of severe child food poverty by survey cluster")
save_fig(p7m, "fig07_observed_maps", w = 8.5, h = 5.4)
pS7 <- obs_map(filter(obs, round == 2003), "Observed severe child food poverty by cluster, 2003 (harmonised score)")
save_fig(pS7, "figS07_observed_map_2003", w = 4.5, h = 5.6)

# ---- Fig 8: interview months ---------------------------------------------------------------------
im <- an |> count(round, int_date) |> arrange(int_date) |>
  mutate(mon = factor(format(int_date, "%b %Y"), levels = unique(format(int_date, "%b %Y"))))
p8 <- ggplot(im, aes(mon, n, fill = factor(round))) + geom_col(width = 0.7) +
  facet_wrap(~round, scales = "free_x", nrow = 1) + scale_fill_manual(values = ROUND_COLS, guide = "none") +
  labs(x = "Month of interview", y = "Children", title = "Timing of fieldwork by survey round") +
  theme_paper() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p8, "fig08_interview_months", w = 8, h = 3)

# ---- Fig 9: SPI-6 exposure ---------------------------------------------------------------------
an_main <- filter(an, round %in% MAIN_ROUNDS)
p9a <- ggplot(an_main, aes(spi6, fill = factor(round))) +
  geom_histogram(binwidth = 0.25, colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = c(-1, 1), linetype = 2, linewidth = 0.3) +
  facet_wrap(~round, nrow = 1) + scale_fill_manual(values = ROUND_COLS, guide = "none") +
  labs(x = "SPI-6 in the month before interview", y = "Children") + theme_paper()
spi_cl <- an_main |> distinct(round, cluster_id, lon, lat, spi6)
p9b <- ggplot() + geom_sf(data = bnd$regions, fill = "grey97", colour = "grey55", linewidth = 0.25) +
  geom_point(data = spi_cl, aes(lon, lat, colour = spi6), size = 0.9) +
  facet_wrap(~round, nrow = 1) +
  scale_colour_gradient2(low = "#8C510A", mid = "grey92", high = "#01665E", midpoint = 0, limits = c(-2.5, 2.5),
                         oob = squish, name = "SPI-6 (drier <- -> wetter)") +
  coord_sf(expand = FALSE) + map_furniture(bb) + theme_map()
p9 <- (p9a / p9b) + plot_layout(heights = c(1, 1.6)) +
  plot_annotation(title = "Rainfall anomaly (SPI-6) before interview", tag_levels = "A")
save_fig(p9, "fig09_spi_exposure", w = 8.5, h = 7)

# ---- Fig 10: national SPI-6 time series with fieldwork shaded -----------------------------------
spi <- readRDS(file.path(DIR_DER, "spi_long.rds"))
nat <- spi |> filter(date >= as.Date("2000-01-01")) |> group_by(date) |>
  summarise(m = mean(spi6, na.rm = TRUE), lo = quantile(spi6, 0.1, na.rm = TRUE), hi = quantile(spi6, 0.9, na.rm = TRUE))
fw <- an |> group_by(round) |> summarise(start = min(int_date), end = max(int_date) %m+% months(1))
p10 <- ggplot(nat, aes(date, m)) +
  geom_rect(data = fw, aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "#FDD49E", alpha = 0.7) +
  geom_text(data = fw, aes(x = start, y = max(nat$hi) + 0.2, label = paste0("GDHS ", round)), inherit.aes = FALSE, size = 2.4, hjust = 0) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey80") + geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_line(linewidth = 0.35) +
  labs(x = NULL, y = "SPI-6 (mean across clusters;\nband = 10th-90th percentile)",
       title = "Rainfall anomalies in Ghana and survey fieldwork periods") + theme_paper()
save_fig(p10, "fig10_spi_timeseries", w = 8, h = 3.2)

# ---- Fig 11: temperature anomaly --------------------------------------------------------------------
p11 <- ggplot(an, aes(factor(round), t_anom6, fill = factor(round))) +
  geom_violin(alpha = 0.6, linewidth = 0.2) + geom_boxplot(width = 0.12, outlier.size = 0.3, linewidth = 0.3) +
  scale_fill_manual(values = ROUND_COLS, guide = "none") + geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) +
  labs(x = NULL, y = "Mean temperature anomaly over 6 months\nbefore interview (degC, vs 1991-2020)",
       title = "Temperature anomaly at interview") + theme_paper()
save_fig(p11, "fig11_temp_anomaly", w = 5, h = 3.4)
msg("descriptives done")
