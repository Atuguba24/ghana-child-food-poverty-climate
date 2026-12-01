# =============================================================================
# 07_main_models.R -- Main associations and effect modification
# Main model: weighted linear probability model, severe CFP ~ SPI-6 (per 1-SD
# drier) + temperature anomaly + covariates | district + round + interview month
# SEs clustered by survey cluster.
# Outputs:
#   tables/table2_main_models        unadjusted -> fully adjusted, + logit ORs
#   tables/table3_effect_modification
#   figures/fig12_dose_response      SPI-6 spline (difference vs SPI = 0)
#   figures/fig13_effect_modification forest plot of stratum-specific slopes
#   figures/fig14_categorical        drought / wet vs normal
#   derived/models_main.rds
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")
library(splines)

an <- readRDS(file.path(DIR_DER, "analytic.rds"))
COVS <- c("age_grp", "sex", "bord_c", "twin", "mage_c", "medu", "mocc", "media", "wealth",
          "hhsize", "residence", "ag_hh")
d <- an |> filter(round %in% MAIN_ROUNDS) |>
  filter(if_all(all_of(c("cfp_severe", "spi6", "t_anom6", COVS)), ~ !is.na(.x)))
msg("main analytic sample (complete cases):", nrow(d))
write.csv(d |> count(round), file.path(DIR_QC, "main_sample_n.csv"), row.names = FALSE)
cov_str <- paste(COVS, collapse = " + ")
FE <- "DISTRICT + round_f + int_month_f"
f_lpm <- function(lhs, rhs, fe = FE) as.formula(paste(lhs, "~", rhs, "|", fe))

# ---- 1. Model sequence --------------------------------------------------------------
m0 <- feols(cfp_severe ~ spi6_neg, data = d, weights = ~wt, cluster = ~cluster_id)
m1 <- feols(f_lpm("cfp_severe", "spi6_neg + t_anom6"), data = d, weights = ~wt, cluster = ~cluster_id)
m2 <- feols(f_lpm("cfp_severe", paste("spi6_neg + t_anom6 +", cov_str)), data = d, weights = ~wt, cluster = ~cluster_id)
m3 <- feols(f_lpm("cfp_severe", paste("spi6_cat + t_anom6 +", cov_str)), data = d, weights = ~wt, cluster = ~cluster_id)
m4 <- feglm(f_lpm("cfp_severe", paste("spi6_neg + t_anom6 +", cov_str)), data = d, weights = ~wt,
            cluster = ~cluster_id, family = binomial("logit"))
saveRDS(list(m0 = m0, m1 = m1, m2 = m2, m3 = m3, m4 = m4, data = d, covs = COVS),
        file.path(DIR_DER, "models_main.rds"))

# ---- 2. Table 2 ---------------------------------------------------------------------
row_lpm <- function(m, term) { r <- tidy_coef(m, term); if (is.null(r)) return("-")
  paste0(fmt_ci(r$est, r$lo, r$hi), "; p=", fmt_p(r$p)) }
row_or  <- function(m, term) { ct <- coeftable(m); if (!term %in% rownames(ct)) return("-")
  b <- ct[term, 1]; se <- ct[term, 2]
  paste0(fmt_ci(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se)), "; p=", fmt_p(ct[term, 4])) }
t2 <- data.frame(
  Exposure = c("SPI-6, per 1-SD decrease (drier)", "Drought (SPI-6 <= -1) vs normal", "Wet (SPI-6 >= 1) vs normal",
               "Temperature anomaly, per 1 degC", "Children (n)"),
  `Model 1: unadjusted` = c(row_lpm(m0, "spi6_neg"), "-", "-", "-", nobs(m0)),
  `Model 2: + fixed effects + temperature` = c(row_lpm(m1, "spi6_neg"), "-", "-", row_lpm(m1, "t_anom6"), nobs(m1)),
  `Model 3: fully adjusted (main)` = c(row_lpm(m2, "spi6_neg"), row_lpm(m3, "spi6_catDrought"),
                                       row_lpm(m3, "spi6_catWet"), row_lpm(m2, "t_anom6"), nobs(m2)),
  `Logistic, fully adjusted (OR)` = c(row_or(m4, "spi6_neg"), "-", "-", row_or(m4, "t_anom6"), nobs(m4)),
  check.names = FALSE)
save_table(t2, "table2_main_models",
  title = "Table 2. Association between climate anomalies before interview and severe child food poverty",
  note = paste("Linear probability models: percentage-point difference (95% CI). Models 2-3 include district, survey-round",
               "and interview-month fixed effects; Model 3 adds child, maternal and household covariates.",
               "SEs clustered by survey cluster; survey weights applied. Drought/wet estimates from a model with SPI-6 categories."))

# ---- 3. Dose-response (natural spline, 3 df) ----------------------------------------------
kn <- quantile(d$spi6, c(0.10, 0.50, 0.90)); bk <- range(d$spi6)
d$ns1 <- ns(d$spi6, knots = kn[2], Boundary.knots = kn[c(1, 3)])[, 1]
d$ns2 <- ns(d$spi6, knots = kn[2], Boundary.knots = kn[c(1, 3)])[, 2]
m5 <- feols(f_lpm("cfp_severe", paste("ns1 + ns2 + t_anom6 +", cov_str)), data = d, weights = ~wt, cluster = ~cluster_id)
grid <- seq(quantile(d$spi6, 0.01), quantile(d$spi6, 0.99), length.out = 100)
B  <- ns(grid, knots = kn[2], Boundary.knots = kn[c(1, 3)]); B0 <- ns(0, knots = kn[2], Boundary.knots = kn[c(1, 3)])
Bd <- sweep(as.matrix(B), 2, as.numeric(B0))
bet <- coef(m5)[c("ns1", "ns2")]; V <- vcov(m5)[c("ns1", "ns2"), c("ns1", "ns2")]
dr <- data.frame(spi6 = grid, est = as.numeric(Bd %*% bet) * 100,
                 se = sqrt(rowSums((Bd %*% V) * Bd)) * 100) |> mutate(lo = est - 1.96 * se, hi = est + 1.96 * se)
p12 <- ggplot(dr, aes(spi6, est)) +
  annotate("rect", xmin = -Inf, xmax = -1, ymin = -Inf, ymax = Inf, fill = "#F6E8C3", alpha = 0.6) +
  annotate("rect", xmin = 1, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#C7EAE5", alpha = 0.6) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey75") + geom_line(linewidth = 0.6) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_rug(data = d, aes(x = spi6), inherit.aes = FALSE, alpha = 0.15, length = unit(0.02, "npc")) +
  annotate("text", x = min(grid), y = max(dr$hi), label = "Drought", hjust = 0, size = 2.8, colour = "#8C510A") +
  annotate("text", x = max(grid), y = max(dr$hi), label = "Wet", hjust = 1, size = 2.8, colour = "#01665E") +
  labs(x = "SPI-6 in the month before interview", y = "Difference in probability of severe\nchild food poverty vs SPI-6 = 0 (pp)",
       title = "Rainfall anomaly and severe child food poverty",
       caption = "Natural cubic spline (knots at 10th, 50th, 90th percentiles); fully adjusted model with fixed effects; 95% CI.") +
  theme_paper()
save_fig(p12, "fig12_dose_response", w = 6, h = 4)

# ---- 4. Effect modification --------------------------------------------------------------
mods <- c(age_grp = "Child age (months)", wealth = "Wealth quintile", ag_hh = "Household livelihood",
          north = "Zone", residence = "Residence", sex = "Child sex")
em <- bind_rows(lapply(names(mods), function(v) {
  covs_v <- setdiff(COVS, v)
  rhs_s  <- paste0("i(", v, ", spi6_neg) + ", v, " + t_anom6 + ", paste(covs_v, collapse = " + "))
  ms <- feols(f_lpm("cfp_severe", rhs_s), data = d, weights = ~wt, cluster = ~cluster_id)
  # explicit interaction columns (level x SPI) for every non-reference level
  lv <- levels(factor(d[[v]])); dd <- d; ix <- character(0)
  for (L in lv[-1]) { nm <- paste0("ix_", make.names(L)); dd[[nm]] <- (dd[[v]] == L) * dd$spi6_neg; ix <- c(ix, nm) }
  rhs_i <- paste0("spi6_neg + ", paste(ix, collapse = " + "), " + ", v, " + t_anom6 + ", paste(covs_v, collapse = " + "))
  mi <- feols(f_lpm("cfp_severe", rhs_i), data = dd, weights = ~wt, cluster = ~cluster_id)
  p_int <- tryCatch(wald(mi, keep = "^ix_", print = FALSE)$p, error = function(e) NA)
  ct <- coeftable(ms); rn <- grep(paste0("^", v, "::"), rownames(ct), value = TRUE)
  data.frame(modifier = mods[[v]], level = sub(paste0("^", v, "::(.*):spi6_neg$"), "\\1", rn),
             est = ct[rn, 1] * 100, lo = (ct[rn, 1] - 1.96 * ct[rn, 2]) * 100,
             hi = (ct[rn, 1] + 1.96 * ct[rn, 2]) * 100,
             n = as.numeric(table(d[[v]])[sub(paste0("^", v, "::(.*):spi6_neg$"), "\\1", rn)]),
             p_interaction = p_int)
}))
em$modifier <- factor(em$modifier, mods)
t3 <- em |> transmute(Modifier = as.character(modifier), Level = level, n,
                      `pp per 1-SD drier (95% CI)` = fmt_ci(est, lo, hi),
                      `p for interaction` = ifelse(duplicated(Modifier), "", fmt_p(p_interaction)))
t3$Modifier[duplicated(t3$Modifier)] <- ""; rownames(t3) <- NULL
save_table(t3, "table3_effect_modification",
  title = "Table 3. Association between SPI-6 (per 1-SD decrease) and severe child food poverty, by subgroup",
  note = "Stratum-specific slopes from fully adjusted models with interaction terms; p for interaction from a Wald test.")
main_est <- tidy_coef(m2, "spi6_neg")
em$lab <- paste0(em$level, "  (n=", format(em$n, big.mark = ","), ")")
p13 <- ggplot(em, aes(est, fct_rev(factor(lab, unique(lab))))) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_vline(xintercept = main_est$est, linetype = 2, colour = "#B2182B", linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.25) +
  facet_grid(modifier ~ ., scales = "free_y", space = "free_y", switch = "y") +
  geom_text(data = em |> group_by(modifier) |> slice(1),
            aes(x = Inf, y = -Inf, label = paste0("p-int=", fmt_p(p_interaction))), hjust = 1.05, vjust = -0.6, size = 2.4) +
  labs(x = "Change in probability of severe child food poverty per 1-SD drier SPI-6 (pp)", y = NULL,
       title = "Who is most affected by rainfall deficits?", caption = "Dashed line: overall estimate.") +
  theme_paper() + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold"))
save_fig(p13, "fig13_effect_modification", w = 7, h = 6.5)

# ---- 5. Categorical exposure figure ---------------------------------------------------------
ce <- bind_rows(tidy_coef(m3, "spi6_catDrought", label = "Drought (SPI-6 <= -1)"),
                tidy_coef(m3, "spi6_catWet", label = "Wet (SPI-6 >= 1)"))
ce <- rbind(data.frame(model = "Normal (reference)", term = "", est = 0, lo = 0, hi = 0, p = NA, n = NA), ce)
ce$model <- factor(ce$model, ce$model)
p14 <- ggplot(ce, aes(model, est, colour = model)) + geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.4) +
  scale_colour_manual(values = c("grey40", "#8C510A", "#01665E"), guide = "none") +
  labs(x = NULL, y = "Difference in severe child food poverty (pp)", title = "Drought and wet conditions vs normal rainfall") +
  theme_paper()
save_fig(p14, "fig14_categorical", w = 5, h = 3.5)

print(t2[, 1:4]); print(t3)
msg("main models done")
