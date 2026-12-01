# =============================================================================
# 08_sensitivity.R -- Sensitivity analyses, placebo test, lag-lead profile,
#                     secondary outcomes, 2003 harmonised analysis, multilevel
# Outputs:
#   tables/tableS_sensitivity, tables/tableS_secondary_outcomes, tables/tableS_multilevel
#   figures/fig15_sensitivity_forest, figures/fig16_lag_lead
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

mm <- readRDS(file.path(DIR_DER, "models_main.rds"))
d <- mm$data; COVS <- mm$covs; cov_str <- paste(COVS, collapse = " + ")
an <- readRDS(file.path(DIR_DER, "analytic.rds"))
FE <- "DISTRICT + round_f + int_month_f"
fit <- function(lhs = "cfp_severe", x = "spi6_neg", data = d, fe = FE, w = ~wt, covs = cov_str, extra = "") {
  f <- as.formula(paste(lhs, "~", x, "+ t_anom6 +", covs, extra, "|", fe))
  feols(f, data = data, weights = w, cluster = ~cluster_id)
}
neg <- function(df, v) { df[[paste0(v, "_neg")]] <- -df[[v]]; df }

# ---- 1. Sensitivity specifications (all: pp per 1-SD drier) ---------------------------
d <- d |> neg("spi3") |> neg("spi12") |> neg("spi6_lag2") |> neg("spi6_lag3") |> neg("spi6_r10") |> neg("spi6_lead")
d$round_num <- as.numeric(as.character(d$round))
specs <- list(
  list("Main analysis (SPI-6, lag 1)",              "A. Main", fit()),
  list("SPI-3",                                     "B. Exposure window", fit(x = "spi3_neg")),
  list("SPI-12",                                    "B. Exposure window", fit(x = "spi12_neg")),
  list("SPI-6, lag 2 months",                       "B. Exposure window", fit(x = "spi6_lag2_neg")),
  list("SPI-6, lag 3 months",                       "B. Exposure window", fit(x = "spi6_lag3_neg")),
  list("10 km buffer for rural clusters",           "C. Exposure measurement", fit(x = "spi6_r10_neg")),
  list("Excluding 2008",                            "D. Sample", fit(data = filter(d, round != 2008))),
  list("Excluding 2014",                            "D. Sample", fit(data = filter(d, round != 2014))),
  list("Excluding 2022",                            "D. Sample", fit(data = filter(d, round != 2022))),
  list("Rural clusters only",                       "D. Sample", fit(data = filter(d, residence == "Rural"),
                                                                    covs = paste(setdiff(COVS, "residence"), collapse = " + "))),
  list("Region instead of district fixed effects",  "E. Model", fit(fe = "region + round_f + int_month_f")),
  list("District-specific linear time trends",      "E. Model", fit(fe = "DISTRICT[round_num] + round_f + int_month_f")),
  list("Unweighted",                                "E. Model", fit(w = NULL)),
  list("No temperature adjustment",                 "E. Model", feols(as.formula(paste("cfp_severe ~ spi6_neg +", cov_str, "|", FE)),
                                                                     data = d, weights = ~wt, cluster = ~cluster_id)),
  list("Placebo: SPI-6 in the 6 months AFTER interview", "F. Falsification", fit(x = "spi6_lead_neg"))
)
sens <- bind_rows(lapply(specs, function(s) {
  term <- all.vars(formula(s[[3]], lhs = 0))[1]
  r <- tidy_coef(s[[3]], names(coef(s[[3]]))[1]); r$model <- s[[1]]; r$group <- s[[2]]; r }))

# 2003 harmonised 7-group analysis (adds a fourth round)
d7 <- an |> filter(if_all(all_of(c("cfp7_severe", "spi6", "t_anom6", setdiff(COVS, "ag_hh"))), ~ !is.na(.x)))
m7 <- feols(as.formula(paste("cfp7_severe ~ spi6_neg + t_anom6 +", paste(setdiff(COVS, "ag_hh"), collapse = " + "), "+ ag_hh |", FE)),
            data = d7, weights = ~wt, cluster = ~cluster_id)
m7b <- feols(as.formula(paste("cfp7_severe ~ spi6_neg + t_anom6 +", cov_str, "|", FE)), data = d, weights = ~wt, cluster = ~cluster_id)
sens <- bind_rows(sens,
  tidy_coef(m7b, "spi6_neg", label = "7-group harmonised outcome, 2008-2022") |> mutate(group = "G. Harmonised outcome"),
  tidy_coef(m7,  "spi6_neg", label = "7-group harmonised outcome, 2003-2022") |> mutate(group = "G. Harmonised outcome"))
sens$model <- factor(sens$model, rev(sens$model))

ts <- sens |> transmute(Group = group, Analysis = as.character(model), n,
                        `pp per 1-SD drier (95% CI)` = fmt_ci(est, lo, hi), p = fmt_p(p))
save_table(ts, "tableS_sensitivity",
  title = "Supplementary Table. Sensitivity analyses: association between SPI (per 1-SD decrease) and severe child food poverty",
  note = "All models fully adjusted with district, round and interview-month fixed effects unless stated; SEs clustered by survey cluster.")

main <- sens$est[1]
p15 <- ggplot(sens, aes(est, model, colour = group == "F. Falsification")) +
  geom_vline(xintercept = 0, linewidth = 0.3) + geom_vline(xintercept = main, linetype = 2, colour = "#B2182B", linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.25) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "#2166AC"), guide = "none") +
  labs(x = "Change in probability of severe child food poverty per 1-SD drier (pp, 95% CI)", y = NULL,
       title = "Robustness of the rainfall-food poverty association", caption = "Dashed line: main estimate.") +
  theme_paper() + theme(strip.text.y = element_text(angle = 0, hjust = 0))
save_fig(p15, "fig15_sensitivity_forest", w = 8, h = 7)

# ---- 2. Lag-lead profile ---------------------------------------------------------------
# SPI-6 ending k months relative to the interview month (k<0 before; k>=6 means the
# whole 6-month window lies after the interview = placebo).
ks <- -12:12
ll <- bind_rows(lapply(ks, function(k) {
  v <- paste0("spi6_e", ifelse(k < 0, paste0("m", -k), k))
  dd <- d; dd$x_neg <- -dd[[v]]
  r <- tidy_coef(fit(x = "x_neg", data = dd), "x_neg"); r$k <- k; r }))
ll$window <- case_when(ll$k <= -1 ~ "Window ends before interview",
                       ll$k <= 5 ~ "Window overlaps interview month",
                       TRUE ~ "Window entirely after interview (placebo)")
p16 <- ggplot(ll, aes(k, est, colour = window)) +
  geom_hline(yintercept = 0, linewidth = 0.3) + geom_vline(xintercept = -0.5, linetype = 3) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.2) +
  scale_colour_manual(values = c(`Window ends before interview` = "#B2182B",
                                 `Window overlaps interview month` = "grey55",
                                 `Window entirely after interview (placebo)` = "#2166AC"),
                      breaks = c("Window ends before interview", "Window overlaps interview month",
                                 "Window entirely after interview (placebo)"), name = NULL) +
  scale_x_continuous(breaks = seq(-12, 12, 2)) +
  labs(x = "End month of the 6-month SPI window, relative to interview month (0 = interview month)",
       y = "pp per 1-SD drier (95% CI)", title = "Timing of rainfall anomalies relative to the dietary recall") +
  theme_paper() + guides(colour = guide_legend(nrow = 1))
save_fig(p16, "fig16_lag_lead", w = 8, h = 3.8)
write.csv(ll, file.path(DIR_TAB, "tableS_lag_lead.csv"), row.names = FALSE)

# ---- 3. Secondary outcomes -------------------------------------------------------------
sec <- bind_rows(
  tidy_coef(fit(lhs = "cfp_moderate"), "spi6_neg", label = "Moderate child food poverty (3-4 groups), pp"),
  tidy_coef(fit(lhs = "cfp_any"), "spi6_neg", label = "Any child food poverty (0-4 groups), pp"),
  tidy_coef(fit(lhs = "dds8"), "spi6_neg", scale = 1, label = "Dietary diversity score (groups, 0-8)"))
fg <- c(grains_roots = "Grains, roots, tubers", legumes_nuts = "Pulses, nuts, seeds", dairy = "Dairy",
        flesh = "Flesh foods", eggs = "Eggs", vita_fv = "Vitamin A-rich fruit & veg", other_fv = "Other fruit & veg")
fgr <- bind_rows(lapply(names(fg), function(v) {
  dd <- d; dd[[v]] <- replace(dd[[v]], is.na(dd[[v]]), 0)
  tidy_coef(fit(lhs = v, data = dd), "spi6_neg", label = paste("Consumed:", fg[[v]]))}))
sec <- bind_rows(sec, fgr)
save_table(sec |> transmute(Outcome = model, n, `Estimate per 1-SD drier (95% CI)` = fmt_ci(est, lo, hi), p = fmt_p(p)),
           "tableS_secondary_outcomes",
           title = "Supplementary Table. Secondary outcomes and individual food groups",
           note = "Percentage points except the dietary diversity score (number of groups). Fully adjusted fixed-effects models.")
p17 <- ggplot(fgr, aes(est, fct_reorder(sub("Consumed: ", "", model), est))) +
  geom_vline(xintercept = 0, linewidth = 0.3) + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.25) +
  labs(x = "Change in probability of consuming the food group per 1-SD drier SPI-6 (pp)", y = NULL,
       title = "Which food groups drop out after dry spells?") + theme_paper()
save_fig(p17, "fig17_food_groups_effect", w = 6.5, h = 3.6)

# ---- 4. Multilevel comparison model (random intercepts: district, cluster) --------------------
if (requireNamespace("lme4", quietly = TRUE)) {
  f_ml <- as.formula(paste("cfp_severe ~ spi6_neg + t_anom6 +", cov_str, "+ round_f + int_month_f + (1|DISTRICT) + (1|cluster_id)"))
  ml <- lme4::glmer(f_ml, data = d, family = binomial, control = lme4::glmerControl(optimizer = "bobyqa"), nAGQ = 0)
  vc <- as.data.frame(lme4::VarCorr(ml)); v_d <- vc$vcov[vc$grp == "DISTRICT"]; v_c <- vc$vcov[vc$grp == "cluster_id"]
  b <- lme4::fixef(ml)["spi6_neg"]; se <- sqrt(diag(as.matrix(vcov(ml))))["spi6_neg"]
  mor <- function(v) exp(sqrt(2 * v) * qnorm(0.75))
  tml <- data.frame(Quantity = c("OR per 1-SD drier SPI-6 (95% CI)", "District variance", "Cluster variance",
                                 "ICC, district", "ICC, district + cluster", "Median odds ratio, district",
                                 "Median odds ratio, cluster", "Children (n)"),
                    Value = c(fmt_ci(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se)), sprintf("%.3f", v_d), sprintf("%.3f", v_c),
                              sprintf("%.3f", v_d / (v_d + v_c + pi^2 / 3)), sprintf("%.3f", (v_d + v_c) / (v_d + v_c + pi^2 / 3)),
                              sprintf("%.2f", mor(v_d)), sprintf("%.2f", mor(v_c)), nobs(ml)))
  save_table(tml, "tableS_multilevel", title = "Supplementary Table. Multilevel logistic model (unweighted)",
             note = "Random intercepts for district and cluster; fixed effects for survey round and interview month; all covariates.")
}
print(ts)
msg("sensitivity done")
