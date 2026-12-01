# =============================================================================
# 08b_secondary_placebo.R -- Placebo and lag-lead checks for the two secondary
# outcomes that showed an association: dietary diversity score (0-8) and any
# child food poverty (0-4 groups). Same specification as the main model.
# Outputs: tables/tableS_secondary_placebo.csv, figures/figS16_lag_lead_secondary
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

mm <- readRDS(file.path(DIR_DER, "models_main.rds"))
d <- mm$data; cov_str <- paste(mm$covs, collapse = " + ")
FE <- "DISTRICT + round_f + int_month_f"
win <- function(k) paste0("spi6_e", ifelse(k < 0, paste0("m", -k), k))   # window ending k months from interview

fit1 <- function(lhs, k) {
  x <- win(k); d$x_neg <- -d[[x]]                                       # + = drier
  m <- feols(as.formula(paste(lhs, "~ x_neg + t_anom6 +", cov_str, "|", FE)),
             data = d, weights = ~wt, cluster = ~cluster_id)
  sc <- if (lhs == "dds8") 1 else 100
  r <- tidy_coef(m, "x_neg", scale = sc); r$k <- k; r$outcome <- lhs; r
}

outs <- c(dds8 = "Dietary diversity score (groups)", cfp_any = "Any child food poverty (pp)")
ll <- bind_rows(lapply(names(outs), function(o) bind_rows(lapply(-12:12, function(k) fit1(o, k))))) |>
  mutate(window = case_when(k < 0 ~ "Window ends before interview",
                            k < 6 ~ "Window overlaps interview month",
                            TRUE  ~ "Window entirely after interview (placebo)"),
         outcome_lab = outs[outcome])

# Summary table: main window (k = -1) against the placebo windows (k = 6..12)
tab <- ll |> group_by(outcome_lab) |> summarise(
  `Main window (ends 1 month before)` = fmt_ci(est[k == -1], lo[k == -1], hi[k == -1]),
  `p (main)` = fmt_p(p[k == -1]),
  `Placebo windows: range of estimates` = sprintf("%.2f to %.2f", min(est[k >= 6]), max(est[k >= 6])),
  `Placebo windows with p < 0.05` = sprintf("%d of %d", sum(p[k >= 6] < 0.05), sum(k >= 6)),
  `Pre-interview windows with p < 0.05` = sprintf("%d of %d", sum(p[k < 0] < 0.05), sum(k < 0)))
print(tab)
write.csv(tab, file.path(DIR_TAB, "tableS_secondary_placebo.csv"), row.names = FALSE)
write.csv(ll, file.path(DIR_TAB, "tableS_lag_lead_secondary.csv"), row.names = FALSE)

p <- ggplot(ll, aes(k, est, colour = window)) +
  geom_hline(yintercept = 0, linewidth = 0.3) + geom_vline(xintercept = -0.5, linetype = 3) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.25) +
  facet_wrap(~outcome_lab, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c(`Window ends before interview` = "#B2182B",
                                 `Window overlaps interview month` = "grey55",
                                 `Window entirely after interview (placebo)` = "#2166AC"), name = NULL) +
  labs(x = "End month of the 6-month SPI window, relative to interview month (0 = interview month)",
       y = "Change per 1-SD drier (95% CI)",
       title = "Timing check for the secondary outcomes") +
  theme_paper() + theme(legend.position = "bottom")
save_fig(p, "figS16_lag_lead_secondary", w = 8, h = 6)
msg("secondary placebo checks done")
