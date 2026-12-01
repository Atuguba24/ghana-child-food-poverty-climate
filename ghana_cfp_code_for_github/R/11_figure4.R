# =============================================================================
# 11_figure4.R -- Figure 4 for the paper: timing of rainfall anomalies relative to
# the dietary recall, for the primary outcome and the two secondary outcomes.
# Reads the saved lag-lead tables from scripts 08 and 08b (no models are refitted).
# Output: figures/fig04_lag_lead_combined (.png and .pdf)
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")
library(patchwork)

prim <- read.csv(file.path(DIR_TAB, "tableS_lag_lead.csv")) |>
  mutate(outcome = "cfp_severe")
sec  <- read.csv(file.path(DIR_TAB, "tableS_lag_lead_secondary.csv"))
ll <- bind_rows(prim, sec) |>
  mutate(window = case_when(k <= -1 ~ "Window ends before interview",
                            k <= 5  ~ "Window overlaps interview month",
                            TRUE    ~ "Window entirely after interview (placebo)"),
         window = factor(window, c("Window ends before interview", "Window overlaps interview month",
                                   "Window entirely after interview (placebo)")),
         main = k == -1)                                        # pre-specified exposure window

cols <- c(`Window ends before interview` = "#B2182B",
          `Window overlaps interview month` = "grey55",
          `Window entirely after interview (placebo)` = "#2166AC")

panel <- function(o, ylab, title) {
  dd <- filter(ll, outcome == o)
  ggplot(dd, aes(k, est, colour = window)) +
    annotate("rect", xmin = 5.5, xmax = 12.5, ymin = -Inf, ymax = Inf, fill = "#2166AC", alpha = 0.06) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_vline(xintercept = -0.5, linetype = 3, linewidth = 0.3) +
    geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.18, linewidth = 0.45) +
    geom_point(data = filter(dd, main), shape = 21, size = 3.2, stroke = 0.7, colour = "black", fill = NA) +
    scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
    scale_x_continuous(breaks = seq(-12, 12, 2), limits = c(-12.5, 12.5)) +
    labs(x = NULL, y = ylab, title = title) +
    theme_paper() + theme(plot.title = element_text(size = 10, face = "bold"))
}

pA <- panel("cfp_severe", "Percentage points\n(95% CI)", "A  Severe child food poverty (primary outcome)")
pB <- panel("cfp_any",    "Percentage points\n(95% CI)", "B  Any child food poverty")
pC <- panel("dds8",       "Food groups\n(95% CI)",       "C  Dietary diversity score") +
  labs(x = "End month of the 6-month SPI window, relative to the interview month (0 = interview month)")

fig4 <- (pA / pB / pC) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Rainfall anomalies before and after the dietary recall",
    caption = paste0("Estimates per 1-SD drier SPI-6 from the fully adjusted model (district, survey-round and interview-month fixed effects).\n",
                     "Circled point: pre-specified exposure window, ending 1 month before interview.\n",
                     "Shaded area: windows lying entirely after the interview (placebo).")) &
  theme(legend.position = "bottom", plot.caption = element_text(hjust = 0, size = 8))

save_fig(fig4, "fig04_lag_lead_combined", w = 8, h = 8.5)
msg("Figure 4 saved")
