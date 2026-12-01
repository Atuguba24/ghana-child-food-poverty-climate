# =============================================================================
# run_all.R -- Run the full pipeline in order
#   Real data : Rscript run_all.R
#   Test data : Rscript sim/simulate_test_data.R ; CFP_TEST=TRUE Rscript run_all.R
#              (on Windows: Sys.setenv(CFP_TEST = "TRUE") in R, then source("run_all.R"))
# Each script can also be run on its own once the previous ones have finished.
# =============================================================================
scripts <- c(
  "R/01_build_children.R",     # sample, food groups, covariates
  "R/02_clusters_districts.R", # GPS clusters, buffers, districts
  "R/03_chirps_spi.R",         # CHIRPS download + SPI (slow the first time)
  "R/04_temperature.R",        # temperature anomalies (TerraClimate or ERA5-Land)
  "R/05_link_analytic.R",      # link exposures to children
  "R/06_descriptives.R",       # Table 1, Figs 1-11
  "R/07_main_models.R",        # Tables 2-3, Figs 12-14
  "R/08_sensitivity.R",        # supplementary tables, Figs 15-17
  "R/08b_secondary_placebo.R", # placebo and lag-lead checks for the secondary outcomes
  "R/09_inla_fit.R",           # spatial model (needs R-INLA), Fig 24
  "R/10_inla_outputs.R",       # maps, hotspots, validation, Figs 18-23, Table 4
  "R/11_figure4.R"             # paper Figure 4 (combined lag-lead panels)
)
# Work from the project folder (set in R/00_config.R), so it does not matter
# where R was started.
local({ e <- new.env(); cfg <- if (file.exists("R/00_config.R")) "R/00_config.R" else
  "R/00_config.R"
  if (!file.exists(cfg)) stop("Open R in the project folder (the one containing run_all.R) or fix ROOT_DEFAULT in R/00_config.R")
  sys.source(cfg, envir = e); setwd(e$ROOT); cat("Project folder:", e$ROOT, "\n") })
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
t0 <- Sys.time()
for (s in scripts) {
  cat("\n==========", s, "==========\n")
  # On Windows the command must be quoted because paths can contain spaces
  cmd <- if (.Platform$OS.type == "windows") shQuote(rscript, type = "cmd") else rscript
  status <- system2(cmd, shQuote(s))
  if (status != 0) stop("Stopped: ", s, " failed (exit status ", status, ")")
}
cat("\nAll done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "minutes\n")
