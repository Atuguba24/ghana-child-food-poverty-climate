# =============================================================================
# 00_config.R  --  Settings for the whole pipeline
# Climate variability and severe child food poverty in Ghana, 2003/2008-2022
# -----------------------------------------------------------------------------
# EDIT THIS FILE ONLY. Every other script reads its settings from here.
# =============================================================================

# ---- 1. Mode ---------------------------------------------------------------
# TEST_MODE = TRUE runs the whole pipeline on simulated data in sim_data/
# (created by sim/simulate_test_data.R). Set to FALSE for the real analysis.
TEST_MODE <- as.logical(Sys.getenv("CFP_TEST", "FALSE"))   # or set TRUE/FALSE here

# ---- 2. Folders -------------------------------------------------------------
# Project root = folder that contains run_all.R. Change if you run elsewhere.
# Your project folder on your computer (forward slashes, spaces are fine).
# If this folder does not exist (e.g. you move the project), the current
# working directory is used instead.
ROOT_DEFAULT <- "."   # run from the project folder (set your own path here if needed)
ROOT <- if (dir.exists(ROOT_DEFAULT) && !nzchar(Sys.getenv("CFP_TEST"))) ROOT_DEFAULT else normalizePath(".", winslash = "/")

DIR_DHS   <- if (TEST_MODE) file.path(ROOT, "sim_data/dhs")     else file.path(ROOT, "data/dhs")
DIR_CLIM  <- if (TEST_MODE) file.path(ROOT, "sim_data/climate") else file.path(ROOT, "data/climate")
DIR_GEO   <- if (TEST_MODE) file.path(ROOT, "sim_data/geo")     else file.path(ROOT, "data/geo")
DIR_DER   <- file.path(ROOT, if (TEST_MODE) "derived_test" else "derived")   # intermediate files
DIR_OUT   <- file.path(ROOT, if (TEST_MODE) "output_test"  else "output")    # tables + figures
DIR_FIG   <- file.path(DIR_OUT, "figures")
DIR_TAB   <- file.path(DIR_OUT, "tables")
DIR_QC    <- file.path(DIR_OUT, "qc")
for (d in c(DIR_DER, DIR_OUT, DIR_FIG, DIR_TAB, DIR_QC)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- 3. DHS files -----------------------------------------------------------
# Put the unzipped Stata files in data/dhs/. Replace the names below with the
# exact names in your download (they differ by release). Keep 2003 even if you
# only use it in the secondary (harmonised 7-group) analysis.
DHS_FILES <- data.frame(
  round = c(2003, 2008, 2014, 2022),
  # paths are relative to data/dhs/ (each file sits in its own download folder)
  kr    = c("GHKR4BDT/GHKR4BFL.DTA", "GHKR5ADT/GHKR5AFL.DTA", "GHKR72DT/GHKR72FL.DTA", "GHKR8CDT/GHKR8CFL.DTA"),
  hr    = c("GHHR4BDT/GHHR4BFL.DTA", "GHHR5ADT/GHHR5AFL.DTA", "GHHR72DT/GHHR72FL.DTA", "GHHR8CDT/GHHR8CFL.DTA"),
  ge    = c("GHGE4BFL/GHGE4BFL.shp", "GHGE5AFL/GHGE5AFL.shp", "GHGE71FL/GHGE71FL.shp", "GHGE8AFL/GHGE8AFL.shp"),
  # If a path above is wrong, the scripts search all of data/dhs/ for the file
  # name (any upper/lower case) and tell you where they found it.
  stringsAsFactors = FALSE
)
# Rounds used in the MAIN analysis (8 food groups). 2003 enters only the
# harmonised 7-group sensitivity analysis because eggs and flesh foods were
# asked together in 2003.
MAIN_ROUNDS <- c(2008, 2014, 2022)

# ---- 4. Pooled weights ------------------------------------------------------
# DHS weights are normalised within each survey. To pool rounds so each round
# contributes in proportion to its population, give the number of women aged
# 15-49 in Ghana in each survey year (e.g. from UN World Population Prospects
# or Ghana Statistical Service). Leave NA to use the normalised weights (the
# script then relies on round fixed effects; this is also a sensitivity check).
WOMEN_15_49 <- c(`2003` = NA, `2008` = NA, `2014` = NA, `2022` = NA)
# Number of women aged 15-49 interviewed in each round (from the "Results of
# the household and individual interviews" table in each GDHS final report).
WOMEN_INTERVIEWED <- c(`2003` = NA, `2008` = NA, `2014` = NA, `2022` = NA)

# ---- 5. Climate settings ----------------------------------------------------
CLIM_START      <- as.Date("1981-01-01")   # CHIRPS begins Jan 1981
CLIM_END        <- as.Date("2023-12-01")   # covers leads after 2022-23 fieldwork
SPI_REF_YEARS   <- c(1981, 2010)           # reference period for SPI
SPI_SCALES      <- c(3, 6, 12)             # accumulation periods (months)
SPI_MAIN        <- 6                       # primary exposure: SPI-6
TEMP_REF_YEARS  <- c(1991, 2020)           # reference period for temp anomaly
TEMP_WINDOW     <- 6                       # months averaged before interview
BUFFER_URBAN_KM <- 2                       # matches DHS displacement
BUFFER_RURAL_KM <- 5                       # main analysis
BUFFER_RURAL_SENS_KM <- 10                 # sensitivity analysis
GHANA_BBOX      <- c(xmin = -3.40, xmax = 1.30, ymin = 4.60, ymax = 11.25)

# CHIRPS monthly Africa GeoTIFFs (downloaded by 03_chirps_spi.R if absent)
CHIRPS_URL <- "https://data.chc.ucsb.edu/products/CHIRPS-2.0/africa_monthly/tifs/"
# Where to get CHIRPS: "erddap" = NOAA CoastWatch copy of CHIRPS v2.0 monthly (default,
# one small Ghana subset per year); "chc" = the UCSB archive above (one Africa file per month)
CHIRPS_SOURCE <- Sys.getenv("CFP_CHIRPS", "erddap")
CHIRPS_ERDDAP <- "https://coastwatch.pfeg.noaa.gov/erddap/griddap/chirps20GlobalMonthlyP05"

# Temperature source:
#   "terraclimate" (default) -- TerraClimate monthly tmax/tmin, ~4 km, no account
#                               needed; downloaded automatically by script 04.
#   "era5"                   -- ERA5-Land monthly 2 m temperature (needs a
#                               Copernicus CDS account; see script 04 header).
TEMP_SOURCE <- Sys.getenv("CFP_TEMP", "terraclimate")   # or set "era5" here
TERRA_FILES <- c(tmax = file.path(DIR_CLIM, "terraclimate_tmax_ghana.nc"),
                 tmin = file.path(DIR_CLIM, "terraclimate_tmin_ghana.nc"))
TERRA_SERVERS <- c("http://thredds.northwestknowledge.net:8080/thredds/ncss/agg_terraclimate_%s_1958_CurrentYear_GLOBE.nc",
                   "https://www.reacchpna.org/thredds/ncss/grid/agg_terraclimate_%s_1958_CurrentYear_GLOBE.nc")
TERRA_YEARLY  <- "http://thredds.northwestknowledge.net:8080/thredds/fileServer/TERRACLIMATE_ALL/data/TerraClimate_%s_%d.nc"
ERA5_FILE <- file.path(DIR_CLIM, "era5land_t2m_monthly.nc")
CDS_KEY   <- Sys.getenv("CDS_API_KEY")     # set in .Renviron, never in code

# ---- 6. Spatial model settings ----------------------------------------------
CRS_KM            <- "+proj=utm +zone=30 +datum=WGS84 +units=km +no_defs"
GRID_RES_DEG      <- 0.045                 # ~5 km prediction grid
N_POST_SAMPLES    <- 300                   # posterior draws for maps
EXCEED_THRESHOLD  <- 0.30                  # P(prevalence > 30%)
HOTSPOT_PROB      <- 0.80                  # exceedance prob. for hotspot
CV_FOLDS          <- 10

# ---- 7. Misc ----------------------------------------------------------------
SEED <- 20261201
set.seed(SEED)
NORTH_REGIONS <- c("Northern", "Upper East", "Upper West")
FIG_DPI <- 400
