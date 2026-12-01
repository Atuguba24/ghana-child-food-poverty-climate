# =============================================================================
# 02_clusters_districts.R -- Cluster locations, displacement buffers, districts
# Input : GE shapefiles; boundaries (GADM via geodata, or files in data/geo)
# Output: derived/clusters.rds (sf points with district/region),
#         derived/buffers_main.rds, derived/buffers_rural10.rds,
#         derived/boundaries.rds (country, regions, districts)
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

# ---- 1. Boundaries -----------------------------------------------------------
# Real data: GADM 4.1 via the geodata package (downloaded once into data/geo).
# Use ONE set of district boundaries for all rounds (district fixed effects).
# If you prefer the Ghana Statistical Service district shapefile, save it as
# data/geo/districts.gpkg with columns REGION and DISTRICT and it will be used.
read_boundaries <- function() {
  f_c <- file.path(DIR_GEO, "country.gpkg"); f_r <- file.path(DIR_GEO, "regions.gpkg")
  f_d <- file.path(DIR_GEO, "districts.gpkg")
  if (!all(file.exists(c(f_c, f_r, f_d)))) {
    if (!requireNamespace("geodata", quietly = TRUE)) stop("Install 'geodata' or place boundary files in ", DIR_GEO)
    dir.create(DIR_GEO, recursive = TRUE, showWarnings = FALSE)
    g0 <- st_as_sf(geodata::gadm("GHA", level = 0, path = DIR_GEO))
    g1 <- st_as_sf(geodata::gadm("GHA", level = 1, path = DIR_GEO))
    g2 <- st_as_sf(geodata::gadm("GHA", level = 2, path = DIR_GEO))
    st_write(transmute(g0, name = "Ghana"), f_c, delete_dsn = TRUE, quiet = TRUE)
    st_write(transmute(g1, REGION = NAME_1), f_r, delete_dsn = TRUE, quiet = TRUE)
    st_write(transmute(g2, REGION = NAME_1, DISTRICT = paste(NAME_1, NAME_2, sep = " | ")), f_d,
             delete_dsn = TRUE, quiet = TRUE)
  }
  list(country = st_read(f_c, quiet = TRUE) |> st_make_valid(),
       regions = st_read(f_r, quiet = TRUE) |> st_make_valid(),
       districts = st_read(f_d, quiet = TRUE) |> st_make_valid())
}
bnd <- read_boundaries()
# Map regions to the 10 pre-2018 regions for display (GADM may have 10 or 16)
bnd$regions$REGION10 <- harmonise_region(bnd$regions$REGION)
bnd$districts$REGION10 <- harmonise_region(bnd$districts$REGION)
saveRDS(bnd, file.path(DIR_DER, "boundaries.rds"))
msg("boundaries:", nrow(bnd$regions), "regions,", nrow(bnd$districts), "districts")

# ---- 2. Cluster points ------------------------------------------------------------
read_ge <- function(yr, f) {
  g <- st_read(file.path(DIR_DHS, f), quiet = TRUE)
  n_all <- nrow(g)
  g <- g |> filter(!(LATNUM == 0 & LONGNUM == 0), !is.na(LATNUM))
  msg("round", yr, ":", n_all, "clusters,", n_all - nrow(g), "without coordinates")
  g |> transmute(round = yr, v001 = as.integer(DHSCLUST), urban = URBAN_RURA == "U",
                 lon = LONGNUM, lat = LATNUM) |> st_set_crs(4326)
}
clusters <- map2_dfr(DHS_FILES$round, DHS_FILES$ge, read_ge) |> st_as_sf()
clusters$cluster_id <- paste(clusters$round, clusters$v001, sep = "_")

# ---- 3. Districts (point-in-polygon; nearest district for coastal misses) ---------------
j <- st_join(clusters, bnd$districts[, c("DISTRICT", "REGION")], join = st_intersects, left = TRUE)
j <- j[!duplicated(j$cluster_id), ]
miss <- is.na(j$DISTRICT)
if (any(miss)) {
  nn <- st_nearest_feature(j[miss, ], bnd$districts)
  j$DISTRICT[miss] <- bnd$districts$DISTRICT[nn]; j$REGION[miss] <- bnd$districts$REGION[nn]
  msg(sum(miss), "clusters assigned to nearest district (outside polygons after displacement)")
}
clusters <- j
write.csv(st_drop_geometry(clusters) |> count(round, name = "clusters_with_coordinates"),
          file.path(DIR_QC, "clusters_per_round.csv"), row.names = FALSE)

# ---- 4. Displacement buffers -------------------------------------------------------
buf_main <- make_buffers(clusters, BUFFER_URBAN_KM, BUFFER_RURAL_KM)
buf_r10  <- make_buffers(clusters, BUFFER_URBAN_KM, BUFFER_RURAL_SENS_KM)

saveRDS(clusters, file.path(DIR_DER, "clusters.rds"))
saveRDS(buf_main, file.path(DIR_DER, "buffers_main.rds"))
saveRDS(buf_r10,  file.path(DIR_DER, "buffers_rural10.rds"))
msg("clusters saved:", nrow(clusters))
