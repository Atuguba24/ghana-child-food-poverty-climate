# =============================================================================
# 01_build_children.R -- Analytic sample, food groups and covariates
# Input : KR and HR Stata files for 2003, 2008, 2014, 2022
# Output: derived/children.rds, output/qc/food_item_mapping_<year>.csv,
#         output/qc/sample_flow.csv
# =============================================================================
source("R/00_config.R"); source("R/00_functions.R")

GROUPS8 <- c("bm", "grains_roots", "legumes_nuts", "dairy", "flesh", "eggs", "vita_fv", "other_fv")
flow <- list()

build_round <- function(yr, kr_file, hr_file) {
  msg("building round", yr)
  kr <- read_dta(dhs_path(kr_file))
  n0 <- nrow(kr)

  # ---- age in months -------------------------------------------------------
  kr$age_m <- if ("b19" %in% names(kr)) as.numeric(kr$b19) else as.numeric(kr$v008 - kr$b3)

  # ---- youngest living child <24 months living with the mother ---------------
  k1 <- kr |> filter(b5 == 1)
  n1 <- nrow(k1)
  k2 <- k1 |> filter(b9 == 0)
  n2 <- nrow(k2)
  k3 <- k2 |> filter(age_m < 24) |> group_by(caseid) |> slice_min(bidx, n = 1, with_ties = FALSE) |> ungroup()
  n3 <- nrow(k3)
  k4 <- k3 |> filter(age_m >= 6, age_m <= 23)
  n4 <- nrow(k4)

  # ---- food items -> food groups ----------------------------------------------
  map <- classify_food_items(kr)
  write.csv(map, file.path(DIR_QC, sprintf("food_item_mapping_%d.csv", yr)), row.names = FALSE)
  used <- map[!is.na(map$group), ]
  msg("  items mapped:", paste0(used$variable, "=", used$group, collapse = ", "))

  grp <- function(g) {
    v <- used$variable[used$group == g]
    if (length(v) == 0) return(rep(NA_real_, nrow(k4)))
    m <- sapply(v, function(x) consumed(k4[[x]]))
    m <- matrix(m, nrow = nrow(k4))
    ifelse(rowSums(!is.na(m)) == 0, NA_real_, as.numeric(rowSums(m, na.rm = TRUE) > 0))
  }
  any_item <- {
    m <- sapply(used$variable, function(x) consumed(k4[[x]])); m <- matrix(m, nrow = nrow(k4))
    rowSums(!is.na(m)) > 0
  }
  bm <- if ("m4" %in% names(k4)) as.numeric(zap_labels(k4$m4) == 95) else rep(NA_real_, nrow(k4))
  if ("v404" %in% names(k4)) bm <- ifelse(is.na(bm), as.numeric(zap_labels(k4$v404) == 1), bm)

  d <- k4 |> transmute(
    round = yr, caseid, v001, v002, wt_raw = v005 / 1e6,
    strata = if ("v022" %in% names(k4)) as.numeric(v022) else as.numeric(v023),
    int_month = as.integer(v006), int_year = as.integer(v007),
    age_m, region_raw = val_text(v024))
  d$bm <- replace(bm, is.na(bm), 0)
  d$grains_roots <- grp("grains_roots"); d$legumes_nuts <- grp("legumes_nuts"); d$dairy <- grp("dairy")
  d$flesh <- grp("flesh"); d$eggs <- grp("eggs"); d$flesh_eggs_2003 <- grp("flesh_eggs")
  d$vita_fv <- grp("vita_fv"); d$other_fv <- grp("other_fv")
  d$any_item <- any_item
  d <- d |> filter(any_item)
  n5 <- nrow(d)

  # remaining partial missing -> not consumed (DHS convention), then scores
  fill0 <- function(x) replace(x, is.na(x), 0)
  has8 <- !all(is.na(d$eggs))                   # FALSE in 2003
  d <- d |> mutate(
    flesh_eggs = if (has8) pmax(fill0(flesh), fill0(eggs)) else fill0(flesh_eggs_2003),
    dds8 = if (has8) fill0(bm) + fill0(grains_roots) + fill0(legumes_nuts) + fill0(dairy) +
                      fill0(flesh) + fill0(eggs) + fill0(vita_fv) + fill0(other_fv) else NA_real_,
    dds7 = fill0(bm) + fill0(grains_roots) + fill0(legumes_nuts) + fill0(dairy) +
           flesh_eggs + fill0(vita_fv) + fill0(other_fv),
    cfp_severe  = as.integer(dds8 <= 2), cfp_moderate = as.integer(dds8 %in% 3:4),
    cfp_any     = as.integer(dds8 <= 4), cfp7_severe = as.integer(dds7 <= 2))

  # ---- covariates ------------------------------------------------------------------
  k5 <- k4[match(d$caseid, k4$caseid), ]    # one child per mother
  occ_txt <- tolower(val_text(k5$v717))
  # GDHS 2022 codes "market-oriented skilled agricultural and fishery workers" (v716)
  # as "services" in v717, so farming is also identified from the detailed code.
  # Same rule in every round; sellers/traders of farm produce are not counted.
  is_farm <- function(broad, detail) {
    d_txt <- if (is.null(detail)) rep(NA_character_, length(broad)) else tolower(val_text(detail))
    grepl("agric", broad) |
      (grepl("agricultur|farm|fishery|fishermen|forestry|livestock|crop", d_txt) &
       !grepl("sell|sales|trader|vendor|monger|dealer", d_txt))
  }
  mocc_ag <- is_farm(occ_txt, k5[["v716"]])
  med <- function(v) if (v %in% names(k5)) as.numeric(zap_labels(k5[[v]])) else rep(NA_real_, nrow(k5))
  d <- d |> mutate(
    age_grp   = cut(age_m, c(5, 11, 17, 23), labels = c("6-11", "12-17", "18-23")),
    sex       = factor(as.numeric(zap_labels(k5$b4)), 1:2, c("Male", "Female")),
    bord_c    = cut(as.numeric(k5$bord), c(0, 1, 3, Inf), labels = c("1", "2-3", "4+")),
    twin      = as.integer(as.numeric(k5$b0) > 0),
    mage_c    = cut(as.numeric(k5$v012), c(14, 24, 34, 49), labels = c("15-24", "25-34", "35-49")),
    medu      = factor(pmin(as.numeric(zap_labels(k5$v106)), 2), 0:2, c("None", "Primary", "Secondary or higher")),
    mocc      = factor(case_when(mocc_ag ~ "Agricultural",
                                 grepl("not work|did not work|no work", occ_txt) ~ "Not working",
                                 is.na(occ_txt) ~ NA_character_, TRUE ~ "Non-agricultural"),
                       levels = c("Not working", "Agricultural", "Non-agricultural")),
    media     = factor(as.integer((med("v157") >= 2) | (med("v158") >= 2) | (med("v159") >= 2)), 0:1, c("No", "Yes")),
    wealth    = factor(as.numeric(zap_labels(k5$v190)), 1:5, c("Poorest", "Poorer", "Middle", "Richer", "Richest")),
    hhsize    = as.numeric(k5$v136),
    residence = factor(ifelse(as.numeric(zap_labels(k5$v025)) == 1, "Urban", "Rural"), c("Urban", "Rural")),
    region    = factor(harmonise_region(region_raw)),
    north     = factor(ifelse(region %in% NORTH_REGIONS, "Northern Ghana", "Southern Ghana"),
                       c("Southern Ghana", "Northern Ghana")),
    partner_ag = if ("v705" %in% names(k5)) is_farm(tolower(val_text(k5$v705)), k5[["v704"]]) else NA)

  # ---- household agricultural livelihood (HR) --------------------------------------
  hr <- read_dta(dhs_path(hr_file))
  if (all(c("hv244", "hv246") %in% names(hr))) {
    h <- hr |> transmute(v001 = hv001, v002 = hv002,
                         ag_land_livestock = as.integer(zap_labels(hv244) == 1 | zap_labels(hv246) == 1))
    d <- left_join(d, h, by = c("v001", "v002"))
    d$ag_source <- "land/livestock (HR)"
  } else {
    d$ag_land_livestock <- NA_integer_
    d$ag_source <- "occupation (mother or partner)"
  }
  d <- d |> mutate(
    ag_hh = factor(ifelse(!is.na(ag_land_livestock), ag_land_livestock,
                          as.integer(mocc == "Agricultural" | partner_ag %in% TRUE)), 0:1,
                   c("Non-agricultural", "Agricultural")))

  flow[[as.character(yr)]] <<- data.frame(round = yr, kr_records = n0, alive = n1, with_mother = n2,
                                          youngest_lt24 = n3, age_6_23 = n4, any_diet_data = n5)
  d
}

kids <- map2_dfr(DHS_FILES$round, seq_len(nrow(DHS_FILES)),
                 ~ build_round(.x, DHS_FILES$kr[.y], DHS_FILES$hr[.y]))

# ---- pooled weights -----------------------------------------------------------------
adj <- WOMEN_15_49 / WOMEN_INTERVIEWED
kids <- kids |> mutate(
  wt_pooled = if (all(is.finite(adj))) wt_raw * adj[as.character(round)] / mean(adj) else wt_raw,
  wt = wt_pooled,
  cluster_id = paste(round, v001, sep = "_"),
  strata_id  = paste(round, strata, sep = "_"))
if (!all(is.finite(adj))) msg("NOTE: WOMEN_15_49/WOMEN_INTERVIEWED not set -> using normalised weights")

write.csv(bind_rows(flow), file.path(DIR_QC, "sample_flow.csv"), row.names = FALSE)
saveRDS(kids, file.path(DIR_DER, "children.rds"))
msg("children saved:", nrow(kids), "rows")
print(bind_rows(flow))
print(kids |> group_by(round) |> summarise(n = n(), severe = weighted.mean(cfp_severe, wt, na.rm = TRUE),
                                         severe7 = weighted.mean(cfp7_severe, wt), mean_dds8 = mean(dds8)))
