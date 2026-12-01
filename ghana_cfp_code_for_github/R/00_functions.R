# =============================================================================
# 00_functions.R  --  Helper functions used across scripts
# =============================================================================

suppressPackageStartupMessages({
  library(haven); library(dplyr); library(tidyr); library(purrr); library(stringr)
  library(forcats); library(sf); library(terra); library(exactextractr)
  library(lubridate); library(survey); library(fixest); library(ggplot2)
  library(patchwork); library(scales); library(flextable); library(officer)
})
sf::sf_use_s2(FALSE)
options(survey.lonely.psu = "adjust", dplyr.summarise.inform = FALSE)

msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n")

# ---------------------------------------------------------------------------
# 1. DHS helpers
# ---------------------------------------------------------------------------

# Locate a DHS file. Tries the configured path first, then searches every
# subfolder of DIR_DHS for the same file name, ignoring upper/lower case.
dhs_path <- function(f) {
  p <- file.path(DIR_DHS, f)
  if (file.exists(p)) return(p)
  all <- list.files(DIR_DHS, recursive = TRUE, full.names = TRUE)
  hit <- all[tolower(basename(all)) == tolower(basename(f))]
  if (length(hit) == 0) {
    stem <- tolower(sub("\\.[^.]*$", "", basename(f)))
    ext  <- tolower(sub(".*\\.", "", basename(f)))
    hit  <- all[tolower(sub("\\.[^.]*$", "", basename(all))) == stem & tolower(sub(".*\\.", "", all)) == ext]
  }
  if (length(hit) == 0) stop("Cannot find ", f, " anywhere in ", DIR_DHS,
                             ". Check the file name in DHS_FILES (R/00_config.R).")
  if (length(hit) > 1) warning("Several copies of ", basename(f), " found; using ", hit[1])
  message("  found ", basename(f), " at ", hit[1])
  hit[1]
}

# Variable labels of a haven data frame as a named character vector
var_labels <- function(df) {
  vapply(df, function(x) { l <- attr(x, "label", exact = TRUE); if (is.null(l)) "" else paste(as.character(l), collapse = " ") },
         character(1))
}

# Text of a value label for each observation (e.g. region names)
val_text <- function(x) as.character(haven::as_factor(x, levels = "labels"))

# Classify DHS food/liquid items into the 8 WHO-UNICEF food groups using the
# VARIABLE LABEL (robust to letter changes between DHS phases).
# Returns a data frame: variable, label, group (NA = not a food group item).
classify_food_items <- function(df) {
  lab  <- var_labels(df)
  cand <- names(df)[grepl("^(v41[0-5][a-z]*|m37[a-z]+)$", names(df))]
  out  <- data.frame(variable = cand, label = tolower(lab[cand]), stringsAsFactors = FALSE)
  out$all_missing <- vapply(cand, function(v) all(is.na(df[[v]])), logical(1))
  L <- out$label
  g <- rep(NA_character_, length(L))
  # exclusions: not asked ("- na"/"na -"), plain liquids, breastmilk, sugary items
  # Exclusions follow the DHS Guide to Statistics (DHS-8) food-group numerators:
  # not asked ("na"), liquids other than milk, sweetened-drink flags ("was
  # sweetened"), yogurt DRINKS (v413a; counted only for milk feeds), red palm
  # oil, insects, sweets/snacks, oils and "other solid-semisolid food".
  excl <- grepl(paste0("(^|\\s)na(\\s|$)|- na|na -|water|juice|tea|coffee|broth|soup|sugar|sweetened|",
                       "sweets|soda|carbonated|other liquid|breast|biscuit|chips|candy|fried|",
                       "was sweetened|as a drink|red palm|insect|oil, fats|semisolid|semi-solid|sentinel|chocolate"), L)
  is_egg   <- grepl("\\begg", L)
  is_flesh <- grepl("meat|beef|pork|lamb|goat|chicken|poultry|duck|fish|shellfish|liver|kidney|heart|organ|snail|bushmeat|sausage|hot dog|frankfurter|ham,|bacon|salami|canned food", L)
  g[grepl("grain|bread|rice|noodle|porridge|maize|corn|millet|sorghum|cereal|fortified baby food|cerelac|koko|banku|kenkey|tuo|wheat|pasta", L)] <- "grains_roots"
  g[grepl("potato|cassava|yam|tuber|plantain|root|cocoyam|fufu|gari", L)] <- "grains_roots"
  g[grepl("bean|pea|lentil|\\bnut|groundnut|peanut|soy|legume|cowpea|seed", L)] <- "legumes_nuts"
  g[grepl("milk|formula|yogurt|yoghurt|cheese|dairy", L)] <- "dairy"
  g[is_flesh] <- "flesh"
  g[is_egg]   <- "eggs"
  g[is_flesh & is_egg] <- "flesh_eggs"          # 2003: asked as one question
  g[grepl("pumpkin|carrot|squash|orange inside|yellow inside|red/yel|red sweet|dark green|leafy|mango|papaya|pawpaw|vit\\w* a", L)] <- "vita_fv"
  g[grepl("other fruit|other veg|other fruits/veg", L)] <- "other_fv"
  keep_anyway <- grepl("baby food|baby cereal|formula|milk product|tinned, powdered or fresh|tinned/powder", L) &
                 !grepl("was sweetened|as a drink|(^|\\s)na(\\s|$)|- na|na -", L)
  g[excl & !keep_anyway] <- NA
  g[out$all_missing] <- NA
  out$group <- g
  out
}

# 1 = consumed, 0 = not consumed or "don't know" (DHS convention), NA = missing.
# Works for yes/no items (0/1/8/9) and 2003 "times given" items (0-7, 8, 9).
consumed <- function(x) {
  x <- as.numeric(zap_labels(x))
  dplyr::case_when(is.na(x) ~ NA_real_, x %in% 1:7 ~ 1, x %in% c(0, 8) ~ 0,
                   x >= 9 ~ NA_real_, TRUE ~ 0)
}

# Harmonise region names (2022 uses 16 regions) back to the 10 pre-2018 regions
harmonise_region <- function(txt) {
  t <- str_to_lower(str_squish(txt))
  case_when(
    str_detect(t, "western north")                 ~ "Western",
    str_detect(t, "^western")                      ~ "Western",
    str_detect(t, "^central")                      ~ "Central",
    str_detect(t, "greater accra|^accra")          ~ "Greater Accra",
    str_detect(t, "^volta|^oti")                   ~ "Volta",
    str_detect(t, "^eastern")                      ~ "Eastern",
    str_detect(t, "^ashanti")                      ~ "Ashanti",
    str_detect(t, "brong|^bono|^ahafo")            ~ "Brong Ahafo",
    str_detect(t, "upper east")                    ~ "Upper East",
    str_detect(t, "upper west")                    ~ "Upper West",
    str_detect(t, "^northern|^savannah|north east|northeast") ~ "Northern",
    TRUE ~ NA_character_
  )
}

# ---------------------------------------------------------------------------
# 2. Standardised Precipitation Index (McKee et al. 1993)
# ---------------------------------------------------------------------------
# x: numeric vector of monthly rainfall (mm) starting in January of `start_year`
# k: accumulation period (months). Gamma distribution fitted separately for
# each calendar month over the reference years (Thom's MLE approximation),
# with a mixed distribution for zero totals.
spi_gamma <- function(x, k, start_year, ref = c(1981, 2010)) {
  n <- length(x)
  acc <- if (k == 1) x else as.numeric(stats::filter(x, rep(1, k), sides = 1))
  yr  <- start_year + (seq_len(n) - 1) %/% 12
  mon <- (seq_len(n) - 1) %% 12 + 1
  out <- rep(NA_real_, n)
  for (m in 1:12) {
    idx_all <- which(mon == m & !is.na(acc))
    ref_v   <- acc[mon == m & yr >= ref[1] & yr <= ref[2] & !is.na(acc)]
    if (length(ref_v) < 10) next
    q  <- mean(ref_v <= 0)
    pv <- ref_v[ref_v > 0]
    if (length(pv) < 5) next
    A  <- log(mean(pv)) - mean(log(pv))
    if (!is.finite(A) || A <= 0) next
    alpha <- (1 + sqrt(1 + 4 * A / 3)) / (4 * A)
    beta  <- mean(pv) / alpha
    v <- acc[idx_all]
    H <- q + (1 - q) * pgamma(pmax(v, 0), shape = alpha, scale = beta)
    H[v <= 0] <- q
    H <- pmin(pmax(H, 1e-6), 1 - 1e-6)
    out[idx_all] <- qnorm(H)
  }
  out
}

# ---------------------------------------------------------------------------
# 3. Raster extraction over displacement buffers
# ---------------------------------------------------------------------------
make_buffers <- function(pts, urban_km = 2, rural_km = 5) {
  p <- st_transform(pts, "+proj=utm +zone=30 +datum=WGS84 +units=m +no_defs")
  b <- st_buffer(p, dist = ifelse(p$urban, urban_km, rural_km) * 1000, nQuadSegs = 12)
  st_transform(b, 4326)
}

# Mean of each raster layer within each polygon (returns clusters x layers)
extract_layers <- function(r, polys) {
  names(r) <- paste0("L", seq_len(nlyr(r)))          # exactextractr needs unique names
  m <- exact_extract(r, polys, "mean", progress = FALSE)
  as.matrix(m)
}

# ---------------------------------------------------------------------------
# 4. Survey estimates and tables
# ---------------------------------------------------------------------------
svy_prop <- function(design, var, by) {
  f  <- as.formula(paste0("~", var)); fb <- as.formula(paste0("~", paste(by, collapse = "+")))
  r  <- svyby(f, fb, design, svymean, na.rm = TRUE, vartype = "ci")
  names(r)[names(r) == var] <- "est"
  r
}

# Weighted % (unweighted n) for categorical variables, by survey round
desc_table <- function(dat, vars, labels, by = "round", wt = "wt") {
  rows <- list()
  for (i in seq_along(vars)) {
    v <- vars[i]
    rows[[length(rows) + 1]] <- data.frame(Characteristic = labels[i], Level = "", check.names = FALSE)
    lv <- levels(factor(dat[[v]]))
    for (l in lv) {
      row <- data.frame(Characteristic = "", Level = l, check.names = FALSE)
      for (g in sort(unique(dat[[by]]))) {
        d  <- dat[dat[[by]] == g & !is.na(dat[[v]]), ]
        n  <- sum(d[[v]] == l)
        p  <- 100 * sum(d[[wt]][d[[v]] == l]) / sum(d[[wt]])
        row[[as.character(g)]] <- sprintf("%s (%.1f)", format(n, big.mark = ","), p)
      }
      rows[[length(rows) + 1]] <- row
    }
  }
  tab <- bind_rows(rows)
  tab[is.na(tab)] <- ""
  tab
}

save_table <- function(df, name, title = NULL, note = NULL) {
  write.csv(df, file.path(DIR_TAB, paste0(name, ".csv")), row.names = FALSE)
  ft <- flextable(df) |> autofit() |> fontsize(size = 9, part = "all") |>
    font(fontname = "Arial", part = "all") |> theme_booktabs()
  if (!is.null(title)) ft <- set_caption(ft, title)
  if (!is.null(note))  ft <- add_footer_lines(ft, note)
  doc <- read_docx() |> body_add_flextable(ft)
  print(doc, target = file.path(DIR_TAB, paste0(name, ".docx")))
  invisible(ft)
}

# fixest coefficient -> tidy row (estimate, 95% CI, p)
tidy_coef <- function(m, term, scale = 100, label = NULL) {
  ct <- coeftable(m)
  if (!term %in% rownames(ct)) return(NULL)
  b <- ct[term, 1]; se <- ct[term, 2]; p <- ct[term, 4]
  data.frame(model = if (is.null(label)) "" else label, term = term,
             est = b * scale, lo = (b - 1.96 * se) * scale, hi = (b + 1.96 * se) * scale,
             p = p, n = nobs(m))
}
fmt_ci <- function(e, l, h, d = 2) sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), e, l, h)
fmt_p  <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

# ---------------------------------------------------------------------------
# 5. Figure style
# ---------------------------------------------------------------------------
theme_paper <- function(base = 9) {
  theme_minimal(base_size = base, base_family = "sans") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          axis.line = element_line(colour = "grey30", linewidth = 0.3),
          axis.ticks = element_line(colour = "grey30", linewidth = 0.3),
          strip.text = element_text(face = "bold", hjust = 0),
          plot.title = element_text(face = "bold", size = base + 1),
          legend.position = "bottom", legend.title = element_text(size = base - 0.5),
          plot.title.position = "plot")
}
theme_map <- function(base = 9) {
  theme_void(base_size = base) +
    theme(strip.text = element_text(face = "bold", hjust = 0.5, margin = margin(b = 3)),
          legend.position = "bottom", legend.box = "vertical", legend.key.width = unit(1.4, "cm"),
          legend.key.height = unit(0.3, "cm"), plot.title = element_text(face = "bold"),
          plot.title.position = "plot", plot.margin = margin(6, 8, 6, 8))
}
ROUND_COLS <- c(`2003` = "#9E9AC8", `2008` = "#6BAED6", `2014` = "#2171B5", `2022` = "#08306B")

save_fig <- function(p, name, w = 7, h = 5) {
  ggsave(file.path(DIR_FIG, paste0(name, ".png")), p, width = w, height = h, dpi = FIG_DPI, bg = "white")
  ggsave(file.path(DIR_FIG, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
  msg("saved figure", name)
}

# North arrow + scale bar without extra packages (simple, journal-safe)
map_furniture <- function(bbox, km = 100) {
  # scale bar of `km` kilometres: 1 degree of longitude = 111.32 * cos(latitude) km
  deg <- km / (111.32 * cos(8 * pi / 180))          # Ghana's mid-latitude is about 8 degrees N
  x1 <- bbox["xmax"] - 0.2; x0 <- x1 - deg; y0 <- bbox["ymin"] + 0.25
  list(
    annotate("segment", x = x0, xend = x1, y = y0, yend = y0, linewidth = 0.6),
    annotate("segment", x = c(x0, x1), xend = c(x0, x1), y = y0 - 0.05, yend = y0 + 0.05, linewidth = 0.4),
    annotate("text", x = (x0 + x1) / 2, y = y0 + 0.16, label = paste(km, "km"), size = 2.2),
    annotate("segment", x = bbox["xmax"] - 0.25, xend = bbox["xmax"] - 0.25,
             y = bbox["ymax"] - 0.75, yend = bbox["ymax"] - 0.35,
             arrow = arrow(length = unit(0.12, "cm")), linewidth = 0.5),
    annotate("text", x = bbox["xmax"] - 0.25, y = bbox["ymax"] - 0.2, label = "N", size = 2.6, fontface = "bold")
  )
}
