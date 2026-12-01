# ==============================================================================
# P5_larc_corrections.R
#
# PREPARATION STEP 3 OF 5 (no inferences; run once, output cached)
#
# Defines the species compared at matched sites and computes NA-POPS
# detectability corrections for every retained BAM survey x species.
#
# HOW A POINT COUNT BECOMES A DENSITY (QPAD framework)
#   Expected count = density x effective area sampled, where
#     p   = availability: probability a bird present gives a cue during the
#           count; depends on duration, day of year (od) and time since sunrise
#           (tssr). From napops::avail().
#     EDR = effective detection radius (m). From napops::edr().
#   For a count truncated at radius r:
#     effective area (km^2) = p * pi * EDR^2 * (1 - exp(-(r / EDR)^2)) / 1e6
#   which reduces to p * pi * EDR^2 for unlimited-radius counts.
#
# EDR
#   Intercept-only NA-POPS distance model: one EDR per species, averaged over
#   the habitats and road types in the NA-POPS training data. Habitat-specific
#   EDRs (survey forest cover from a land-cover raster) were tried and changed
#   densities by a median of ~3%, so they are not used.
#
# OUTPUT (OUT_PATH), a list:
#   species_candidates   species with CBBC territories at >= MIN_SITES_CBBC
#                        matched sites (whether or not BAM detected them), with
#                        NA-POPS family and flags in_napops / detected_nearby /
#                        comparable (FALSE for species in P1's
#                        non_comparable_species list)
#   survey_species       retained survey x candidate species (in BAM): count
#                        (0 if not detected) and, for NA-POPS species, p, EDR
#                        and effective area
#   species_corrections  one row per NA-POPS species: EDR (with 95% CI),
#                        availability and effective-area spread across surveys,
#                        NA-POPS model support and training-range coverage
#   attr "settings"      including the NA-POPS results release date
# ==============================================================================

library(tidyverse)
library(napops)
library(mvtnorm)
library(terra)

lapply(list.files("R", full.names = TRUE), source, echo = FALSE)

# ------------------------------------------------------------------------------
# Paths
# ------------------------------------------------------------------------------

# Analysis folder inside the project (here::here() starts from the folder
# holding Spot_Mapping_vs_Point_Counts.Rproj)
ANALYSIS_DIR <- here::here()
LARC_DIR = file.path("G:/Shared drives/BAM_RshProjs/Methodology/Detectability/QPADModelFits/qpad_fits", c("Other", "Typicaldawnspecies", "Waterbirds"))
DAT_DIR = "G:/Shared drives/BAM_RshProjs/Methodology/Detectability/QPADModelFits/data"

P1_PATH  <- file.path(ANALYSIS_DIR, "output", "P1_cbbc_prepared.rds")
P2_PATH  <- file.path(ANALYSIS_DIR, "output", "P2_bam_matched.rds")
OUT_DIR  <- file.path(ANALYSIS_DIR, "output")
OUT_PATH <- file.path(OUT_DIR, "P5_larc_corrections.rds")

# ------------------------------------------------------------------------------
# Constants
# ------------------------------------------------------------------------------

# A species is compared only if CBBC territories were recorded at >= this many
# FINAL retained, distinct CBBC sites (after P2's coordinate exclusion and
# nearest-site assignment). Rare species, with territories at only a few
# sites, give ratios that rest on one or two plots and could dominate the
# summaries across species. The 2 km matching radius (P2) also makes the
# comparison one of broad-scale density correspondence, which suits species
# that are broadly distributed.
MIN_SITES_CBBC <- 10

AVAIL_MODEL    <- "best"           # removal model with lowest AIC (uses od and tssr)

# Distance (EDR) model
EDR_MODEL     <- 1                 # intercept-only (see header)
EDR_QUANTILES <- c(0.025, 0.975)

BOOT_SAMPLES   <- 30              # bootstrap draws for LARC offsets

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

# Effective sampled area (km^2) of one survey; see header
effective_area_km2 <- function(p, edr_m, dist_m) p * pi * edr_m^2 * (1 - exp(-(dist_m / edr_m)^2)) / 1e6

# Run a napops call, returning NA (with a message) if it fails for a species,
# e.g. a model not fitted or a covariance matrix that cannot be bootstrapped
try_napops <- function(expr, sp, what) {
  tryCatch(expr = suppressWarnings(expr),
           error = function(e) { message(sp, " ", what, ": ", conditionMessage(e)); NA_real_ })
}

# ==============================================================================
# 1. Inputs
# ==============================================================================

p1 <- readRDS(file = P1_PATH)
p2 <- readRDS(file = P2_PATH)

# The comparable flag (section 2) comes from P1's list of non-comparable
# species. Stop if P1 was saved before that list existed: otherwise every
# species would silently be flagged comparable.
non_comparable_species <- attr(x = p1, which = "settings")$non_comparable_species
if (is.null(non_comparable_species)) {
  stop("P1 settings have no non_comparable_species: re-run P1_prepare_cbbc.R first.")
}

# P2 has excluded whole shared-coordinate groups and assigned each BAM survey
# once to its nearest remaining CBBC site. Selection is therefore based on
# the exact retained spatial units used by all subsequent report calculations.
if (!isTRUE(attr(p2, "settings")$exclude_shared_coordinates) ||
    !isTRUE(attr(p2, "settings")$assign_nearest_before_species_selection)) {
  stop("P2 cache predates coordinate exclusion/nearest assignment: re-run P2.")
}
matched_sites <- unique(p2$site_survey$SITEID)
if (any(matched_sites %in% p1$cbbc_sites$SITEID[p1$cbbc_sites$shared_coords])) {
  stop("P3 encountered an ambiguous CBBC site; re-run P1 and P2.")
}
cat("Final unambiguous CBBC sites used for species selection:", length(matched_sites), "\n")

# NA-POPS results release in use (the package version does not identify it)
napops_date_file = file.path(rappdirs::app_dir(appname = "napops")$data(), "date.txt")
if (!file.exists(napops_date_file)) napops::fetch_data()
napops_data_date <- readLines(con = napops_date_file, warn = FALSE)[1]
cat("NA-POPS results release:", napops_data_date, "\n")

# Survey attributes that determine detectability (BAM duration is in seconds)
survey_design <- p2$site_survey |>
  distinct(survey_id, date_time, longitude, latitude, doy, tssr, duration, distance)

#Extract covariates for LARC models
DEG_CRS = "EPSG:4326" # WSG84 lat/lon

timeofday_cov = cov_tod_bin("timeofday")
closed_cov = cov_dynamic_raster(cov_name = "open_closed", raster_dir = file.path(DAT_DIR, "scanfi_biomass_agg"), method = "nearest")
road_cov = cov_static_raster(cov_name = "near_road", raster_path = file.path(DAT_DIR, "all_roads_buffered.tif"), na_in_domain = TRUE)

survey_design = survey_design %>%
  mutate(timeofday = timeofday_cov$get(longitude, latitude, date_time, crs_in = DEG_CRS),
         timeofyear = doy - 152,
         near_road = road_cov$get(longitude, latitude, date_time, crs_in = DEG_CRS),
         biomass = closed_cov$get(longitude, latitude, date_time, crs_in = DEG_CRS) / 200)

# ==============================================================================
# 2. Species compared at matched sites
# ==============================================================================

napops_table <- napops::list_species()
napops_ok    <- napops_table |>
  filter(Removal == 1, Distance == 1) |>
  pull(Species)

# Candidates are defined from CBBC alone (territories at >= MIN_SITES_CBBC
# matched sites), not from whether BAM detected the species: a species never
# detected near the plots is kept, with zero counts, so it cannot drop out of
# the comparison because of its result. detected_nearby records whether any
# matched survey detected it. Family (from NA-POPS) is used by the report to
# define songbirds.
# The occurrence threshold counts distinct CBBC SITEIDs AFTER shared-coordinate
# exclusions and nearest-survey assignment in P2. These are the final sampled
# locations, not all plots with surveys within the matching radius.
# This selects SPECIES only. Every selected species is then compared over all
# final CBBC grids, including grids where spot mapping found no territories.
# (Traill's Flycatcher is a pre-split combination, not a species to compare)
species_candidates <- p1$cbbc_long |>
  filter(SITEID %in% matched_sites, dens_km2 > 0, species != attr(x = p1, which = "settings")$traill_code) |>
  distinct(SITEID, species) |>
  count(species, name = "n_sites_cbbc", sort = TRUE) |>
  filter(n_sites_cbbc >= MIN_SITES_CBBC) |>
  left_join(y = select(napops_table, species = Species, common_name = Common_Name, family = Family), by = "species") |>
  mutate(in_napops       = species %in% napops_ok,
         detected_nearby = species %in% p2$bam_counts$species,
         comparable      = !species %in% non_comparable_species)

cat("Candidate species: ", nrow(species_candidates),
    " | with NA-POPS models: ", sum(species_candidates$in_napops),
    " | detected by a matched BAM survey: ", sum(species_candidates$detected_nearby), "\n", sep = "")
cat("Candidates never detected by a matched BAM survey. Check each code exists in BAM:",
    "a code missing from BAM entirely is a code mismatch, not a true zero.\n")
print(filter(species_candidates, !detected_nearby), n = Inf)

bam_species    <- species_candidates$species
napops_species <- species_candidates |> filter(in_napops) |> pull(species)

# ==============================================================================
# 3. NA-POPS corrections per survey x species
# ==============================================================================

# For each species: availability for every survey (pairwise = TRUE, so each
# od / tssr / duration triple is one survey), the EDR with its 95% CI, and model
# support. Warnings about covariates outside the training range are suppressed
# here and recorded instead as the share of surveys outside it.
corrections <- map(.x = napops_species, .progress = TRUE, .f = function(sp) {
  
  # --- Availability ---
  p <- napops::avail(species = sp, model = AVAIL_MODEL, od = survey_design$doy, tssr = survey_design$tssr,
                     time = survey_design$duration / 60, pairwise = TRUE) |>
    suppressWarnings()
  
  # --- EDR and its 95% CI (sampling uncertainty within this NA-POPS release only) ---
  edr <- try_napops(expr = napops::edr(species = sp, model = EDR_MODEL, road = 0, forest = 0,
                                       quantiles = EDR_QUANTILES, samples = EDR_SAMPLES),
                    sp = sp, what = "EDR")
  
  # --- Training ranges ---
  rem_train <- napops::covariates_removal(species = sp)
  
  list(
    survey = tibble(survey_id = survey_design$survey_id, species = sp,
                    p = as.numeric(p[[3]])),     # columns: TSSR, OD, p
    species = tibble(
      species        = sp,
      edr_m          = if (is.data.frame(edr)) as.numeric(edr$EDR_est) else NA_real_,
      edr_lcl        = if (is.data.frame(edr)) edr[[paste0("EDR_", EDR_QUANTILES[1] * 100)]] else NA_real_,
      edr_ucl        = if (is.data.frame(edr)) edr[[paste0("EDR_", EDR_QUANTILES[2] * 100)]] else NA_real_,
      removal_model  = napops::coef_removal(species = sp, model = AVAIL_MODEL)$Model[1],
      removal_n      = napops::coef_removal(species = sp, model = AVAIL_MODEL)$N[1],
      distance_n     = napops::coef_distance(species = sp, model = EDR_MODEL)$N[1],
      share_od_out   = mean(!between(survey_design$doy, min(rem_train$OD), max(rem_train$OD))),
      share_tssr_out = mean(!between(survey_design$tssr, min(rem_train$TSSR), max(rem_train$TSSR)))
    )
  )
})

species_corr <- map(.x = corrections, .f = "species") |> list_rbind()
survey_p     <- map(.x = corrections, .f = "survey") |> list_rbind()

# ==============================================================================
# 4. Survey x species table: counts and effective areas
# ==============================================================================

# Every retained survey x candidate species found in BAM. The bird table lists
# detections only, so a missing row is a zero count. Counts flagged as errors
# (capped outliers) remove that survey for that species only. Species without
# NA-POPS models keep their counts (used for uncorrected comparisons) with NA
# corrections.
survey_species <- expand_grid(survey_id = survey_design$survey_id, species = bam_species) |>
  left_join(y = survey_design, by = "survey_id") |>
  left_join(y = select(p2$bam_counts, survey_id, species, count, flag_err_count), by = c("survey_id", "species")) |>
  filter(!coalesce(flag_err_count, FALSE)) |>
  mutate(count = coalesce(count, 0)) |>
  select(-flag_err_count) |>
  left_join(y = survey_p, by = c("survey_id", "species")) |>
  left_join(y = select(species_corr, species, edr_m), by = "species") %>%
  # for calculating LARC offsets
  mutate(duration_min = duration / 60,
         distance_km = pmin(1, distance / 1000)) %>%
  arrange(species) # so each block of the data.frame refers to a single species

# Conversion factor from LARC offsets to effective area in km^2. Note that models are in units of birds/ha hence the need for conversion.
OFFSET_CONVERSION_FACTOR = 1 / 100 # converts from ha to km^2

# Add offsets (formatted as effective area in km2)
all_larc_areas = lapply(unique(survey_species$species), function(sp) {
  
  message("beginning ", sp)
  
  # calculate offset
  this_species = survey_species[survey_species$species == sp, ]
  
  # read in LARC fit and extract parameter information. Change species name if necessary
  sp_larc = sp
  if (sp == "HOWR") sp_larc = "NHWR"
  this_fit_filepath = search_for_file(LARC_DIR, paste0(sp_larc, ".rds"))[1] # it shouldn't return more than one result, but if it does, take the first one
  this_fit = readRDS(this_fit_filepath)$full
  
  this_lambda_par_names = paste0("log_lambda_", colnames(this_fit$dat$lambda_covs))
  this_alpha_par_names = paste0("log_alpha_", colnames(this_fit$dat$alpha_covs))
  
  this_r_pars_mat = rmvnorm(BOOT_SAMPLES, this_fit$fit$par, get_cov_matrix(this_fit)) 
  this_r_pars = this_r_pars_mat %>%
    as.data.frame %>%
    set_names(c(this_lambda_par_names, this_alpha_par_names))
  
  offsets_raw = get_offset_boot_mat(this_species,
                                    this_r_pars,
                                    include_road = TRUE,
                                    tod_to_keep = c("nauticaldawn", "sunrise", "morning", "day", "sunset", "nauticaldusk", "night"))
  
  exp(offsets_raw$mean_log_offset) * OFFSET_CONVERSION_FACTOR
  
})

# should line up with the dataframe order as it's been done
survey_species$area_km2_larc = do.call(c, all_larc_areas)

# remove unnecessary columns
survey_species = survey_species %>%
  dplyr::select(survey_id,
                species,
                area_km2_larc)

# Species summary of the corrections as applied to the retained surveys
applied <- survey_species |>
  filter(species %in% napops_species) |>
  group_by(species) |>
  summarise(area_median_km2_larc = median(area_km2_larc, na.rm = TRUE),
            area_q10_km2_larc    = quantile(area_km2_larc, 0.10, na.rm = TRUE),
            area_q90_km2_larc    = quantile(area_km2_larc, 0.90, na.rm = TRUE),
            .groups              = "drop")

species_corrections <- species_corr |>
  left_join(y = applied, by = "species") |>
  left_join(y = select(species_candidates, species, n_sites_cbbc, comparable), by = "species")

# ==============================================================================
# 5. Save
# ==============================================================================

out <- list(species_candidates = species_candidates, survey_species = survey_species,
            species_corrections = species_corrections)
attr(out, "settings") <- list(
  min_sites_cbbc        = MIN_SITES_CBBC,
  boot_samples          = BOOT_SAMPLES,
  created               = Sys.time()
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
saveRDS(object = out, file = OUT_PATH)
message("Saved: ", normalizePath(OUT_PATH))
