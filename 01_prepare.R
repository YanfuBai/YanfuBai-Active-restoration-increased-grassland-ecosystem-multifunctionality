# =============================================================================
# 01_prepare.R
# Build the two analysis tables from dataset v7.
#   out/quadrat_level.csv : 156 quadrats; diversity is analysed at this grain.
#   out/site_level.csv    : 52 sites; functions are the mean of a site's quadrats,
#                           and the multifunctionality index is built here.
# Multifunctionality is the mean of the eight functions after each is expressed
# as its difference from the reference-site mean in units of the reference-site
# SD (z = (x - mean_ref) / sd_ref). Zero is the reference mean. Gains in some
# functions and losses in others cancel in the mean, so the index is a net
# amount relative to reference.
# =============================================================================
source("R/00_setup.R")

quad <- read.csv("data/analysis_by_quadrat.csv")
# The two library-size columns of the analysis file are filled for only a few
# quadrats. The complete values are in the full file, so they are taken from there.
# Soil N stock is computed from two columns of the full file (see 00_setup.R). Soil C:N is not analysed.
full <- add_soil_n(read.csv("data/full_data_by_quadrat.csv"))
# the soil C stock of the data files follows the same formula, to rounding
stopifnot(max(abs(1000 * full$soil_tc_percent_0_10cm * full$soil_bd_g_cm3_0_10cm - full$soil_total_c_stock_g_m2_0_10cm), na.rm = TRUE) < 1e-6)
reads <- full[, c("site_id", "quadrat", "bacteria_reads", "fungi_reads", "soil_total_n_stock_g_m2_0_10cm")]
stopifnot(!anyDuplicated(reads[, c("site_id", "quadrat")]))
quad <- quad[, setdiff(names(quad), c("bacteria_reads", "fungi_reads", "soil_cn_ratio_0_10cm"))] %>% left_join(reads, by = c("site_id", "quadrat"))
site_tab <- read.csv("data/site_table.csv") %>% dplyr::filter(in_analysis == "yes") %>%
  dplyr::select(site_id, MAT_C, MAP_mm, elevation_m, latitude, longitude)
quad <- quad %>% left_join(site_tab, by = "site_id") %>% add_stage()
stopifnot(nrow(quad) == 156, !anyNA(quad$stage), !anyNA(quad[, COVARIATES]))
# a library size is present exactly where the Hill numbers are
stopifnot(identical(is.na(quad$bacteria_reads), is.na(quad$bacteria_hill_q0)), identical(is.na(quad$fungi_reads), is.na(quad$fungi_hill_q0)))

cols <- c(unname(FUNCTIONS), unname(DIVERSITY))
site <- quad %>%
  group_by(site_id, county, category, stage, age_years, MAT_C, MAP_mm, elevation_m, latitude, longitude) %>%
  # The counts come first. summarise() works through its arguments in order, and once a
  # column has been replaced by its mean there is nothing left to count.
  summarise(across(all_of(unname(FUNCTIONS)), ~ sum(!is.na(.x)), .names = "{.col}__n"),
            across(all_of(cols), ~ mean(.x, na.rm = TRUE)),
            .groups = "drop") %>% as.data.frame()
site[sapply(site, is.numeric)] <- lapply(site[sapply(site, is.numeric)], function(x) { x[is.nan(x)] <- NA; x })
stopifnot(nrow(site) == 52)
ncols <- paste0(unname(FUNCTIONS), "__n")
stopifnot(all(site[, ncols] >= 1), all(site[, ncols] <= 3), !anyNA(site[, unname(FUNCTIONS)]))

ref <- site[site$stage == "reference", ]
# Column names are made syntactic here (z_Forage.quality, not "z_Forage quality"), which is
# also what read.csv() would turn them into, so every script refers to one name.
ZCOL <- function(k) make.names(paste0("z_", k))
for (k in names(FUNCTIONS)) { v <- FUNCTIONS[[k]]
  site[[ZCOL(k)]] <- (site[[v]] - mean(ref[[v]], na.rm = TRUE)) / sd(ref[[v]], na.rm = TRUE) }
zc <- ZCOL(names(FUNCTIONS))
site$multifunctionality <- rowMeans(site[, zc], na.rm = TRUE)
stopifnot(!anyNA(site[, zc]))

write.csv(site, "out/site_level.csv", row.names = FALSE)
write.csv(quad, "out/quadrat_level.csv", row.names = FALSE)
print(table(site$stage))
cat("multifunctionality built from", length(zc), "functions at every site\n")
