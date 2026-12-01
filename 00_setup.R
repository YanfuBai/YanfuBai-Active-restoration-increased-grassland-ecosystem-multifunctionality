# =============================================================================
# 00_setup.R
# Shared definitions for the restoration chronosequence analysis.
# Every other script starts with source("R/00_setup.R"). Run everything from the
# package root (the folder that contains data/, R/ and out/).
#
# Packages: dplyr, lme4, lmerTest, multcomp, vegan, car, ggplot2, patchwork.
# Install once with:
#   install.packages(c("dplyr","lme4","lmerTest","multcomp","vegan","car","ggplot2","patchwork"))
#
# dplyr is attached last on purpose. multcomp attaches MASS, and MASS::select()
# would otherwise hide dplyr::select().
# =============================================================================
suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(multcomp); library(vegan); library(dplyr)
})
dir.create("out", showWarnings = FALSE)

# ---- The design ------------------------------------------------------------
# Five site stages. "reference" is the baseline of every model, so each stage
# coefficient is a contrast against non-degraded grassland. The three restored
# stages follow the brackets used in the submitted paper. The short codes are
# used inside the scripts and the labels in every table and figure.
STAGES <- c("reference", "degraded", "early", "mid", "late")
STAGE_LABELS <- c(reference = "Reference", degraded = "Degraded",
                  early = "Restored 1-3 yr", mid = "Restored 4-6 yr", late = "Restored 7-14 yr")

add_stage <- function(d) {
  d$stage <- ifelse(d$category == "restored",
                    as.character(cut(d$age_years, breaks = c(0, 3, 6, 14), labels = c("early", "mid", "late"))),
                    d$category)
  d$stage <- factor(d$stage, levels = STAGES)
  d
}

# ---- Covariates ------------------------------------------------------------
# Mean annual temperature and precipitation (WorldClim 2.1 at the site), latitude
# and longitude. They stand in for regional environmental gradients. They are
# centred and scaled on the 52 analysis sites so that stage contrasts are
# evaluated at an average site. The same scaling is applied to quadrat tables.
COVARIATES <- c("MAT_C", "MAP_mm", "latitude", "longitude")
COV <- "MAT_C_s + MAP_mm_s + latitude_s + longitude_s"
scale_cov <- function(d, site) {
  for (v in COVARIATES) d[[paste0(v, "_s")]] <- (d[[v]] - mean(site[[v]])) / sd(site[[v]])
  d
}

# ---- The responses ---------------------------------------------------------
# The names on the left are the names used in every table and every figure, and
# the order here is the order of rows and panels everywhere.
# Eight functions. The first four are measured on the plants aboveground, the
# last four on roots and soil (0-10 cm).
FUNCTIONS <- c("Aboveground biomass" = "agb_g_m2", "Forage quality" = "forage_rfv", "Plant C" = "plant_c_percent",
               "Plant N" = "plant_n_percent", "Root C stock" = "root_c_stock_g_m2_0_10cm",
               "Soil C stock" = "soil_total_c_stock_g_m2_0_10cm", "Soil N stock" = "soil_total_n_stock_g_m2_0_10cm",
               "Soil moisture" = "soil_moisture_percent_0_10cm")
ABOVE <- names(FUNCTIONS)[1:4]; BELOW <- names(FUNCTIONS)[5:8]
# Soil N stock (g per m2, 0-10 cm) is not a column of the data files. It is computed here from total
# N (%) and bulk density (g per cm3) in the same way as the soil C stock of the data files, which is
# 1000 x total C x bulk density.
add_soil_n <- function(d) { d$soil_total_n_stock_g_m2_0_10cm <- 1000 * d$soil_tn_percent_0_10cm * d$soil_bd_g_cm3_0_10cm; d }
TAXA <- c(plant = "Plants", bacteria = "Bacteria", fungi = "Fungi")
# Hill numbers of order 0 (richness), 1 and 2: "Plants q0", "Plants q1", ..., "Fungi q2".
DIVERSITY <- setNames(paste0(rep(names(TAXA), each = 3), "_hill_q", 0:2), paste(rep(TAXA, each = 3), paste0("q", 0:2)))

# ---- The contrast set ------------------------------------------------------
# Seven linear contrasts of the stage coefficients, used for every response:
#   each stage against reference (4), the mean of the three restored stages
#   against reference and against degraded (2), and 7-14 yr against 1-3 yr (1).
# "restored (mean of three stages)" is the unweighted mean of the three restored
# stage coefficients, so each age class counts one third whatever its number of
# sites. multcomp::glht computes the contrasts of a linear model and lmerTest
# those of a mixed model. p-values are unadjusted.
contrast_set <- function(fit) {
  cn <- names(if (inherits(fit, "merMod")) fixef(fit) else coef(fit))
  K <- matrix(0, nrow = 7, ncol = length(cn), dimnames = list(c(
    "degraded vs reference", "restored 1-3 yr vs reference", "restored 4-6 yr vs reference", "restored 7-14 yr vs reference",
    "restored (mean of three stages) vs reference", "restored (mean of three stages) vs degraded",
    "restored 7-14 yr vs restored 1-3 yr"), cn))
  K[1, "stagedegraded"] <- 1; K[2, "stageearly"] <- 1; K[3, "stagemid"] <- 1; K[4, "stagelate"] <- 1
  K[5, c("stageearly", "stagemid", "stagelate")] <- 1/3
  K[6, c("stageearly", "stagemid", "stagelate")] <- 1/3; K[6, "stagedegraded"] <- -1
  K[7, "stagelate"] <- 1; K[7, "stageearly"] <- -1
  if (inherits(fit, "merMod")) {
    # Mixed models: t tests with Satterthwaite degrees of freedom (lmerTest), one row per contrast.
    out <- do.call(rbind, lapply(seq_len(nrow(K)), function(i) {
      ct <- lmerTest::contest(fit, K[i, ], joint = FALSE)
      se <- ct[["Std. Error"]]; tq <- qt(0.975, ct[["df"]])
      data.frame(contrast = rownames(K)[i], estimate = ct[["Estimate"]], ci_lo = ct[["Estimate"]] - tq * se,
                 ci_hi = ct[["Estimate"]] + tq * se, p = ct[["Pr(>|t|)"]], df = ct[["df"]]) }))
  } else {
    # Linear models: t tests on the residual degrees of freedom, via multcomp::glht.
    g  <- glht(fit, linfct = K); s <- summary(g, test = adjusted("none")); ci <- confint(g, calpha = univariate_calpha())$confint
    out <- data.frame(contrast = rownames(K), estimate = as.numeric(s$test$coefficients), ci_lo = ci[, "lwr"], ci_hi = ci[, "upr"],
                      p = as.numeric(s$test$pvalues), df = df.residual(fit))
  }
  rownames(out) <- NULL; out
}
# A log-scale contrast is a log ratio. 100*(exp(b)-1) is the percent difference.
as_pct <- function(r) { r$pct <- 100 * (exp(r$estimate) - 1); r$pct_lo <- 100 * (exp(r$ci_lo) - 1); r$pct_hi <- 100 * (exp(r$ci_hi) - 1); r }

# ---- Spatial check ---------------------------------------------------------
# Moran's I on the residuals of a site-level linear model, with inverse
# great-circle-distance weights, row-standardised. A significant I means sites
# close together have similar residuals, which the covariates failed to absorb.
# Two sites share a GPS reading, so distances below 1 km are set to 1 km.
#
# Residuals of a fitted model are not independent draws: fitting the model
# removes part of any spatial pattern. The expectation and variance of I are
# therefore taken under the fitted model (Cliff and Ord 1981, the test for
# regression residuals), with M the residual-maker matrix of the model and k its
# number of coefficients:
#   E(I) = tr(MW) / (n - k)
#   V(I) = [tr(MW M W') + tr(MW MW) + tr(MW)^2] / [(n - k)(n - k + 2)] - E(I)^2
# The p-value is two-sided from the normal approximation. This is the same
# calculation as spdep::lm.morantest(), written out so that no extra package
# is needed.
moran_I <- function(fit, lat, lon) {
  stopifnot(inherits(fit, "lm"), length(lat) == nobs(fit))
  rad <- pi / 180; la <- lat * rad; lo <- lon * rad
  d <- outer(seq_along(la), seq_along(la), function(i, j) {
    a <- sin((la[j] - la[i]) / 2)^2 + cos(la[i]) * cos(la[j]) * sin((lo[j] - lo[i]) / 2)^2
    6371 * 2 * asin(sqrt(a)) })
  d[d < 1] <- 1; W <- 1 / d; diag(W) <- 0; W <- W / rowSums(W)
  X <- model.matrix(fit); e <- as.numeric(resid(fit)); n <- length(e); k <- ncol(X)
  M <- diag(n) - X %*% solve(crossprod(X), t(X)); MW <- M %*% W
  I  <- sum(e * (W %*% e)) / sum(e^2)
  EI <- sum(diag(MW)) / (n - k)
  VI <- (sum(diag(MW %*% M %*% t(W))) + sum(diag(MW %*% MW)) + sum(diag(MW))^2) / ((n - k) * (n - k + 2)) - EI^2
  c(I = I, expected = EI, p = 2 * pnorm(-abs((I - EI) / sqrt(VI))))
}

# ---- Community data --------------------------------------------------------
# The raw OTU tables carry 183 (bacteria) and 185 (fungi) columns. Which column
# belongs to which site and quadrat is recorded in data/inventory_labels.csv
# (the column letter of the sample in the original file). Two samples appear
# twice; the inventory marks the copy to ignore. Returns a list: counts is a
# matrix (quadrats x OTUs) of raw counts for the analysis quadrats.
col_index <- function(loc) {
  letters_ <- sub("column ([A-Z]+).*", "\\1", loc); n <- 0
  for (ch in strsplit(letters_, "")[[1]]) n <- n * 26 + utf8ToInt(ch) - 64
  n - 1   # column A is the OTU id, so column B is sample 1 in the data frame
}
microbe_counts <- function(tax, quad) {
  f <- c(bacteria = "data/raw_tables/bacteria_raw.txt", fungi = "data/raw_tables/fungi_raw.txt")[[tax]]
  R <- read.delim(f, row.names = 1, check.names = FALSE)
  inv <- read.csv("data/inventory_labels.csv")
  lab <- inv %>% filter(source == paste(tax, "OTU table"), status %in% c("design", "added"),
                        is.na(duplicate) | duplicate == "") %>%
    mutate(qid = paste0(site_id, "_", quadrat))
  have <- paste0(quad$site_id, "_", quad$quadrat)[!is.na(quad[[paste0(tax, "_hill_q0")]])]
  lab <- lab[lab$qid %in% have, ]
  stopifnot(!any(duplicated(lab$qid)))
  M <- t(sapply(lab$location, function(l) as.numeric(R[, col_index(l)])))
  dimnames(M) <- list(lab$qid, rownames(R))
  M
}
# Plant cover, quadrat x species. data/plant_cover_matrix.csv is built from the author's survey
# workbook (percent cover, duplicated species rows merged) plus the two sites transcribed from
# field sheets, with Latin names from data/plant_species_key.csv. See data/README.md.
plant_cover <- function(quad) {
  P <- read.csv("data/plant_cover_matrix.csv", row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  P <- t(as.matrix(P))
  P[rownames(P) %in% paste0(quad$site_id, "_", quad$quadrat), ]
}
# Hill numbers of order 0, 1, 2 from a vector of counts or cover.
hill3 <- function(x) { p <- x[x > 0] / sum(x); c(q0 = length(p), q1 = exp(-sum(p * log(p))), q2 = 1 / sum(p^2)) }
