# =============================================================================
# 02_primary.R   The main analysis. Writes Table S1.
#
# One model per response:
#   log(y) ~ stage + MAT + MAP + latitude + longitude
# Hill numbers: quadrats, with a random intercept for site (156 plant, 153
#               bacterial and 154 fungal quadrats at the 52 sites).
# Functions: site means, ordinary least squares (n = 52).
# Multifunctionality: site level, untransformed, since it is already in
#               reference SD units.
#
# Why log? All functions and Hill numbers are positive and right-skewed
# (aboveground biomass spans an order of magnitude). On the log scale a stage
# coefficient is a log ratio, so exp(b) is "stage / reference" and
# 100*(exp(b)-1) is the percent difference, with a confidence interval that
# comes straight from the model.
#
# Also written here:
#   TableS6   the same contrasts with county as a fixed effect in place of the
#             four covariates.
#   TableS8   Moran's I on residuals, tested against the expectation for
#             residuals of the fitted model (see 00_setup.R). For the Hill
#             numbers the residuals are those of the same model fitted to site
#             means of log(y), which has the same fixed effects as the mixed
#             model when every site has three quadrats and near-identical ones
#             otherwise.
#   TableS11  the same contrasts for each of the eight functions in reference
#             SD units. The multifunctionality contrast is their mean.
#   TableS16  variance inflation factors of the site-level model.
# =============================================================================
source("R/00_setup.R"); library(car)
site <- read.csv("out/site_level.csv"); quad <- read.csv("out/quadrat_level.csv")
site <- scale_cov(add_stage(site), site); quad <- scale_cov(add_stage(quad), site)

rows <- list(); mor <- list(); comp <- list(); cty <- list()
keep <- function(name, grain, scale, r, n) { r$response <- name; r$grain <- grain; r$scale <- scale; r$n <- n; r }
both <- function(name, grain, scale, r, rc, n) rbind(cbind(model = "coordinates + climate", keep(name, grain, scale, r, n)),
                                                     cbind(model = "county fixed effect",   keep(name, grain, scale, rc, n)))

for (name in names(DIVERSITY)) {
  col <- DIVERSITY[[name]]; d <- quad[!is.na(quad[[col]]), ]
  fit <- lmer(as.formula(paste0("log(", col, ") ~ stage + ", COV, " + (1 | site_id)")), d, REML = TRUE)
  rows[[name]] <- keep(name, "quadrat", "log", as_pct(contrast_set(fit)), nrow(d))
  # spatial test on the site-level version of the same model (site means of log y)
  d$logy <- log(d[[col]])
  ss <- d %>% group_by(site_id, stage, latitude, longitude, MAT_C_s, MAP_mm_s, latitude_s, longitude_s) %>%
    summarise(logy = mean(logy), .groups = "drop") %>% as.data.frame()
  stopifnot(nrow(ss) == 52)
  mor[[name]] <- data.frame(response = name, t(moran_I(lm(as.formula(paste("logy ~ stage +", COV)), ss), ss$latitude, ss$longitude)))
  fc <- lmer(as.formula(paste0("log(", col, ") ~ stage + county + (1 | site_id)")), d, REML = TRUE)
  cty[[name]] <- both(name, "quadrat", "log", as_pct(contrast_set(fit)), as_pct(contrast_set(fc)), nrow(d))
}

for (name in names(FUNCTIONS)) {
  col <- FUNCTIONS[[name]]; d <- site[!is.na(site[[col]]), ]
  fit <- lm(as.formula(paste0("log(", col, ") ~ stage + ", COV)), d)
  rows[[name]] <- keep(name, "site", "log", as_pct(contrast_set(fit)), nrow(d))
  mor[[name]]  <- data.frame(response = name, t(moran_I(fit, d$latitude, d$longitude)))
  # county in place of coordinates and climate
  fc <- lm(as.formula(paste0("log(", col, ") ~ stage + county")), d)
  cty[[name]] <- both(name, "site", "log", as_pct(contrast_set(fit)), as_pct(contrast_set(fc)), nrow(d))
  # the same function in reference SD units, one of the eight parts of multifunctionality
  z <- make.names(paste0("z_", name)); stopifnot(z %in% names(d))
  fz <- lm(as.formula(paste0(z, " ~ stage + ", COV)), d)
  comp[[name]] <- cbind(component = name, contrast_set(fz))
}

d <- site; nopct <- function(r) { r$pct <- NA; r$pct_lo <- NA; r$pct_hi <- NA; r }
fit <- lm(as.formula(paste("multifunctionality ~ stage +", COV)), d); r <- nopct(contrast_set(fit))
rows[["Multifunctionality"]] <- keep("Multifunctionality", "site", "reference SD", r, nrow(d))
mor[["Multifunctionality"]]  <- data.frame(response = "Multifunctionality", t(moran_I(fit, d$latitude, d$longitude)))
cty[["Multifunctionality"]]  <- both("Multifunctionality", "site", "reference SD", r, nopct(contrast_set(lm(multifunctionality ~ stage + county, d))), nrow(d))

first <- function(x, cols) x[, c(cols, setdiff(names(x), cols))]
T1 <- first(do.call(rbind, rows), "response"); rownames(T1) <- NULL
write.csv(T1, "out/TableS1_contrasts.csv", row.names = FALSE)
write.csv(first(do.call(rbind, cty), c("response", "model")), "out/TableS6_county_sensitivity.csv", row.names = FALSE)
write.csv(do.call(rbind, mor),  "out/TableS8_moran.csv", row.names = FALSE)
write.csv(do.call(rbind, comp), "out/TableS11_multifunctionality_components.csv", row.names = FALSE)
v <- vif(lm(as.formula(paste("log(agb_g_m2) ~ stage +", COV)), site))
write.csv(data.frame(term = rownames(v), GVIF = v[, 1]), "out/TableS16_vif.csv", row.names = FALSE)

# A compact view on the console: percent difference with significance stars
T1$txt <- ifelse(is.na(T1$pct), sprintf("%+.2f", T1$estimate), sprintf("%+.0f%%", T1$pct))
T1$txt <- paste0(T1$txt, ifelse(T1$p < .001, "***", ifelse(T1$p < .01, "**", ifelse(T1$p < .05, "*", ""))))
print(reshape(T1[, c("response", "contrast", "txt")], idvar = "response", timevar = "contrast", direction = "wide"), row.names = FALSE)
