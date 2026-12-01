# =============================================================================
# 03_age.R   Secondary analysis: is there a trend with years since restoration?
# Writes Table S12.
#
# Restored sites only (n = 25; ages 1 to 14, but only two sites older than 7).
#   log(y) ~ age_years + MAT + MAP + latitude + longitude
# The slope is reported as percent change per year. Because the older end of
# the chronosequence rests on so few sites, every site is dropped in turn
# (leave-one-site-out) and the range of the slope and of p is reported, with
# the site whose removal moves the slope most. This checks the stage classes of
# 02_primary.R against a continuous trend with age.
# =============================================================================
source("R/00_setup.R")
site <- read.csv("out/site_level.csv"); quad <- read.csv("out/quadrat_level.csv")
site <- scale_cov(add_stage(site), site); quad <- scale_cov(add_stage(quad), site)

slope_of <- function(col, d, grain, log_scale) {
  y <- if (log_scale) paste0("log(", col, ")") else col
  f <- paste(y, "~ age_years +", COV)
  fit <- if (grain == "site") lm(as.formula(f), d) else lmer(as.formula(paste(f, "+ (1 | site_id)")), d, REML = TRUE)
  # Estimate, 95% interval and p all come from the same t distribution: residual degrees
  # of freedom for the site models, Satterthwaite degrees of freedom for the mixed models.
  cs <- coef(summary(fit)); b <- cs["age_years", "Estimate"]; se <- cs["age_years", "Std. Error"]
  df <- if (grain == "site") df.residual(fit) else cs["age_years", "df"]
  p  <- cs["age_years", ncol(cs)]
  c(b = b, lo = b - qt(0.975, df) * se, hi = b + qt(0.975, df) * se, p = p)
}
rows <- list()
specs <- rbind(data.frame(name = names(DIVERSITY), col = unname(DIVERSITY), grain = "quadrat", log_scale = TRUE),
               data.frame(name = names(FUNCTIONS), col = unname(FUNCTIONS), grain = "site", log_scale = TRUE),
               data.frame(name = "Multifunctionality", col = "multifunctionality", grain = "site", log_scale = FALSE))
for (i in seq_len(nrow(specs))) {
  s <- specs[i, ]; d <- if (s$grain == "site") site else quad
  d <- d[d$category == "restored" & !is.na(d[[s$col]]), ]
  conv <- if (s$log_scale) function(x) 100 * (exp(x) - 1) else identity
  full <- slope_of(s$col, d, s$grain, s$log_scale)
  loo <- t(sapply(sort(unique(d$site_id)), function(x) slope_of(s$col, d[d$site_id != x, ], s$grain, s$log_scale)))
  worst <- which.max(abs(loo[, "b"] - full[["b"]]))
  rows[[i]] <- data.frame(response = s$name, unit = ifelse(s$log_scale, "% per yr", "reference SD per yr"),
    slope = conv(full[["b"]]), ci_lo = conv(full[["lo"]]), ci_hi = conv(full[["hi"]]), p = full[["p"]],
    n_sites = length(unique(d$site_id)),
    loo_slope_min = conv(min(loo[, "b"])), loo_slope_max = conv(max(loo[, "b"])),
    loo_p_min = min(loo[, "p"]), loo_p_max = max(loo[, "p"]),
    most_influential = rownames(loo)[worst], slope_without_it = conv(loo[worst, "b"]), p_without_it = loo[worst, "p"])
}
A <- do.call(rbind, rows); write.csv(A, "out/TableS12_age_slopes.csv", row.names = FALSE); print(A, digits = 3)
