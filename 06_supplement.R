# =============================================================================
# 06_supplement.R   Three supplementary tables.
#   TableS7   the function contrasts under three other choices:
#             (a) site means built from at least two quadrats;
#             (b) the 52 analysis sites with latitude and longitude as the only
#                 covariates;
#             (c) every site that has a value, a stage and coordinates (up to
#                 57), with the same two covariates (climate exists only for
#                 the 52)
#   TableS14  raw library size by stage (the reason for rarefying)
#   TableS17  quadrats per site behind each function
# =============================================================================
source("R/00_setup.R")
site <- read.csv("out/site_level.csv"); site <- scale_cov(add_stage(site), site)
full <- add_soil_n(read.csv("data/full_data_by_quadrat.csv")); st <- read.csv("data/site_table.csv")

f <- add_stage(full[full$in_analysis == "yes", ]); rd <- grep("reads", names(f), value = TRUE)
dep <- f %>% group_by(stage) %>% summarise(across(all_of(rd), list(n = ~sum(!is.na(.x)), median = ~median(.x, na.rm = TRUE),
                                                              min = ~min(.x, na.rm = TRUE), max = ~max(.x, na.rm = TRUE)))) %>% as.data.frame()
dep$stage <- STAGE_LABELS[as.character(dep$stage)]
write.csv(dep, "out/TableS14_library_size.csv", row.names = FALSE)

rows <- list()
for (name in names(FUNCTIONS)) { col <- FUNCTIONS[[name]]
  d <- site[!is.na(site[[col]]) & site[[paste0(col, "__n")]] >= 2, ]
  r <- as_pct(contrast_set(lm(as.formula(paste0("log(", col, ") ~ stage + ", COV)), d)))
  rows[[length(rows) + 1]] <- cbind(response = name, sensitivity = "site means from >=2 quadrats", r, n = nrow(d))
  # every site with data for this function, coordinates only
  fa <- full[, setdiff(names(full), c("latitude", "longitude"))] %>% left_join(st[, c("site_id", "latitude", "longitude")], by = "site_id") %>% add_stage()
  s <- fa %>% group_by(site_id, stage, latitude, longitude) %>% summarise(y = mean(.data[[col]], na.rm = TRUE), .groups = "drop") %>%
    filter(!is.nan(y), !is.na(latitude)) %>% as.data.frame()
  s$latitude_s <- (s$latitude - mean(site$latitude)) / sd(site$latitude); s$longitude_s <- (s$longitude - mean(site$longitude)) / sd(site$longitude)
  for (lab in c("52 analysis sites; covariates latitude and longitude only", "every site with a value, a stage and coordinates; covariates latitude and longitude only")) {
    dd <- if (grepl("^52", lab)) s[s$site_id %in% site$site_id, ] else s
    fit <- lm(log(y) ~ stage + latitude_s + longitude_s, dd)   # a site without an age has no stage and drops out here
    rows[[length(rows) + 1]] <- cbind(response = name, sensitivity = lab, as_pct(contrast_set(fit)), n = nobs(fit)) } }
write.csv(do.call(rbind, rows), "out/TableS7_function_sensitivity.csv", row.names = FALSE)

cnt <- site[, c("site_id", "stage", paste0(unname(FUNCTIONS), "__n"))]; names(cnt) <- c("site_id", "stage", names(FUNCTIONS))
cnt$stage <- STAGE_LABELS[as.character(cnt$stage)]
write.csv(cnt, "out/TableS17_measurement_counts.csv", row.names = FALSE)
