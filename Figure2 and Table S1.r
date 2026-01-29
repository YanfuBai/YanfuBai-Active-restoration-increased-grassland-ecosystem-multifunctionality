# ============================================================
# Restoration recovery analysis + plotting (journal-ready script)
# Model:
#   recovery_index ~ years_c * taxon + (1 | plot_id) + (1 | metric_name)
# Outputs:
#   - analysis_outputs/diversity_q{q}_vs_mfir/ (model tables + summaries + stage summaries)
#   - analysis_outputs/combined_publication_table_fixed_effects.csv
#   - analysis_outputs/combined_plot_data.csv
#   - plot_outputs/figure_grouped_stage_q{q}.pdf (+ stacked q1/q2)
# ============================================================

setwd("~/Desktop")

# ----------------------------
# 0) Inputs / outputs
# ----------------------------
INPUT_WIDE <- "restoration_metrics_clean_wide_v2.csv"
BASE_OUT   <- "analysis_outputs"
PLOT_OUT   <- "plot_outputs"

dir.create(BASE_OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_OUT, showWarnings = FALSE, recursive = TRUE)

# ----------------------------
# 1) Packages
# ----------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
  library(broom.mixed)
  library(performance)
  library(ggrepel)
  library(patchwork)   # for stacked q1/q2 plot
})

# ----------------------------
# 2) Utilities
# ----------------------------
write_csv2 <- function(x, path) {
  readr::write_csv(x, path, na = "")
  message("Wrote: ", path)
}

# ----------------------------
# 3) Bootstrap settings
# ----------------------------
BOOT_CONF      <- 0.95
BOOT_NSIM_MAIN <- 1000  # main model (MFIR vs diversity)
BOOT_NSIM_FUNC <- 300   # per-function models (reduce runtime)
BOOT_NSIM_SUMM <- 1000  # stage-wise mean bootstrap
BOOT_SEED      <- 123

# ----------------------------
# 4) Bootstrap helpers (EN)
# ----------------------------

# EN: Bootstrap percentile confidence intervals for fixed effects (lmer).
add_boot_ci_fixef <- function(tidy_df, model, nsim = 1000, conf = 0.95, seed = 123) {
  set.seed(seed)
  alpha <- (1 - conf) / 2
  
  bb <- tryCatch(
    lme4::bootMer(
      model,
      FUN   = function(fit) lme4::fixef(fit),
      nsim  = nsim,
      type  = "parametric",
      use.u = TRUE
    ),
    error = function(e) {
      message("Bootstrap failed: ", e$message)
      NULL
    }
  )
  
  if (is.null(bb)) {
    tidy_df$conf.low  <- NA_real_
    tidy_df$conf.high <- NA_real_
    return(tidy_df)
  }
  
  ci_mat <- apply(bb$t, 2, stats::quantile,
                  probs = c(alpha, 1 - alpha), na.rm = TRUE)
  
  ci_df <- tibble(
    term      = colnames(bb$t),
    conf.low  = as.numeric(ci_mat[1, ]),
    conf.high = as.numeric(ci_mat[2, ])
  )
  
  tidy_df %>% left_join(ci_df, by = "term")
}

# EN: Bootstrap SE and percentile CI for the mean (used in stage summaries).
boot_mean_ci <- function(x, nsim = 1000, conf = 0.95, seed = 123) {
  x <- x[is.finite(x)]
  if (length(x) < 2) {
    return(tibble(se = NA_real_, conf_low = NA_real_, conf_high = NA_real_))
  }
  set.seed(seed)
  boot_means <- replicate(nsim, mean(sample(x, replace = TRUE)))
  alpha <- (1 - conf) / 2
  
  tibble(
    se        = stats::sd(boot_means),
    conf_low  = unname(stats::quantile(boot_means, probs = alpha)),
    conf_high = unname(stats::quantile(boot_means, probs = 1 - alpha))
  )
}

# ----------------------------
# 5) Load data and define metric sets
# ----------------------------
stopifnot(file.exists(INPUT_WIDE))
dat_wide <- readr::read_csv(INPUT_WIDE, show_col_types = FALSE)

id_cols <- c("plot_id", "quadrat_rep", "treatment_group", "years")
stopifnot(all(id_cols %in% names(dat_wide)))

metric_cols <- setdiff(names(dat_wide), id_cols)
div_cols    <- metric_cols[grepl("_hill_q", metric_cols)]
func_cols   <- setdiff(metric_cols, div_cols)

# Save input snapshot for reproducibility
write_csv2(dat_wide, file.path(BASE_OUT, "restoration_metrics_original_wide.csv"))

# EN: CK means are used as the reference to compute Recovery Index (RI).
ck_means <- dat_wide %>%
  filter(treatment_group == "CK") %>%
  summarise(across(all_of(c(func_cols, div_cols)), ~ mean(.x, na.rm = TRUE)))

# ----------------------------
# 6) Build Recovery Index table (long format)
# ----------------------------
# EN: Convert wide to long, assign taxon for diversity metrics,
# compute RI = 100 * value / CK_mean(metric), and compute MFIR as
# the mean RI across all function metrics within each plot-year.
build_ri_with_taxon <- function(df, diversity_cols, func_cols, div_q = NA_integer_) {
  
  div_long <- df %>%
    select(all_of(id_cols), all_of(diversity_cols)) %>%
    pivot_longer(cols = all_of(diversity_cols),
                 names_to = "metric_name", values_to = "value") %>%
    mutate(
      taxon = case_when(
        str_detect(metric_name, "plant_")    ~ "plants",
        str_detect(metric_name, "fungi_")    ~ "fungi",
        str_detect(metric_name, "bacteria_") ~ "bacteria",
        TRUE ~ NA_character_
      ),
      metric_type = "diversity"
    )
  
  func_long <- df %>%
    select(all_of(id_cols), all_of(func_cols)) %>%
    pivot_longer(cols = all_of(func_cols),
                 names_to = "metric_name", values_to = "value") %>%
    mutate(
      taxon = "other_functions",
      metric_type = "function"
    )
  
  combined <- bind_rows(div_long, func_long)
  
  ck_vec <- ck_means %>%
    select(all_of(c(diversity_cols, func_cols))) %>%
    pivot_longer(everything(), names_to = "metric_name", values_to = "ck_mean")
  
  individual_metrics <- combined %>%
    left_join(ck_vec, by = "metric_name") %>%
    mutate(
      years = readr::parse_number(years),
      recovery_index = 100 * value / ck_mean
    ) %>%
    filter(!is.na(years), !is.na(recovery_index))
  
  mfir_data <- individual_metrics %>%
    filter(metric_type == "function") %>%
    group_by(plot_id, quadrat_rep, treatment_group, years) %>%
    summarise(recovery_index = mean(recovery_index, na.rm = TRUE), .groups = "drop") %>%
    mutate(
      metric_name = "mfir",
      taxon = "function",
      metric_type = "function"
    )
  
  all_ri <- bind_rows(individual_metrics, mfir_data) %>%
    mutate(q_value = div_q)
  
  # Keep per-q RI output; avoid redundant "all_recovery_indices.csv" overwrites
  write_csv2(all_ri, file.path(BASE_OUT, sprintf("all_recovery_indices_q%d.csv", div_q)))
  
  all_ri
}

# ----------------------------
# 7) Stage mapping and term labels
# ----------------------------
stage_map <- c("DG" = "DG", "RG1" = "Early", "RG2" = "Middle", "RG3" = "Late")

pretty_term <- function(term) {
  if (term == "(Intercept)")          return("Intercept (function at mean age)")
  if (term == "taxonplants")          return("Plants (vs function at mean age)")
  if (term == "taxonfungi")           return("Fungi (vs function at mean age)")
  if (term == "taxonbacteria")        return("Bacteria (vs function at mean age)")
  if (term == "years_c")              return("Years since restoration (function)")
  if (term == "years_c:taxonplants")  return("Interaction: Years × Plants")
  if (term == "years_c:taxonfungi")   return("Interaction: Years × Fungi")
  if (term == "years_c:taxonbacteria")return("Interaction: Years × Bacteria")
  term
}

combined_pub <- NULL
combined_plot_data <- NULL

# ----------------------------
# 8) Run one scenario (q)
# ----------------------------
run_scenario <- function(div_q = 0) {
  
  scen <- sprintf("diversity_q%d_vs_mfir", div_q)
  out_dir <- file.path(BASE_OUT, scen)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Diversity metrics for this q
  div_set <- c(sprintf("bacteria_hill_q%d", div_q),
               sprintf("fungi_hill_q%d", div_q),
               sprintf("plant_hill_q%d", div_q))
  div_set <- div_set[div_set %in% div_cols]
  if (length(div_set) == 0) {
    message("No diversity metrics found for q=", div_q, "; skipping.")
    return(NULL)
  }
  
  ri_sub <- build_ri_with_taxon(dat_wide, div_set, func_cols, div_q = div_q) %>%
    filter(treatment_group != "CK") %>%
    mutate(
      years_c = years - mean(years, na.rm = TRUE),
      plot_id = factor(plot_id),
      taxon   = factor(taxon, levels = c("function", "plants", "fungi", "bacteria", "other_functions")),
      stage   = recode(treatment_group, !!!stage_map),
      stage   = factor(stage, levels = c("DG", "Early", "Middle", "Late"))
    ) %>%
    drop_na(years, recovery_index, plot_id, taxon, stage)
  
  write_csv2(ri_sub, file.path(out_dir, "analysis_dataset.csv"))
  
  # --------------------------
  # A) Main model: MFIR vs diversity
  # --------------------------
  model_data <- ri_sub %>% filter(taxon != "other_functions")
  
  m_lmm <- lmer(
    recovery_index ~ years_c * taxon + (1 | plot_id) + (1 | metric_name),
    data = model_data, REML = TRUE
  )
  
  coefs_lmm <- broom.mixed::tidy(m_lmm, conf.int = FALSE, effects = "fixed") %>%
    add_boot_ci_fixef(m_lmm, nsim = BOOT_NSIM_MAIN, conf = BOOT_CONF, seed = BOOT_SEED + div_q)
  
  write_csv2(coefs_lmm, file.path(out_dir, "lmm_fixed_effects_mfir.csv"))
  write_csv2(as.data.frame(VarCorr(m_lmm)), file.path(out_dir, "lmm_variance_components_mfir.csv"))
  capture.output(summary(m_lmm), file = file.path(out_dir, "lmm_summary_printout_mfir.txt"))
  
  r2 <- tryCatch(performance::r2_nakagawa(m_lmm), error = function(e) NULL)
  pub_mfir <- coefs_lmm %>%
    mutate(term_raw = term, term = vapply(term_raw, pretty_term, character(1))) %>%
    transmute(
      scenario = scen,
      term, term_raw,
      estimate, std_error = std.error,
      conf_low = conf.low, conf_high = conf.high,
      p_value = p.value,
      r2_marginal = if (!is.null(r2)) unname(r2$R2_marginal) else NA_real_,
      r2_conditional = if (!is.null(r2)) unname(r2$R2_conditional) else NA_real_,
      AIC = AIC(m_lmm), BIC = BIC(m_lmm),
      logLik = as.numeric(logLik(m_lmm)),
      N = nobs(m_lmm)
    )
  
  # --------------------------
  # B) Per-function models: diversity vs each function metric
  # --------------------------
  pub_funcs_list <- list()
  
  for (func in func_cols) {
    model_data_func <- ri_sub %>% filter(metric_name %in% c(func, div_set))
    if (nrow(model_data_func) < 10) next
    
    m_func <- lmer(
      recovery_index ~ years_c * taxon + (1 | plot_id) + (1 | metric_name),
      data = model_data_func, REML = TRUE
    )
    
    coefs_func <- broom.mixed::tidy(m_func, conf.int = FALSE, effects = "fixed") %>%
      add_boot_ci_fixef(m_func, nsim = BOOT_NSIM_FUNC, conf = BOOT_CONF,
                        seed = BOOT_SEED + div_q + match(func, func_cols))
    
    write_csv2(coefs_func, file.path(out_dir, sprintf("lmm_fixed_effects_func_%s.csv", func)))
    capture.output(summary(m_func), file = file.path(out_dir, sprintf("lmm_summary_printout_func_%s.txt", func)))
    
    r2f <- tryCatch(performance::r2_nakagawa(m_func), error = function(e) NULL)
    
    pub_funcs_list[[func]] <- coefs_func %>%
      mutate(term_raw = term, term = vapply(term_raw, pretty_term, character(1))) %>%
      transmute(
        scenario = paste0(scen, "_", func),
        term, term_raw,
        estimate, std_error = std.error,
        conf_low = conf.low, conf_high = conf.high,
        p_value = p.value,
        r2_marginal = if (!is.null(r2f)) unname(r2f$R2_marginal) else NA_real_,
        r2_conditional = if (!is.null(r2f)) unname(r2f$R2_conditional) else NA_real_,
        AIC = AIC(m_func), BIC = BIC(m_func),
        logLik = as.numeric(logLik(m_func)),
        N = nobs(m_func)
      )
  }
  
  pub_all <- bind_rows(pub_mfir, bind_rows(pub_funcs_list))
  write_csv2(pub_all, file.path(out_dir, "publication_table_fixed_effects.csv"))
  combined_pub <<- bind_rows(combined_pub, pub_all)
  
  # --------------------------
  # C) Stage summary for plotting (bootstrap mean CI)
  # --------------------------
  plot_means <- ri_sub %>%
    group_by(metric_name, taxon, plot_id, stage) %>%
    summarise(plot_mean = mean(recovery_index, na.rm = TRUE), .groups = "drop")
  
  summ <- plot_means %>%
    group_by(metric_name, taxon, stage) %>%
    summarise(
      mean = mean(plot_mean, na.rm = TRUE),
      std  = sd(plot_mean,  na.rm = TRUE),
      n    = n(),
      boot = list(boot_mean_ci(plot_mean, nsim = BOOT_NSIM_SUMM, conf = BOOT_CONF,
                               seed = BOOT_SEED + div_q * 10000 + cur_group_id())),
      .groups = "drop"
    ) %>%
    unnest_wider(boot) %>%
    mutate(q_value = div_q)
  
  write_csv2(summ, file.path(out_dir, "grouped_stage_summary.csv"))
  combined_plot_data <<- bind_rows(combined_plot_data, summ)
  
  message("Finished scenario: ", scen)
  summ
}

# ----------------------------
# 9) Run batch and export combined tables
# ----------------------------
q0_data <- tryCatch(run_scenario(0), error = function(e) { message("Error q0: ", e$message); NULL })
q1_data <- tryCatch(run_scenario(1), error = function(e) { message("Error q1: ", e$message); NULL })
q2_data <- tryCatch(run_scenario(2), error = function(e) { message("Error q2: ", e$message); NULL })

all_plot_data <- bind_rows(q0_data, q1_data, q2_data)

# EN: Map selected function metrics into plant vs soil groups (for color coding in figures).
all_plot_data <- all_plot_data %>%
  mutate(metric_group = case_when(
    metric_name %in% c("agb", "plant_c", "plant_n", "root_c_stock", "forage_rfv") ~ "plant",
    metric_name %in% c("soil_cn_ratio", "soil_moisture", "soil_total_c_stock") ~ "soil",
    TRUE ~ NA_character_
  ))

write_csv2(all_plot_data, file.path(BASE_OUT, "combined_plot_data.csv"))

if (!is.null(combined_pub) && nrow(combined_pub) > 0) {
  combined_pub_final <- combined_pub %>%
    select(scenario, term, term_raw, estimate, std_error, conf_low, conf_high, p_value,
           r2_marginal, r2_conditional, AIC, BIC, logLik, N)
  
  write_csv2(combined_pub_final, file.path(BASE_OUT, "combined_publication_table_fixed_effects.csv"))
}

message("\nAll batch scenarios complete. Outputs saved under: ", normalizePath(BASE_OUT), "\n")

# ============================================================
# Drawing script (adjusted fonts, plant/soil color, label optimization)
# ============================================================

INPUT_CSV <- file.path(BASE_OUT, "combined_plot_data.csv")
OUT_DIR <- "plot_outputs"

#pkgs <- c("tidyverse", "ggplot2", "ggrepel", "patchwork")
#for (p in pkgs) {
#  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
#  library(p, character.only = TRUE)
#}

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

dat <- readr::read_csv(INPUT_CSV, show_col_types = FALSE)

# If group_category does not exist but metric_group does, provide compatibility
if (!("group_category" %in% names(dat)) && ("metric_group" %in% names(dat))) {
  dat <- dat %>% mutate(group_category = metric_group)
}

req_cols <- c("stage", "taxon", "metric_name", "mean", "se", "q_value")
missing <- setdiff(req_cols, names(dat))
if (length(missing) > 0) stop("Missing required columns: ", paste(missing, collapse = ", "))

stage_levels <- c("DG", "Early", "Middle", "Late")
dat <- dat %>%
  mutate(
    stage = factor(stage, levels = stage_levels),
    taxon = as.character(taxon),
    metric_name = as.character(metric_name),
    q_value = as.integer(q_value),
    group_category = if ("group_category" %in% names(.)) as.character(group_category) else NA_character_
  )

# Original taxon colors
taxon_colors <- c(
  "function" = "#000000",
  "plants" = "#26c9ce",
  "fungi" = "#7daf00",
  "bacteria" = "#fa776e"
)
taxon_labels <- c(
  "function" = "MFRI",
  "plants" = "Plants",
  "fungi" = "Fungi",
  "bacteria" = "Bacteria"
)

# Combined colors: taxon + plant/soil grayscale
combined_color_values <- c(taxon_colors, "plant" = "#888888", "soil" = "#303030")
combined_labels <- c(taxon_labels, "plant" = "Plant metrics", "soil" = "Soil metrics")
combined_breaks <- names(combined_color_values)

# -------------------------
# User editable: Specify colors for each other_functions (metric_name) (add/delete/modify as needed)
# Example:
#   "Forage RFV" = "#377EB8"       (Blue)
#   "Root C stock" = "#FF7F00"     (Orange)
#   "Soil CN ratio" = "#4E4E4E"    (Dark Gray)
#   "Plant N" = "#984EA3"          (Purple)
# If certain metric_names are not listed, the script will automatically assign a set of bright colors to them.
# -------------------------
USER_FUNC_COLORS <- c(
  "Forage RFV"        = "#ff9b39",
  "AGB"               = "#ea4a4c",
  "Plant C"           = "#72ae57",
  "Soil moisture"     = "#ae653c",
  "Soil total C stock"= "#f685c0",
  "Root C stock"      = "#4185bb",
  "Soil CN ratio"     = "#af75b7",
  "Plant N"           = "#595959"
)
# -------------------------

# ============================================
# Plotting function
# ============================================
make_plot_for_q <- function(q, max_func_labels = 30) {
  dfq <- dat %>% filter(q_value == q)
  if (nrow(dfq) == 0) { warning("No data for q=", q); return(NULL) }
  
  present_order <- intersect(stage_levels, as.character(sort(unique(dfq$stage))))
  if (length(present_order) == 0) present_order <- sort(unique(as.character(dfq$stage)))
  last_stage <- tail(present_order, 1)
  
  summ <- dfq %>% mutate(xpos = as.numeric(stage))
  
  # Extract Late stage points for guide lines
  late_points <- summ %>% filter(stage == "Late")
  
  # Main labels EMF + biodiversity
  main_lab_data <- late_points %>% filter(taxon %in% c("function","plants","fungi","bacteria")) %>%
    distinct(taxon, .keep_all = TRUE) %>%
    mutate(label = case_when(
      taxon == "function" ~ "EMF",
      taxon == "plants" ~ "Plants",
      taxon == "fungi" ~ "Fungi",
      taxon == "bacteria" ~ "Bacteria",
      TRUE ~ taxon
    ))
  
  # other_functions labels
  func_candidates <- summ %>% filter(taxon == "other_functions") %>%
    mutate(se = ifelse(is.na(se), 0, se)) %>%
    group_by(metric_name) %>% slice_tail(n = 1) %>% ungroup()
  
  n_funcs <- nrow(func_candidates)
  func_lab_data <- if (n_funcs == 0) func_candidates[0, ] else func_candidates %>% mutate(label = metric_name)
  
  # ===========================
  # Assign colors to other_functions: Prioritize USER_FUNC_COLORS; use automatic bright palette for unlisted ones
  # ===========================
  func_names <- sort(unique(summ$metric_name[summ$taxon == "other_functions"]))
  func_colors <- character(0)
  if (length(func_names) > 0) {
    # Ensure USER_FUNC_COLORS exists and is a named vector
    user_map <- if (exists("USER_FUNC_COLORS") && is.character(USER_FUNC_COLORS) && !is.null(names(USER_FUNC_COLORS))) USER_FUNC_COLORS else character(0)
    # Extract user-specified colors (if any)
    specified <- intersect(func_names, names(user_map))
    if (length(specified) > 0) {
      func_colors <- user_map[specified]
    } else {
      func_colors <- character(0)
    }
    # Remaining unspecified metrics
    remaining <- setdiff(func_names, names(func_colors))
    if (length(remaining) > 0) {
      # Automatically generate a set of bright and high-contrast colors (based on a set of friendly colors)
      base_colors <- c("#e52628", "#FF7F00", "#984EA3", "#4E4E4E", "#66C2A5", "#aa5f33", "#4587bd", "#f787c2", "#A6CEE3", "#1F78B4")
      palette_needed <- grDevices::colorRampPalette(base_colors)(length(remaining))
      names(palette_needed) <- remaining
      func_colors <- c(func_colors, palette_needed)
    }
    # Arrange func_colors in the order of func_names
    func_colors <- func_colors[func_names]
  }
  message("\n虚线功能及对应颜色 (q=", q, "):")
  print(func_colors)
  
  # Base plot
  p <- ggplot() +
    geom_hline(yintercept = 100, linetype = "solid", linewidth = 0.4)
  
  # other_functions lines/error bars (using metric_name as color key)
  p <- p +
    geom_errorbar(
      data = summ %>% filter(taxon == "other_functions"),
      aes(x = stage, ymin = mean - se, ymax = mean + se, group = metric_name, color = metric_name),
      width = 0.12, linewidth = 0.35, alpha = 0.95, show.legend = FALSE
    ) +
    geom_line(
      data = summ %>% filter(taxon == "other_functions"),
      aes(x = stage, y = mean, group = metric_name, color = metric_name),
      linewidth = 0.5, linetype = "dashed", alpha = 0.95, show.legend = FALSE
    ) +
    geom_point(
      data = summ %>% filter(taxon == "other_functions"),
      aes(x = stage, y = mean, group = metric_name, color = metric_name),
      size = 1.5, alpha = 0.95, show.legend = FALSE
    )
  
  # Main lines (EMF + plants/fungi/bacteria)
  for (tax in c("function", "plants", "fungi", "bacteria")) {
    df_tax <- summ %>% filter(taxon == tax)
    line_color <- taxon_colors[[tax]]
    shade_alpha <- 0.2
    
    p <- p + geom_ribbon(
      data = df_tax,
      aes(x = as.numeric(stage), ymin = mean - se, ymax = mean + se, group = metric_name),
      fill = line_color, alpha = shade_alpha
    ) +
      geom_line(
        data = df_tax,
        aes(x = as.numeric(stage), y = mean, group = metric_name),
        color = line_color, linewidth = 0.7
      ) +
      geom_point(
        data = df_tax,
        aes(x = as.numeric(stage), y = mean, group = metric_name),
        color = line_color, size = 2
      )
  }
  
  # color scale (merge taxon colors with other_functions colors)
  p <- p +
    scale_color_manual(
      name = NULL,
      values = c(combined_color_values, func_colors),
      breaks = c(combined_breaks, func_names),
      labels = c(combined_labels, func_names),
      na.translate = FALSE
    ) +
    labs(
      x = "Restoration stage",
      y = "Recovery Index (% of Intact mean)",
      title = paste0("Recovery by Stage: Diversity (q=", q, ") vs Functions"),
      caption = "Colored dashed lines: individual function metrics (other functions)"
    ) +
    theme_minimal(base_size = 16) +
    theme(
      legend.position = "bottom",
      axis.title = element_text(size = 18),
      axis.text = element_text(size = 14),
      plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
      plot.caption = element_text(size = 12),
      legend.text = element_text(size = 14),
      panel.grid = element_line(linewidth = 0.3),
      plot.margin = margin(t = 5, r = 25, b = 5, l = 5),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    coord_cartesian(xlim = c(1, max(as.numeric(summ$stage)) + 0.3), clip = "off") +
    scale_x_discrete(expand = expansion(mult = c(0.02, 0.02)))
  
  # Fix right-side x position, close to the last point
  right_x <- max(as.numeric(summ$stage)) + 0.15
  
  # Main labels arranged vertically
  if (nrow(main_lab_data) > 0) {
    main_lab_data <- main_lab_data %>%
      arrange(desc(mean)) %>%
      mutate(y_label = seq(max(mean), min(mean), length.out = n()))
    
    p <- p +
      geom_segment(
        data = main_lab_data,
        aes(x = as.numeric(stage), xend = right_x, y = mean, yend = y_label, color = taxon),
        linetype = "dashed", size = 0.3, show.legend = FALSE
      ) +
      geom_text(
        data = main_lab_data,
        aes(x = right_x, y = y_label, label = label, color = taxon),
        hjust = 0, size = 4.5, show.legend = FALSE
      )
  }
  
  # other_functions labels arranged vertically
  if (nrow(func_lab_data) > 0) {
    func_lab_data <- func_lab_data %>%
      arrange(desc(mean)) %>%
      mutate(y_label = seq(max(mean), min(mean), length.out = n()))
    
    p <- p +
      geom_segment(
        data = func_lab_data,
        aes(x = as.numeric(stage), xend = right_x, y = mean, yend = y_label, color = metric_name),
        linetype = "dashed", size = 0.25, show.legend = FALSE
      ) +
      geom_text(
        data = func_lab_data,
        aes(x = right_x, y = y_label, label = label, color = metric_name),
        hjust = 0, size = 3.2, show.legend = FALSE
      )
  }
  
  return(p)
}

# ============================================
# produce and save plots
# ============================================
plots <- list()
for (q in c(0,1,2)) {
  p <- make_plot_for_q(q, max_func_labels = 30)
  if (is.null(p)) next
  plots[[paste0("q", q)]] <- p
  out_pdf <- file.path(OUT_DIR, paste0("figure_grouped_stage_q", q, ".pdf"))
  ggplot2::ggsave(filename = out_pdf, plot = p, width = 10, height = 5.2, bg = "white", dpi = 400)
  message("Saved: ", out_pdf)
}

# combined
# Modification: Only stack q1 and q2 (q1 on top, q2 on bottom) and save as a single combined plot if both q1 and q2 exist.
if (all(paste0("q", c(1,2)) %in% names(plots))) {
  combined <- plots$q1 / plots$q2
  out_combined <- file.path(OUT_DIR, "figure_grouped_stage_q1_q2_stacked.pdf")
  ggplot2::ggsave(filename = out_combined, plot = combined, width = 10, height = 10, bg = "white", dpi = 400)
  message("Saved stacked q1/q2: ", out_combined)
} else {
  message("q1 and q2 plots not both present; skipped stacked combined image.")
}

message("Done. Files in: ", normalizePath(OUT_DIR))
