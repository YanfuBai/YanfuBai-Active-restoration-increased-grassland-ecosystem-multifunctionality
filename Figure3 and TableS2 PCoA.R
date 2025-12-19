# -------------------------------
# Fungi PCoA + Distance to centroid (auto-display PC1/PC2 explained variance)
# -------------------------------

# Read OTU abundance table
bac.otu <- read.delim("fungi.txt", row.names = 1, check.names = FALSE)

# Read environmental factors / grouping information table
env.df <- read.csv("Samples group category.csv", row.names = 1, check.names = FALSE)

# Sample ID source: prefer the Plots column; otherwise use row names
sample_ids <- if ("Plots" %in% colnames(env.df)) env.df$Plots else rownames(env.df)

# Keep only the samples shared by both tables (intersection)
common_samples <- intersect(colnames(bac.otu), sample_ids)

# If you want to see which samples are extra/missing on either side, uncomment:
# setdiff(colnames(bac.otu), sample_ids)  # In OTU table but not in grouping table
# setdiff(sample_ids, colnames(bac.otu))  # In grouping table but not in OTU table
# length(common_samples)

# Subset OTU table and env.df, and strictly align the order
bac.otu <- bac.otu[, common_samples, drop = FALSE]
env.df  <- env.df[match(common_samples, sample_ids), , drop = FALSE]

# Transpose OTU table (samples as rows, OTUs as columns)
bac.otu <- t(bac.otu)

# ✅ At this point, nrow(bac.otu) should equal nrow(env.df)
stopifnot(nrow(bac.otu) == nrow(env.df))

# Add grouping information 'site' into the OTU table
bac.otu1 <- data.frame(bac.otu, site = env.df$site, check.names = FALSE)


# Aggregate by 'site' and compute mean abundance
bac.otu2 <- aggregate(. ~ site, bac.otu1, mean)

# Set row names to 'site'
rownames(bac.otu2) <- bac.otu2$site

# Keep only site + grouping information in env.df, and ensure site is unique
env.meta <- env.df
if ("Plots" %in% colnames(env.meta)) env.meta$Plots <- NULL
env.meta <- unique(env.meta)

# Merge the mean-abundance OTU table with the grouping information table
bac.otu3 <- merge(bac.otu2, env.meta, by = "site")
rownames(bac.otu3) <- bac.otu3$site

# -------------------------------
# Key: only keep OTU/ASV abundance columns for distance calculation
# (avoid hard-coding removal like deleting the 12722nd column)
# -------------------------------
otu_cols <- setdiff(colnames(bac.otu2), "site")   # In bac.otu2, all columns except site are OTU columns
bac.mat  <- as.data.frame(bac.otu3[, otu_cols, drop = FALSE])

# Grouping vector
group_raw <- bac.otu3$Years

# -------------------------------
# Bray-Curtis / Jaccard distance + betadisper
# -------------------------------
library(vegan)

dist_mat <- vegdist(bac.mat, method = "bray")

# Distance to group centroids (within-group dispersion)
mod <- betadisper(dist_mat, group_raw)

### ADD: Save and print PERMDISP results (does not change your original call; just stores them for output/export)
permdisp_anova <- anova(mod)
permdisp_tukey <- TukeyHSD(mod)
p_dis <- permutest(mod, pairwise = TRUE, permutations = 999)  # You already use p_dis below; reuse it here

cat("\n========== PERMDISP (betadisper) : ANOVA ==========\n")
print(permdisp_anova)
cat("\n========== PERMDISP (betadisper) : TukeyHSD ==========\n")
print(permdisp_tukey)
cat("\n========== PERMDISP (betadisper) : permutest ==========\n")
print(p_dis)

# -------------------------------
# Automatically compute PCoA1 / PCoA2 explained variance (%) — strictly matching mod$vectors
# -------------------------------
eig <- mod$eig
eig_perc <- eig / sum(eig) * 100
pc1 <- round(eig_perc[1], 2)
pc2 <- round(eig_perc[2], 2)

print(c(PC1 = pc1, PC2 = pc2))

# ANOVA + multiple comparisons + permutation test
anova(mod)
TukeyHSD(mod)
p_dis <- permutest(mod, pairwise = TRUE, permutations = 999)

# -------------------------------
# PERMANOVA
# -------------------------------
library(pairwiseAdonis)

adonis2(bac.mat ~ group_raw, method = "bray")

### ADD: Save and print overall PERMANOVA (equivalent to your original line, just stored)
permanova_all <- adonis2(bac.mat ~ group_raw, method = "bray", permutations = 999)
cat("\n========== PERMANOVA (adonis2) : overall ==========\n")
print(permanova_all)

p_perma <- pairwiseAdonis::pairwise.adonis(
  bac.mat, group_raw,
  sim.method = "bray",
  p.adjust.m = "BH"
)

### ADD: Print pairwise PERMANOVA
cat("\n========== PERMANOVA (pairwise.adonis) : pairwise ==========\n")
print(p_perma)

# -------------------------------
# Prepare plotting data: PCoA coordinates + group mean points
# -------------------------------
dt <- data.frame(mod$vectors, group = group_raw, check.names = FALSE)

library(doBy)
mean_df <- summaryBy(PCoA1 + PCoA2 ~ group, dt, FUN = base::mean)

dt1 <- merge(dt, mean_df, by = "group")

# Automatically rename the last two columns (mean columns)
idx <- (ncol(dt1) - 1):ncol(dt1)
colnames(dt1)[idx] <- c("PCoA1.mean", "PCoA2.mean")

# -------------------------------
# Display group labels (for legend) + set order
# -------------------------------
group_levels <- c("DG", "RG1", "RG2", "RG3", "CK")
group_labels <- c("Degraded", "Early", "Middle", "Late", "Intact")

dt1$group <- factor(dt1$group, levels = group_levels, labels = group_labels)

# The distance plot must use the same group labels
distence <- data.frame(dis = mod$distances, group = group_raw)
distence$group <- factor(distence$group, levels = group_levels, labels = group_labels)

# -------------------------------
# Plotting
# -------------------------------
library(ggplot2)
library(patchwork)
library(dplyr)
library(colorspace)

# Define theme (larger font + margins)
mytheme <- theme_bw(base_size = 28) +
  theme(
    legend.title = element_blank(),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title = element_text(size = 22, face = "bold"),
    axis.text  = element_text(size = 22, color = "black"),
    plot.margin = margin(20, 20, 20, 20)
  )

# Define colors (order corresponds to group_labels)
cols <- c("#be564a", "#f9b483", "#576289", "#6c958f", "#3e9fd1")
cols_darker  <- darken(cols, amount = 0.4)
cols_lighter <- lighten(cols, amount = 0.35)

# ✅ Convex hull data for each group
hull_df <- dt1 %>%
  group_by(group) %>%
  slice(chull(PCoA1, PCoA2)) %>%
  ungroup()

hull_df$fill_col   <- cols_lighter[as.numeric(hull_df$group)]
hull_df$border_col <- cols[as.numeric(hull_df$group)]

# PCoA plot (axis labels automatically show explained variance)
p1 <- ggplot(dt1, aes(x = PCoA1, y = PCoA2)) +
  geom_polygon(
    data = hull_df,
    aes(x = PCoA1, y = PCoA2, group = group),
    fill  = hull_df$fill_col,
    color = hull_df$border_col,
    alpha = 0.2,
    size = 1,
    linetype = "solid"
  ) +
  geom_point(aes(fill = group, color = group),
             shape = 21, size = 5, stroke = 0.8) +
  geom_point(aes(x = PCoA1.mean, y = PCoA2.mean, fill = group, color = group),
             shape = 24, size = 6, stroke = 0.9) +
  scale_fill_manual(values = cols) +
  scale_color_manual(values = cols_darker) +
  labs(
    x = paste0("PC1 (", pc1, "%)"),
    y = paste0("PC2 (", pc2, "%)")
  ) +
  mytheme

# Distance-to-centroid plot
p2 <- ggplot(distence, aes(x = group, y = dis, fill = group)) +
  stat_boxplot(geom = "errorbar",
               position = position_dodge(width = 0.2),
               width = 0, size = 0.6) +
  geom_boxplot(color = "black", size = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = group),
              shape = 21, size = 3.8, stroke = 0.6,
              width = 0.2, alpha = 0.8) +
  scale_fill_manual(values = cols) +
  scale_color_manual(values = cols_darker) +
  labs(y = "Distance to centroid", x = NULL) +
  mytheme +
  theme(legend.position = "none")

# Combine and save
combined <- p1 + p2 + plot_layout(ncol = 2, widths = c(1, 1))
ggsave("PCoA_and_Distance_combined_fungi.pdf", combined, width = 16, height = 6)

### ADD: Optional — export PERMDISP / PERMANOVA results to a text file
sink("PERMANOVA_PERMDISP_results_fungi.txt")
cat("PCoA explained variance (%):\n")
print(c(PC1 = pc1, PC2 = pc2))

cat("\nPERMDISP ANOVA:\n");      print(permdisp_anova)
cat("\nPERMDISP TukeyHSD:\n");  print(permdisp_tukey)
cat("\nPERMDISP permutest:\n"); print(p_dis)

cat("\nPERMANOVA overall (adonis2):\n"); print(permanova_all)
cat("\nPERMANOVA pairwise:\n");         print(p_perma)
sink()



# -------------------------------
# Bacteria PCoA + Distance to centroid (auto-display PC1/PC2 explained variance)
# -------------------------------

# Read OTU abundance table
bac.otu <- read.delim("bacteria.txt", row.names = 1, check.names = FALSE)

# Read environmental factors / grouping information table
env.df <- read.csv("Samples group category.csv", row.names = 1, check.names = FALSE)

# Sample ID source: prefer the Plots column; otherwise use row names
sample_ids <- if ("Plots" %in% colnames(env.df)) env.df$Plots else rownames(env.df)

# Keep only samples shared by both tables (intersection)
common_samples <- intersect(colnames(bac.otu), sample_ids)

# (Optional) Check mismatched samples: uncomment to view
# setdiff(colnames(bac.otu), sample_ids)   # In OTU table but not in grouping table
# setdiff(sample_ids, colnames(bac.otu))   # In grouping table but not in OTU table
# length(common_samples)

# Subset OTU table and env.df, and strictly align the order
bac.otu <- bac.otu[, common_samples, drop = FALSE]
env.df  <- env.df[match(common_samples, sample_ids), , drop = FALSE]

# Transpose OTU table (samples as rows, OTUs as columns)
bac.otu <- t(bac.otu)

# Safety check: sample counts must match
stopifnot(nrow(bac.otu) == nrow(env.df))

# Add grouping information 'site' into the OTU table
bac.otu1 <- data.frame(bac.otu, site = env.df$site, check.names = FALSE)

# Aggregate by 'site' and compute mean abundance
bac.otu2 <- aggregate(. ~ site, bac.otu1, mean)
rownames(bac.otu2) <- bac.otu2$site

# Keep only site + grouping info in env.df, and ensure site is unique
env.meta <- env.df
if ("Plots" %in% colnames(env.meta)) env.meta$Plots <- NULL
env.meta <- unique(env.meta)

# Merge mean-abundance OTU table with grouping information table
bac.otu3 <- merge(bac.otu2, env.meta, by = "site")
rownames(bac.otu3) <- bac.otu3$site

# -------------------------------
# Key: only keep OTU/ASV abundance columns for distance calculation
# (avoid hard-coding removal like deleting the 43918th column)
# -------------------------------
otu_cols <- setdiff(colnames(bac.otu2), "site")
bac.mat  <- as.data.frame(bac.otu3[, otu_cols, drop = FALSE])

# Grouping vector (for betadisper / adonis / plotting)
group_raw <- bac.otu3$Years

# -------------------------------
# Distance matrix + betadisper
# -------------------------------
library(vegan)

dist_mat <- vegdist(bac.mat, method = "bray")

mod <- betadisper(dist_mat, group_raw)

### ADD: Save and print PERMDISP results (does not change your original call; just stores them for output/export)
permdisp_anova <- anova(mod)
permdisp_tukey <- TukeyHSD(mod)
p_dis <- permutest(mod, pairwise = TRUE, permutations = 999)  # You already use p_dis below; reuse it here

cat("\n========== PERMDISP (betadisper) : ANOVA ==========\n")
print(permdisp_anova)
cat("\n========== PERMDISP (betadisper) : TukeyHSD ==========\n")
print(permdisp_tukey)
cat("\n========== PERMDISP (betadisper) : permutest ==========\n")
print(p_dis)

# -------------------------------
# Automatically compute PCoA1 / PCoA2 explained variance (%) — strictly matching mod$vectors
# -------------------------------
eig <- mod$eig
eig_perc <- eig / sum(eig) * 100
pc1 <- round(eig_perc[1], 2)
pc2 <- round(eig_perc[2], 2)

print(c(PC1 = pc1, PC2 = pc2))

# Within-group dispersion tests
anova(mod)
TukeyHSD(mod)
p_dis <- permutest(mod, pairwise = TRUE, permutations = 999)

# -------------------------------
# PERMANOVA
# -------------------------------
library(pairwiseAdonis)

adonis2(bac.mat ~ group_raw, method = "bray")

### ADD: Save and print overall PERMANOVA (equivalent to your original line, just stored)
permanova_all <- adonis2(bac.mat ~ group_raw, method = "bray", permutations = 999)
cat("\n========== PERMANOVA (adonis2) : overall ==========\n")
print(permanova_all)

p_perma <- pairwiseAdonis::pairwise.adonis(
  bac.mat, group_raw,
  sim.method = "bray",
  p.adjust.m = "BH"
)

### ADD: Print pairwise PERMANOVA
cat("\n========== PERMANOVA (pairwise.adonis) : pairwise ==========\n")
print(p_perma)

# -------------------------------
# Extract PCoA coordinates + compute group mean points
# -------------------------------
dt <- data.frame(mod$vectors, group = group_raw, check.names = FALSE)

library(doBy)
mean_df <- summaryBy(PCoA1 + PCoA2 ~ group, dt, FUN = base::mean)

dt1 <- merge(dt, mean_df, by = "group")

# Automatically rename the last two columns (mean columns)
idx <- (ncol(dt1) - 1):ncol(dt1)
colnames(dt1)[idx] <- c("PCoA1.mean", "PCoA2.mean")

# -------------------------------
# Group labels + order
# -------------------------------
group_levels <- c("DG", "RG1", "RG2", "RG3", "CK")
group_labels <- c("Degraded", "Early", "Middle", "Late", "Intact")

dt1$group <- factor(dt1$group, levels = group_levels, labels = group_labels)

distence <- data.frame(dis = mod$distances, group = group_raw)
distence$group <- factor(distence$group, levels = group_levels, labels = group_labels)

# -------------------------------
# Plotting
# -------------------------------
library(ggplot2)
library(patchwork)
library(dplyr)
library(colorspace)

mytheme <- theme_bw(base_size = 28) +
  theme(
    legend.title = element_blank(),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title = element_text(size = 22, face = "bold"),
    axis.text  = element_text(size = 22, color = "black"),
    plot.margin = margin(20, 20, 20, 20)
  )

cols <- c("#be564a", "#f9b483", "#576289", "#6c958f", "#3e9fd1")
cols_darker  <- darken(cols, amount = 0.4)
cols_lighter <- lighten(cols, amount = 0.35)

# Convex hull
hull_df <- dt1 %>%
  group_by(group) %>%
  slice(chull(PCoA1, PCoA2)) %>%
  ungroup()

hull_df$fill_col   <- cols_lighter[as.numeric(hull_df$group)]
hull_df$border_col <- cols[as.numeric(hull_df$group)]

# PCoA plot: auto-display explained variance
p1 <- ggplot(dt1, aes(x = PCoA1, y = PCoA2)) +
  geom_polygon(
    data = hull_df,
    aes(x = PCoA1, y = PCoA2, group = group),
    fill  = hull_df$fill_col,
    color = hull_df$border_col,
    alpha = 0.2,
    size = 1,
    linetype = "solid"
  ) +
  geom_point(aes(fill = group, color = group),
             shape = 21, size = 5, stroke = 0.8) +
  geom_point(aes(x = PCoA1.mean, y = PCoA2.mean, fill = group, color = group),
             shape = 24, size = 6, stroke = 0.9) +
  scale_fill_manual(values = cols) +
  scale_color_manual(values = cols_darker) +
  labs(
    x = paste0("PC1 (", pc1, "%)"),
    y = paste0("PC2 (", pc2, "%)")
  ) +
  mytheme

# Distance plot
p2 <- ggplot(distence, aes(x = group, y = dis, fill = group)) +
  stat_boxplot(geom = "errorbar",
               position = position_dodge(width = 0.2),
               width = 0, size = 0.6) +
  geom_boxplot(color = "black", size = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = group),
              shape = 21, size = 3.8, stroke = 0.6,
              width = 0.2, alpha = 0.8) +
  scale_fill_manual(values = cols) +
  scale_color_manual(values = cols_darker) +
  labs(y = "Distance to centroid", x = NULL) +
  mytheme +
  theme(legend.position = "none")

combined <- p1 + p2 + plot_layout(ncol = 2, widths = c(1, 1))

ggsave("PCoA_and_Distance_combined_bacteria.pdf", combined, width = 16, height = 6)

### ADD: Optional — export PERMDISP / PERMANOVA results to a text file
sink("PERMANOVA_PERMDISP_results_bacteria.txt")
cat("PCoA explained variance (%):\n")
print(c(PC1 = pc1, PC2 = pc2))

cat("\nPERMDISP ANOVA:\n");      print(permdisp_anova)
cat("\nPERMDISP TukeyHSD:\n");  print(permdisp_tukey)
cat("\nPERMDISP permutest:\n"); print(p_dis)

cat("\nPERMANOVA overall (adonis2):\n"); print(permanova_all)
cat("\nPERMANOVA pairwise:\n");         print(p_perma)
sink()



# -------------------------------
# Plant PCoA + Distance to centroid (auto-display PC1/PC2 explained variance)
# -------------------------------

# Read OTU abundance table
bac.otu <- read.delim("plant.txt", row.names = 1, check.names = FALSE)

# Read environmental factors / grouping information table
env.df <- read.csv("Samples group category.csv", row.names = 1, check.names = FALSE)

# Sample ID source: prefer the Plots column; otherwise use row names
sample_ids <- if ("Plots" %in% colnames(env.df)) env.df$Plots else rownames(env.df)

# Keep only samples shared by both tables (intersection)
common_samples <- intersect(colnames(bac.otu), sample_ids)

# (Optional) Check which samples do not match: uncomment to view
# setdiff(colnames(bac.otu), sample_ids)   # In OTU table but not in grouping table
# setdiff(sample_ids, colnames(bac.otu))   # In grouping table but not in OTU table
# length(common_samples)

# Subset OTU table and env.df, and strictly align the order
bac.otu <- bac.otu[, common_samples, drop = FALSE]
env.df  <- env.df[match(common_samples, sample_ids), , drop = FALSE]

# Transpose OTU table (samples as rows, OTUs as columns)
bac.otu <- t(bac.otu)

# Safety check: sample counts must match
stopifnot(nrow(bac.otu) == nrow(env.df))

# Add grouping information 'site' into the OTU table
bac.otu1 <- data.frame(bac.otu, site = env.df$site, check.names = FALSE)

# Aggregate by 'site' and compute mean abundance
bac.otu2 <- aggregate(. ~ site, bac.otu1, mean)
rownames(bac.otu2) <- bac.otu2$site

# Keep only site + grouping information in env.df, and ensure site is unique
env.meta <- env.df
if ("Plots" %in% colnames(env.meta)) env.meta$Plots <- NULL
env.meta <- unique(env.meta)

# Merge mean-abundance OTU table with grouping information table
bac.otu3 <- merge(bac.otu2, env.meta, by = "site")
rownames(bac.otu3) <- bac.otu3$site

# -------------------------------
# Key: only keep OTU/ASV abundance columns for distance calculation
# (avoid hard-coding removal like deleting the 102nd column)
# -------------------------------
otu_cols <- setdiff(colnames(bac.otu2), "site")
bac.mat  <- as.data.frame(bac.otu3[, otu_cols, drop = FALSE])

# Grouping vector (for betadisper / adonis / plotting)
group_raw <- bac.otu3$Years

# -------------------------------
# Distance matrix + betadisper
# -------------------------------
library(vegan)

dist_mat <- vegdist(bac.mat, method = "bray")

mod <- betadisper(dist_mat, group_raw)

### ADD: Save and print PERMDISP results (does not change your original call; just “store an extra copy” for printing/export)
permdisp_anova <- anova(mod)
permdisp_tukey <- TukeyHSD(mod)
p_dis <- permutest(mod, pairwise = TRUE, permutations = 999)  # You already use p_dis below; reuse the same variable name here

cat("\n========== PERMDISP (betadisper) : ANOVA ==========\n")
print(permdisp_anova)
cat("\n========== PERMDISP (betadisper) : TukeyHSD ==========\n")
print(permdisp_tukey)
cat("\n========== PERMDISP (betadisper) : permutest ==========\n")
print(p_dis)

# -------------------------------
# Automatically compute PCoA1 / PCoA2 explained variance (%) — strictly matching mod$vectors
# -------------------------------
eig <- mod$eig
eig_perc <- eig / sum(eig) * 100
pc1 <- round(eig_perc[1], 2)
pc2 <- round(eig_perc[2], 2)

print(c(PC1 = pc1, PC2 = pc2))

# Within-group dispersion tests
anova(mod)
TukeyHSD(mod)
p_dis <- permutest(mod, pairwise = TRUE, permutations = 999)

# -------------------------------
# PERMANOVA
# -------------------------------
library(pairwiseAdonis)

adonis2(bac.mat ~ group_raw, method = "bray")

### ADD: Save and print overall PERMANOVA (equivalent to your original line, just stored)
permanova_all <- adonis2(bac.mat ~ group_raw, method = "bray", permutations = 999)
cat("\n========== PERMANOVA (adonis2) : overall ==========\n")
print(permanova_all)

p_perma <- pairwiseAdonis::pairwise.adonis(
  bac.mat, group_raw,
  sim.method = "bray",
  p.adjust.m = "BH"
)

### ADD: Print pairwise PERMANOVA
cat("\n========== PERMANOVA (pairwise.adonis) : pairwise ==========\n")
print(p_perma)

# -------------------------------
# Extract PCoA coordinates + compute group mean points
# -------------------------------
dt <- data.frame(mod$vectors, group = group_raw, check.names = FALSE)

library(doBy)
mean_df <- summaryBy(PCoA1 + PCoA2 ~ group, dt, FUN = base::mean)

dt1 <- merge(dt, mean_df, by = "group")

# Automatically rename the last two columns (mean columns)
idx <- (ncol(dt1) - 1):ncol(dt1)
colnames(dt1)[idx] <- c("PCoA1.mean", "PCoA2.mean")

# -------------------------------
# Group labels + order
# -------------------------------
group_levels <- c("DG", "RG1", "RG2", "RG3", "CK")
group_labels <- c("Degraded", "Early", "Middle", "Late", "Intact")

dt1$group <- factor(dt1$group, levels = group_levels, labels = group_labels)

distence <- data.frame(dis = mod$distances, group = group_raw)
distence$group <- factor(distence$group, levels = group_levels, labels = group_labels)

# -------------------------------
# Plotting
# -------------------------------
library(ggplot2)
library(patchwork)
library(dplyr)
library(colorspace)

mytheme <- theme_bw(base_size = 28) +
  theme(
    legend.title = element_blank(),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title = element_text(size = 22, face = "bold"),
    axis.text  = element_text(size = 22, color = "black"),
    plot.margin = margin(20, 20, 20, 20)
  )

cols <- c("#be564a", "#f9b483", "#576289", "#6c958f", "#3e9fd1")
cols_darker  <- darken(cols, amount = 0.4)
cols_lighter <- lighten(cols, amount = 0.35)

# Convex hull
hull_df <- dt1 %>%
  group_by(group) %>%
  slice(chull(PCoA1, PCoA2)) %>%
  ungroup()

hull_df$fill_col   <- cols_lighter[as.numeric(hull_df$group)]
hull_df$border_col <- cols[as.numeric(hull_df$group)]

# PCoA plot: auto-display explained variance
p1 <- ggplot(dt1, aes(x = PCoA1, y = PCoA2)) +
  geom_polygon(
    data = hull_df,
    aes(x = PCoA1, y = PCoA2, group = group),
    fill  = hull_df$fill_col,
    color = hull_df$border_col,
    alpha = 0.2,
    size = 1,
    linetype = "solid"
  ) +
  geom_point(aes(fill = group, color = group),
             shape = 21, size = 5, stroke = 0.8) +
  geom_point(aes(x = PCoA1.mean, y = PCoA2.mean, fill = group, color = group),
             shape = 24, size = 6, stroke = 0.9) +
  scale_fill_manual(values = cols) +
  scale_color_manual(values = cols_darker) +
  labs(
    x = paste0("PC1 (", pc1, "%)"),
    y = paste0("PC2 (", pc2, "%)")
  ) +
  mytheme

# Distance plot
p2 <- ggplot(distence, aes(x = group, y = dis, fill = group)) +
  stat_boxplot(geom = "errorbar",
               position = position_dodge(width = 0.2),
               width = 0, size = 0.6) +
  geom_boxplot(color = "black", size = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = group),
              shape = 21, size = 3.8, stroke = 0.6,
              width = 0.2, alpha = 0.8) +
  scale_fill_manual(values = cols) +
  scale_color_manual(values = cols_darker) +
  labs(y = "Distance to centroid", x = NULL) +
  mytheme +
  theme(legend.position = "none")

combined <- p1 + p2 + plot_layout(ncol = 2, widths = c(1, 1))

ggsave("PCoA_and_Distance_combined_plant.pdf", combined, width = 16, height = 6)

### ADD: Optional — export PERMDISP / PERMANOVA results to a text file
sink("PERMANOVA_PERMDISP_results.txt")
cat("PCoA explained variance (%):\n")
print(c(PC1 = pc1, PC2 = pc2))

cat("\nPERMDISP ANOVA:\n");      print(permdisp_anova)
cat("\nPERMDISP TukeyHSD:\n");  print(permdisp_tukey)
cat("\nPERMDISP permutest:\n"); print(p_dis)

cat("\nPERMANOVA overall (adonis2):\n"); print(permanova_all)
cat("\nPERMANOVA pairwise:\n");         print(p_perma)
sink()



# -------------------------------
# function PCoA + Distance to centroid (auto-display PC1/PC2 explained variance)
# -------------------------------

# Read OTU abundance table
bac.otu <- read.delim("function.txt", row.names = 1, check.names = FALSE)

# Read environmental factors / grouping information table
env.df <- read.csv("Samples group category.csv", row.names = 1, check.names = FALSE)

# Compatibility: some people store sample names in env.df$Plots, others in row names
sample_ids <- if ("Plots" %in% colnames(env.df)) env.df$Plots else rownames(env.df)

# Subset samples in the OTU table to match those in the grouping table
bac.otu <- bac.otu[, colnames(bac.otu) %in% sample_ids, drop = FALSE]

# Transpose OTU table (samples as rows, OTUs as columns)
bac.otu <- t(bac.otu)

# Sort samples to ensure the same order as the grouping table
bac.otu <- bac.otu[order(rownames(bac.otu)), , drop = FALSE]

# Sort env.df by sample order (by Plots or row names)
env.df <- env.df[order(sample_ids), , drop = FALSE]
sample_ids <- if ("Plots" %in% colnames(env.df)) env.df$Plots else rownames(env.df)

# Add grouping information 'site' into the OTU table
bac.otu1 <- data.frame(bac.otu, site = env.df$site, check.names = FALSE)

# Aggregate by 'site' and compute mean abundance
bac.otu2 <- aggregate(. ~ site, bac.otu1, mean)

# Set row names to 'site'
rownames(bac.otu2) <- bac.otu2$site

# Keep only site + grouping info in env.df, and ensure site is unique
env.meta <- env.df
if ("Plots" %in% colnames(env.meta)) env.meta$Plots <- NULL
env.meta <- unique(env.meta)

# Merge mean-abundance OTU table with grouping information table
bac.otu3 <- merge(bac.otu2, env.meta, by = "site")

# Set row names to 'site'
rownames(bac.otu3) <- bac.otu3$site

# -------------------------------
# Key: only keep OTU/function abundance columns for distance calculation
# -------------------------------
otu_cols <- setdiff(colnames(bac.otu2), "site")     # In bac.otu2, all columns except site are abundance columns
bac.mat  <- as.data.frame(bac.otu3[, otu_cols, drop = FALSE])

# Grouping vector (for betadisper / adonis / plotting)
group_raw <- bac.otu3$Years

# -------------------------------
# Compute distance matrix + betadisper
# -------------------------------
library(vegan)

# For function data, use euclidean (as your original comment indicates)
dist_mat <- vegdist(bac.mat, method = "euclidean")

# Distance to group centroids (within-group dispersion)
mod <- betadisper(dist_mat, group_raw)

### ADD: Save and print PERMDISP results (does not change your original call; just stores them for output/export)
permdisp_anova <- anova(mod)
permdisp_tukey <- TukeyHSD(mod)
p_dis <- permutest(mod, pairwise = TRUE, permutations = 999)  # You already use p_dis below; reuse it here

cat("\n========== PERMDISP (betadisper) : ANOVA ==========\n")
print(permdisp_anova)
cat("\n========== PERMDISP (betadisper) : TukeyHSD ==========\n")
print(permdisp_tukey)
cat("\n========== PERMDISP (betadisper) : permutest ==========\n")
print(p_dis)

# -------------------------------
# Automatically compute PCoA1 / PCoA2 explained variance (%)
# Fully corresponding to mod$vectors
# -------------------------------
eig <- mod$eig
eig_perc <- eig / sum(eig) * 100
pc1 <- round(eig_perc[1], 2)
pc2 <- round(eig_perc[2], 2)

# You can also view this in the console
print(c(PC1 = pc1, PC2 = pc2))

# ANOVA + multiple comparisons + permutation test
anova(mod)
TukeyHSD(mod)
p_dis <- permutest(mod, pairwise = TRUE, permutations = 999)

# -------------------------------
# PERMANOVA
# -------------------------------
library(pairwiseAdonis)

# Overall PERMANOVA (euclidean recommended for function data)
adonis2(bac.mat ~ group_raw, method = "euclidean")

### ADD: Save and print overall PERMANOVA (equivalent to your original line, just stored)
permanova_all <- adonis2(bac.mat ~ group_raw, method = "euclidean", permutations = 999)
cat("\n========== PERMANOVA (adonis2) : overall ==========\n")
print(permanova_all)

# Pairwise PERMANOVA
p_perma <- pairwiseAdonis::pairwise.adonis(
  bac.mat, group_raw,
  sim.method = "euclidean",
  p.adjust.m = "BH"
)

### ADD: Print pairwise PERMANOVA
cat("\n========== PERMANOVA (pairwise.adonis) : pairwise ==========\n")
print(p_perma)

# -------------------------------
# Prepare plotting data: PCoA coordinates + mean points
# -------------------------------
dt <- data.frame(mod$vectors, group = group_raw, check.names = FALSE)

# Do not use 'mean' as a variable name (avoid masking the function)
library(doBy)
mean_df <- summaryBy(PCoA1 + PCoA2 ~ group, dt, FUN = base::mean)

dt1 <- merge(dt, mean_df, by = "group")

# Ensure consistent mean column names (renaming the last two columns is safest)
idx <- (ncol(dt1) - 1):ncol(dt1)
colnames(dt1)[idx] <- c("PCoA1.mean", "PCoA2.mean")

# -------------------------------
# Group labels (for legend) + set order
# -------------------------------
group_levels <- c("DG", "RG1", "RG2", "RG3", "CK")
group_labels <- c("Degraded", "Early", "Middle", "Late", "Intact")

dt1$group <- factor(dt1$group, levels = group_levels, labels = group_labels)

# -------------------------------
# Plotting
# -------------------------------
library(ggplot2)
library(patchwork)
library(dplyr)
library(colorspace)

# Define theme (larger font + margins)
mytheme <- theme_bw(base_size = 28) +
  theme(
    legend.title = element_blank(),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title = element_text(size = 22, face = "bold"),
    axis.text  = element_text(size = 22, color = "black"),
    plot.margin = margin(20, 20, 20, 20)
  )

# Colors (order corresponds to group_labels)
cols <- c("#be564a", "#f9b483", "#576289", "#6c958f", "#3e9fd1")
cols_darker  <- darken(cols, amount = 0.4)
cols_lighter <- lighten(cols, amount = 0.35)

# Convex hull data
hull_df <- dt1 %>%
  group_by(group) %>%
  slice(chull(PCoA1, PCoA2)) %>%
  ungroup()

# Use lighter fill for hulls and original colors for borders
hull_df$fill_col   <- cols_lighter[as.numeric(hull_df$group)]
hull_df$border_col <- cols[as.numeric(hull_df$group)]

# PCoA plot (axis labels automatically include explained variance)
p1 <- ggplot(dt1, aes(x = PCoA1, y = PCoA2)) +
  # Hulls (lighter fill + border)
  geom_polygon(
    data = hull_df,
    aes(x = PCoA1, y = PCoA2, group = group),
    fill  = hull_df$fill_col,
    color = hull_df$border_col,
    alpha = 0.2,
    size = 1,
    linetype = "solid"
  ) +
  # Sample points
  geom_point(aes(fill = group, color = group),
             shape = 21, size = 5, stroke = 0.8) +
  # Mean points (triangles)
  geom_point(aes(x = PCoA1.mean, y = PCoA2.mean, fill = group, color = group),
             shape = 24, size = 6, stroke = 0.9) +
  scale_fill_manual(values = cols) +
  scale_color_manual(values = cols_darker) +
  labs(
    x = paste0("PC1 (", pc1, "%)"),
    y = paste0("PC2 (", pc2, "%)")
  ) +
  mytheme

# Distance-to-centroid plot
distence <- data.frame(dis = mod$distances, group = group_raw)
distence$group <- factor(distence$group, levels = group_levels, labels = group_labels)

p2 <- ggplot(distence, aes(x = group, y = dis, fill = group)) +
  stat_boxplot(geom = "errorbar", position = position_dodge(width = 0.2),
               width = 0, size = 0.6) +
  geom_boxplot(color = "black", size = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = group),
              shape = 21, size = 3.8, stroke = 0.6,
              width = 0.2, alpha = 0.8) +
  scale_fill_manual(values = cols) +
  scale_color_manual(values = cols_darker) +
  labs(y = "Distance to centroid", x = NULL) +
  mytheme +
  theme(legend.position = "none")

# Combine and save
combined <- p1 + p2 + plot_layout(ncol = 2, widths = c(1, 1))
ggsave("PCoA_and_Distance_combined_function.pdf", combined, width = 16, height = 6)

### ADD: Optional — export PERMDISP / PERMANOVA results to a text file
sink("PERMANOVA_PERMDISP_results_function.txt")
cat("PCoA explained variance (%):\n")
print(c(PC1 = pc1, PC2 = pc2))

cat("\nPERMDISP ANOVA:\n");      print(permdisp_anova)
cat("\nPERMDISP TukeyHSD:\n");  print(permdisp_tukey)
cat("\nPERMDISP permutest:\n"); print(p_dis)

cat("\nPERMANOVA overall (adonis2):\n"); print(permanova_all)
cat("\nPERMANOVA pairwise:\n");         print(p_perma)
sink()
