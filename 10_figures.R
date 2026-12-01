# =============================================================================
# 10_figures.R   Figures 1 to 3 and S1 to S8, in that order, with ggplot2 and
# patchwork.
#
# Every number in these figures comes from a table in out/, so that the figures
# and the tables cannot disagree. The figures carry no numeric labels.
#
# Conventions used in every figure
#   colours    reference green, degraded orange, restored light to dark blue
#              with age
#   names      functions, taxa and stages are named as in 00_setup.R, and are
#              in the same order everywhere
#   stage panels   points are sites (quadrats for Hill numbers), the bar is the
#              arithmetic mean of the points. With a percent axis each value is
#              divided by the mean of the reference values and the axis is
#              logarithmic, so that a halving and a doubling are the same
#              distance from 100. The dashed line is the reference mean.
#   one scale  all panels of a supplementary figure share one y-axis, so the
#              size of a difference can be compared across panels. The axis
#              numbers are written on the first panel of each row.
#   stars      the model contrast of that stage against reference
#              (* p < 0.05, ** p < 0.01, *** p < 0.001, unadjusted p from the
#              table named in each section)
# =============================================================================
source("R/00_setup.R"); library(ggplot2); library(patchwork)
COL  <- c(reference = "#009E73", degraded = "#D55E00", early = "#9ECAE1", mid = "#4292C6", late = "#08306B")
XLAB <- c("Ref", "Deg", "1-3", "4-6", "7-14")
VS   <- c("degraded vs reference", "restored 1-3 yr vs reference", "restored 4-6 yr vs reference", "restored 7-14 yr vs reference")
PCT  <- "% of reference mean"
NET  <- "net difference from reference (SD)"
HEAD_ABOVE <- "Functions: plants aboveground"; HEAD_BELOW <- "Functions: roots and soil"
star <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "")))
# A legend placed inside the panel is written differently before and after ggplot2 3.5.0.
legend_inside <- function(x, y) if (utils::packageVersion("ggplot2") >= "3.5.0") theme(legend.position = "inside", legend.position.inside = c(x, y)) else theme(legend.position = c(x, y))
# p-values in panel titles: three decimals, and "< 0.001" below that
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
save2 <- function(p, name, w, h) { ggsave(paste0("out/", name, ".png"), p, width = w, height = h, dpi = 300)
                                   ggsave(paste0("out/", name, ".pdf"), p, width = w, height = h) }

site <- add_stage(read.csv("out/site_level.csv")); quad <- add_stage(read.csv("out/quadrat_level.csv"))
# T1 is Table S1, T2 is Table S2, and so on
T1  <- read.csv("out/TableS1_contrasts.csv")                    # richness, Hill numbers, functions, multifunctionality
T2  <- read.csv("out/TableS2_site_pooled_diversity.csv");       T3  <- read.csv("out/TableS3_composition_contrasts.csv")
T4  <- read.csv("out/TableS4_composition_permanova.csv");       T5  <- read.csv("out/TableS5_plant_species.csv")
T9  <- read.csv("out/TableS9_function_permanova.csv");          T10 <- read.csv("out/TableS10_function_pca.csv")
T11 <- read.csv("out/TableS11_multifunctionality_components.csv")
AX <- read.csv("out/comp_pcoa_axes.csv")
comp <- lapply(c(plant = "plant", bacteria = "bacteria", fungi = "fungi"), function(t) {
  d <- read.csv(paste0("out/comp_", t, "_sites.csv")); d$stage <- factor(d$stage, levels = STAGES); d })
con1 <- function(r) { x <- T1[T1$response == r, ]; stopifnot(nrow(x) == 7); x }                       # the seven contrasts of one response
con3 <- function(t, m) { x <- T3[T3$taxon == TAXA[[t]] & T3$measure == m, ]; stopifnot(nrow(x) == 7); x }

# ---- one stage panel --------------------------------------------------------
# d: data with a stage column; col: the response; con: the contrast rows for it
# (any table with contrast and p columns); ratio: plot as % of reference mean;
# ylim: the y-axis limits shared with the other panels of the figure;
# numbers: write the axis numbers (the first panel of a row).
as_pct_ref <- function(d, col) { d <- d[!is.na(d[[col]]), ]; 100 * d[[col]] / mean(d[[col]][d$stage == "reference"]) }
lim_pct <- function(...) { r <- range(unlist(list(...))); c(r[1] / 1.15, r[2] * 1.6) }                 # room above the points for the stars
lim_raw <- function(...) { r <- range(unlist(list(...))); c(r[1] - .04 * diff(r), r[2] + .16 * diff(r)) }
panel <- function(d, col, title, con = NULL, ratio = TRUE, ylab = NULL, ref_line = TRUE, ylim = NULL, numbers = TRUE) {
  d <- d[!is.na(d[[col]]), ]; ref <- mean(d[[col]][d$stage == "reference"])
  d$y <- if (ratio) 100 * d[[col]] / ref else d[[col]]
  m <- d %>% group_by(stage) %>% summarise(y = mean(y), .groups = "drop")
  g <- ggplot(d, aes(stage, y, colour = stage)) +
    geom_jitter(width = .22, height = 0, size = 1.1, alpha = .65) +
    geom_segment(data = m, aes(x = as.numeric(stage) - .3, xend = as.numeric(stage) + .3, y = y, yend = y), linewidth = 1) +
    scale_colour_manual(values = COL, guide = "none") + scale_x_discrete(labels = XLAB, drop = FALSE) +
    labs(title = title, x = NULL, y = ylab) + theme_classic(base_size = 9) + theme(plot.title = element_text(size = 9))
  if (ref_line) g <- g + geom_hline(yintercept = if (ratio) 100 else ref, linetype = 2, colour = "grey60")
  if (ratio) g <- g + scale_y_log10(breaks = c(1.5, 3, 6, 12.5, 25, 50, 100, 200, 400, 800), labels = c("1.5", "3", "6", "12.5", "25", "50", "100", "200", "400", "800"))
  if (!is.null(ylim)) g <- g + coord_cartesian(ylim = ylim)
  if (!numbers) g <- g + theme(axis.text.y = element_blank())
  if (!is.null(con)) {
    lab <- sapply(VS, function(v) star(con$p[con$contrast == v]))
    top <- if (!is.null(ylim)) { if (ratio) ylim[2] / 1.2 else ylim[2] - .05 * diff(ylim) } else if (ratio) max(d$y) * 1.5 else max(d$y) + 0.12 * diff(range(d$y))
    g <- g + annotate("text", x = 2:5, y = top, label = lab, size = 3, colour = "grey30") }
  g
}
# Row headings are text only. ignore_tag keeps them out of the panel lettering, so the panels are a, b, c ... in reading order.
rowlab <- function(txt) wrap_elements(grid::textGrob(txt, x = 0, hjust = 0, gp = grid::gpar(fontsize = 9, fontface = "bold", col = "grey30")), ignore_tag = TRUE)
# one row of three panels, plants, bacteria, fungi. f(t, first) draws one panel; first is TRUE for the plant panel
taxon_row <- function(f) wrap_plots(lapply(names(TAXA), function(t) f(t, t == "plant")), ncol = 3)

# =============================================================================
# Figure 1   Every measure relative to reference meadow, one row per measure, in
# four lettered blocks: a richness, b composition, c functions of plants
# aboveground, d functions of roots and soil. The value plotted is the ratio to
# reference, exp(contrast), with its 95% CI, from Table S1 (richness and
# functions) and from the "similarity to reference sites" rows of Table S3
# (composition). The green line at 1 is reference meadow. In each row the large
# point is degraded and the three small points beneath it are restored 1-3, 4-6
# and 7-14 yr. All blocks share one axis. Multifunctionality is in reference SD
# units and is not in this figure (see Fig. 3b).
# =============================================================================
keep <- c("response", "contrast", "estimate", "ci_lo", "ci_hi")
sim <- T3[T3$measure == "similarity to reference sites", ]; sim$response <- paste(sim$taxon, "similarity")
F1 <- rbind(T1[, keep], sim[, keep]); F1 <- F1[F1$contrast %in% VS, ]
F1$ratio <- exp(F1$estimate); F1$lo <- exp(F1$ci_lo); F1$hi <- exp(F1$ci_hi)
F1$stage <- factor(F1$contrast, levels = VS, labels = STAGE_LABELS[-1])
F1COL <- setNames(COL, STAGE_LABELS)
OFFSET <- setNames(c(.22, -.06, -.18, -.30), STAGE_LABELS[-1])   # vertical place of each stage within a row
blocks <- list(
  list(title = "Richness", response = paste(TAXA, "q0"), label = unname(TAXA)),
  list(title = "Composition\n(similarity to\nreference)", response = paste(TAXA, "similarity"), label = unname(TAXA)),
  list(title = "Functions:\nplants\naboveground", response = ABOVE, label = ABOVE),
  list(title = "Functions:\nroots and soil", response = BELOW, label = BELOW))
shown <- unlist(lapply(blocks, `[[`, "response")); stopifnot(all(shown %in% F1$response))
F1 <- F1[F1$response %in% shown, ]; stopifnot(nrow(F1) == 14 * 4)                 # 14 measures, four stages each
XLIM <- c(0.095, 4.8); stopifnot(min(F1$lo) > XLIM[1], max(F1$hi) < XLIM[2])      # nothing is cut off by the axis limits
block_plot <- function(b, last) {
  k <- length(b$response); d <- F1[F1$response %in% b$response, ]; d$group <- b$title
  d$y <- (k + 1 - match(d$response, b$response)) + OFFSET[as.character(d$stage)]; d$big <- d$stage == "Degraded"
  g <- ggplot(d, aes(ratio, y, colour = stage)) + geom_vline(xintercept = 1, colour = COL[["reference"]], linewidth = .6) +
    geom_linerange(aes(xmin = lo, xmax = hi, linewidth = big)) + geom_point(aes(size = big)) +
    scale_linewidth_manual(values = c(`TRUE` = .8, `FALSE` = .35), guide = "none") + scale_size_manual(values = c(`TRUE` = 2.7, `FALSE` = 1.25), guide = "none") +
    scale_colour_manual(values = F1COL, breaks = names(F1COL), drop = FALSE, name = NULL) +
    scale_x_log10(breaks = c(.125, .25, .5, 1, 2, 4), labels = c("0.125", "0.25", "0.5", "1", "2", "4")) + coord_cartesian(xlim = XLIM) +
    scale_y_continuous(breaks = k:1, labels = b$label, limits = c(.45, k + .55), expand = c(0, 0)) +
    facet_grid(group ~ ., switch = "y") + labs(x = "ratio to reference meadow (95% CI)", y = NULL) + theme_classic(base_size = 9) +
    theme(strip.placement = "outside", strip.background = element_blank(), strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 8),
          axis.ticks.y = element_blank(), axis.title.x = element_text(size = 8), legend.text = element_text(size = 7.5), plot.margin = margin(2, 6, 2, 6))
  if (!last) g <- g + theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank()) + guides(colour = "none")
  # the reference key of the legend comes from one invisible point in the last block
  if (last) g <- g + geom_point(data = data.frame(ratio = 1, y = 1, stage = factor("Reference", levels = names(F1COL)), group = b$title), alpha = 0) +
      guides(colour = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = c(2, 2.7, 1.4, 1.4, 1.4), linewidth = 0)))
  g }
f1 <- wrap_plots(lapply(seq_along(blocks), function(i) block_plot(blocks[[i]], last = i == length(blocks))), ncol = 1,
                 heights = sapply(blocks, function(b) length(b$response)), guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", plot.tag.position = c(0, 1))
save2(f1, "Fig1_overview", 7, 7.6)

# =============================================================================
# Figure 2   Composition. Row 1 PCoA of the 52 sites for plants, bacteria and
# fungi, with the PERMANOVA for the five stages from Table S4 in each title. In
# the plant panel an arrow is drawn for the three species with the highest mean
# cover in reference meadows, in degraded grasslands and in restored grasslands
# (Table S5). Row 2 cover of the three sedges and of the three sown grasses by
# stage (plant_groups_cover_sites.csv). Table S5 and that file are written by
# 07_extra.R.
# =============================================================================
top3 <- function(k) T5$species[order(-T5[[paste0("cover_", k)]])][1:3]
sc <- T5[T5$species %in% unique(c(top3("reference"), top3("degraded"), top3("restored"))), ]; k <- 1.3
sc$lab <- sub("^([A-Z])[a-z]+ ", "\\1. ", sc$species); sc$x <- k * sc$pc1; sc$y <- k * sc$pc2
# Species names are written in a column outside the cloud of sites, at the left edge for arrows that
# point left and at the right edge for arrows that point right, in the order of the arrow heads and
# at least one line apart. A thin line joins each name to its arrow.
pl <- comp[["plant"]]
spread <- function(y, gap) { o <- order(-y); z <- y[o]; for (i in seq_along(z)[-1]) z[i] <- min(z[i], z[i - 1] - gap)
  z <- z + mean(y) - mean(z); out <- numeric(length(y)); out[o] <- z; out }
column <- function(d, side) { if (!nrow(d)) return(cbind(d, lx = numeric(0), ly = numeric(0), hj = numeric(0)))
  d$ly <- spread(d$y, .075); d$lx <- if (side == "left") min(pl$pc1, sc$x) - .04 else max(pl$pc1, sc$x) + .04; d$hj <- if (side == "left") 1 else 0; d }
sl <- rbind(column(sc[sc$x < 0, ], "left"), column(sc[sc$x >= 0, ], "right"))
pcoa <- function(t, title, species = FALSE) {
  d <- comp[[t]]; pr <- T4[T4$taxon == TAXA[[t]] & T4$test == "five stages", ]; ax <- AX[AX$taxon == t, ]; stopifnot(nrow(pr) == 1, nrow(ax) == 1)
  cen <- d %>% group_by(stage) %>% summarise(pc1 = mean(pc1), pc2 = mean(pc2), .groups = "drop")
  g <- ggplot(d, aes(pc1, pc2)) + geom_point(aes(colour = stage), size = 1.8, alpha = .8) +
    scale_colour_manual(values = COL, labels = STAGE_LABELS, name = NULL) + scale_fill_manual(values = COL, guide = "none") +
    labs(title = sprintf("%s\nPERMANOVA F = %.2f, %s", title, pr$pseudo_F, fmt_p(pr$p)), x = sprintf("axis 1 (%.0f%%)", 100 * ax$axis1), y = sprintf("axis 2 (%.0f%%)", 100 * ax$axis2)) +
    theme_classic(base_size = 9) + theme(plot.title = element_text(size = 9), legend.text = element_text(size = 7.5))
  if (species) g <- g + geom_segment(data = sc, aes(x = 0, y = 0, xend = x, yend = y), arrow = arrow(length = unit(.15, "cm")), colour = "grey35", linewidth = .4) +
    geom_segment(data = sl, aes(x = x, y = y, xend = lx + ifelse(hj == 1, .01, -.01), yend = ly), colour = "grey70", linewidth = .25) +
    geom_text(data = sl, aes(lx, ly, label = lab, hjust = hj), size = 2.4, fontface = "italic", colour = "grey15") +
    scale_x_continuous(expand = expansion(mult = c(.42, .42)))
  g + geom_point(data = cen, aes(fill = stage), shape = 24, size = 3.5, colour = "black") }
G2 <- read.csv("out/plant_groups_cover_sites.csv"); G2$stage <- factor(G2$stage, levels = STAGES)
cover_lim <- lim_raw(G2$sedges_pct, G2$sown_grasses_pct); cover_lim[1] <- -3
pd <- panel(G2, "sedges_pct", "Sedges", ratio = FALSE, ylab = "% cover (site mean)", ref_line = FALSE, ylim = cover_lim)
pe <- panel(G2, "sown_grasses_pct", "Sown grasses", ratio = FALSE, ref_line = FALSE, ylim = cover_lim, numbers = FALSE)
f2 <- (pcoa("plant", "Plants", species = TRUE) + pcoa("bacteria", "Bacteria") + pcoa("fungi", "Fungi") + plot_layout(guides = "collect") & theme(legend.position = "bottom")) /
      (plot_spacer() + pd + pe + plot_spacer() + plot_layout(widths = c(.5, 1, 1, .5))) + plot_layout(heights = c(1.45, 1)) + plot_annotation(tag_levels = "a")
save2(f2, "Fig2_composition", 11, 7.6)

# =============================================================================
# Figure 3   The eight functions as a multivariate response, built like Fig. 2.
# a  PCA of the 52 sites on the eight functions (log, standardised), from
#    09_function_space.R. Points are sites, triangles are stage centroids, and
#    every function has an arrow (its loadings on the two axes from Table S10,
#    lengthened by one common factor for display). The title gives the
#    PERMANOVA for the five stages from Table S9.
# b  The multifunctionality index by stage, with stars from Table S1. The index
#    is the average of the eight functions, each as its difference from the
#    reference mean in reference SD. Gains in some functions and losses in
#    others cancel in it, so it is a net amount: more or less than reference.
#    It carries no judgement of which functions are desirable.
# =============================================================================
FS <- read.csv("out/function_space_sites.csv"); FS$stage <- factor(FS$stage, levels = STAGES)
fpct <- unlist(T10[T10$variable == "percent of variance", c("pc1", "pc2")]); FL <- T10[T10$variable != "percent of variance", ]
stopifnot(identical(FL$variable, names(FUNCTIONS)))
k <- 0.85 * max(abs(c(FS$pc1, FS$pc2))) / max(sqrt(FL$pc1^2 + FL$pc2^2))          # one factor for all arrows
FL$x <- FL$pc1 * k; FL$y <- FL$pc2 * k; fcen <- aggregate(cbind(pc1, pc2) ~ stage, FS, mean); f5 <- T9[T9$test == "five stages", ]
# each label sits just beyond its arrow head and is written away from the origin. Labels of arrows
# that point to the right are moved apart where they would touch (spread() is defined for Fig. 2).
ang <- atan2(FL$y, FL$x); FL$hj <- .5 - .5 * cos(ang); FL$vj <- .5 - .5 * sin(ang)
FL$lx <- FL$x * 1.04; FL$ly <- FL$y * 1.04; right <- cos(ang) > .7
FL$ly[right] <- spread(FL$ly[right], .5); FL$vj[right] <- .5
fa <- ggplot(FS, aes(pc1, pc2)) + geom_hline(yintercept = 0, colour = "grey88") + geom_vline(xintercept = 0, colour = "grey88") +
  geom_point(aes(colour = stage), size = 1.7, alpha = .8) +
  geom_segment(data = FL, aes(x = 0, y = 0, xend = x, yend = y), colour = "grey30", linewidth = .35, arrow = arrow(length = unit(.15, "cm"))) +
  geom_point(data = fcen, aes(fill = stage), shape = 24, size = 3.6, colour = "black", stroke = .5) +
  geom_text(data = FL, aes(lx, ly, label = variable, hjust = hj, vjust = vj), colour = "grey15", size = 2.9) +
  scale_x_continuous(expand = expansion(mult = c(.12, .3))) + scale_y_continuous(expand = expansion(mult = .1)) +
  scale_colour_manual(values = COL, labels = STAGE_LABELS, name = NULL) + scale_fill_manual(values = COL, guide = "none") + coord_equal() +
  labs(title = sprintf("The eight functions\nPERMANOVA F = %.2f, %s", f5$pseudo_F, fmt_p(f5$p)), x = sprintf("PC 1 (%.0f%%)", fpct[1]), y = sprintf("PC 2 (%.0f%%)", fpct[2])) +
  theme_classic(base_size = 9) + theme(plot.title = element_text(size = 9), legend.position = "bottom", legend.text = element_text(size = 7.5)) + guides(colour = guide_legend(nrow = 2))
fb <- panel(site, "multifunctionality", "Multifunctionality\n(average of the eight functions)", con1("Multifunctionality"), ratio = FALSE, ylab = NET)
save2(fa + fb + plot_layout(widths = c(1.5, 1)) + plot_annotation(tag_levels = "a"), "Fig3_function_space", 7.6, 4.8)

# =============================================================================
# Figure S1   Diversity per quadrat by stage. Columns plants, bacteria, fungi.
# Rows Hill numbers of order q = 0 (richness), q = 1 and q = 2 (Table S1). The
# first row holds the values behind Fig. 1a.
# =============================================================================
lim <- do.call(lim_pct, lapply(unname(DIVERSITY), function(v) as_pct_ref(quad, v)))
qrow <- function(q) taxon_row(function(t, first) panel(quad, paste0(t, "_hill_q", q), TAXA[[t]], con1(paste0(TAXA[[t]], " q", q)), ylab = if (first) PCT else NULL, ylim = lim, numbers = first))
s1 <- (rowlab("Richness (q = 0)") / qrow(0) / rowlab("Diversity of order q = 1") / qrow(1) / rowlab("Diversity of order q = 2") / qrow(2)) +
  plot_layout(heights = c(.1, 1, .1, 1, .1, 1)) + plot_annotation(tag_levels = "a")
save2(s1, "FigS1_diversity", 9, 8.4)

# =============================================================================
# Figure S2   Richness of a whole site, the quadrats of the site pooled (Table S2).
# =============================================================================
G <- add_stage(merge(read.csv("out/site_gamma.csv"), site[, c("site_id", "category")], by = "site_id"))
lim <- do.call(lim_pct, lapply(names(TAXA), function(t) as_pct_ref(G, paste0(t, "_gamma_q0"))))
s2 <- (rowlab("Richness of the pooled quadrats of a site") /
       taxon_row(function(t, first) { x <- T2[T2$response == paste(TAXA[[t]], "q0"), ]; stopifnot(nrow(x) == 7)
         panel(G, paste0(t, "_gamma_q0"), TAXA[[t]], x, ylab = if (first) PCT else NULL, ylim = lim, numbers = first) })) +
  plot_layout(heights = c(.1, 1)) + plot_annotation(tag_levels = "a")
save2(s2, "FigS2_site_richness", 9, 3.2)

# =============================================================================
# Figure S3   The values behind Fig. 1b. Each site's Bray-Curtis similarity to
# the reference meadows by stage (for a reference site, its similarity to the
# other ten), as a percentage of the mean of the reference sites (Table S3).
# 100% means that a site is as similar to the reference meadows as the
# reference meadows are to each other.
# =============================================================================
lim <- do.call(lim_pct, lapply(names(TAXA), function(t) as_pct_ref(comp[[t]], "sim_ref")))
s3 <- (rowlab("Composition (similarity to reference)") /
       taxon_row(function(t, first) panel(comp[[t]], "sim_ref", TAXA[[t]], con3(t, "similarity to reference sites"), ylab = if (first) PCT else NULL, ylim = lim, numbers = first))) +
  plot_layout(heights = c(.1, 1)) + plot_annotation(tag_levels = "a")
save2(s3, "FigS3_similarity", 9, 3.4)

# =============================================================================
# Figure S4   Dispersion within a stage: each site's Bray-Curtis distance to the
# centroid of its own stage (Table S3).
# =============================================================================
lim <- do.call(lim_raw, lapply(names(TAXA), function(t) comp[[t]]$d_own))
s4 <- (rowlab("Distance to the centroid of the own stage") /
       taxon_row(function(t, first) panel(comp[[t]], "d_own", TAXA[[t]], con3(t, "distance to own-stage centroid"), ratio = FALSE, ylab = if (first) "distance (Bray-Curtis)" else NULL, ylim = lim, numbers = first))) +
  plot_layout(heights = c(.1, 1)) + plot_annotation(tag_levels = "a")
save2(s4, "FigS4_dispersion", 9, 3.2)

# =============================================================================
# Figure S5   The site values behind Fig. 1c and 1d (Table S1). Row 1 the four
# functions of plants aboveground, row 2 the four functions of roots and soil.
# =============================================================================
lim <- do.call(lim_pct, lapply(unname(FUNCTIONS), function(v) as_pct_ref(site, v)))
frow <- function(names) wrap_plots(lapply(names, function(n) panel(site, FUNCTIONS[[n]], n, con1(n), ylab = if (n == names[1]) PCT else NULL, ylim = lim, numbers = n == names[1])), ncol = 4)
s5 <- (rowlab(HEAD_ABOVE) / frow(ABOVE) / rowlab(HEAD_BELOW) / frow(BELOW)) + plot_layout(heights = c(.1, 1, .1, 1)) + plot_annotation(tag_levels = "a")
save2(s5, "FigS5_functions", 11, 5.8)

# =============================================================================
# Figure S6   The eight parts of multifunctionality, for each of the seven
# contrasts (Table S11). Each function is in reference SD units, and the mean of
# the eight points in a panel is the multifunctionality contrast of Table S1.
# =============================================================================
stopifnot(setequal(T11$component, names(FUNCTIONS)))
T11$contrast <- factor(T11$contrast, levels = unique(T11$contrast)); xstar <- max(T11$ci_hi) * 1.08
s6 <- ggplot(T11, aes(estimate, component)) + geom_vline(xintercept = 0, colour = "grey50", linetype = 2) +
  geom_linerange(aes(xmin = ci_lo, xmax = ci_hi), linewidth = .5, colour = "grey40") + geom_point(size = 1.8) +
  geom_text(aes(x = xstar, label = star(p)), size = 3, colour = "grey20") +
  facet_wrap(~ contrast, ncol = 4, labeller = label_wrap_gen(30)) + scale_y_discrete(limits = rev(names(FUNCTIONS))) +
  labs(x = "difference (reference SD)", y = NULL) + theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(size = 8))
save2(s6, "FigS6_multifunctionality_components", 11, 5)

# =============================================================================
# Figure S7   Years since restoration, restored sites only. One panel for
# richness of each taxon, each function and multifunctionality, in the order of
# Fig. 1. The line is an unadjusted straight-line fit to the plotted points.
# The tested slopes, with covariates and leave-one-site-out, are in Table S12.
# The eleven panels with a percent axis share one scale.
# =============================================================================
agep <- function(full, col, name, ylab = NULL, log_scale = TRUE, ylim = NULL, numbers = TRUE) {     # full = site or quad; restored sites are plotted
  d <- full[full$category == "restored" & !is.na(full[[col]]), ]; ref <- mean(full[[col]][full$stage == "reference"], na.rm = TRUE)
  d$y <- if (log_scale) 100 * d[[col]] / ref else d[[col]]
  g <- ggplot(d, aes(age_years, y)) + geom_point(aes(colour = stage), size = 1.4, alpha = .8) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "grey30", linewidth = .5, fill = "grey85") +
    scale_colour_manual(values = COL, guide = "none") + geom_hline(yintercept = if (log_scale) 100 else 0, linetype = 2, colour = "grey60") +
    labs(title = name, x = "years since restoration", y = ylab) + theme_classic(base_size = 9) + theme(plot.title = element_text(size = 9))
  if (log_scale) g <- g + scale_y_log10(breaks = c(6, 12.5, 25, 50, 100, 200, 400), labels = c("6", "12.5", "25", "50", "100", "200", "400"))
  if (!is.null(ylim)) g <- g + coord_cartesian(ylim = ylim)
  if (!numbers) g <- g + theme(axis.text.y = element_blank())
  g }
age_pct <- function(full, col) { d <- full[full$category == "restored" & !is.na(full[[col]]), ]; 100 * d[[col]] / mean(full[[col]][full$stage == "reference"], na.rm = TRUE) }
r <- range(c(unlist(lapply(paste0(names(TAXA), "_hill_q0"), function(v) age_pct(quad, v))), unlist(lapply(unname(FUNCTIONS), function(v) age_pct(site, v))))); lim <- c(r[1] / 1.15, r[2] * 1.15)
spec <- rbind(data.frame(col = paste0(names(TAXA), "_hill_q0"), name = c("Plant richness", "Bacterial richness", "Fungal richness"), grain = "quad"),
              data.frame(col = unname(FUNCTIONS), name = names(FUNCTIONS), grain = "site"))
ps <- lapply(seq_len(nrow(spec)), function(i) { first <- i %% 4 == 1
  agep(if (spec$grain[i] == "quad") quad else site, spec$col[i], spec$name[i], ylab = if (first) PCT else NULL, ylim = lim, numbers = first) })
ps[[length(ps) + 1]] <- agep(site, "multifunctionality", "Multifunctionality", NET, log_scale = FALSE)
save2(wrap_plots(ps, ncol = 4) + plot_annotation(tag_levels = "a"), "FigS7_age", 11, 7.6)

# =============================================================================
# Figure S8   Raw library size per quadrat by stage, bar at the median (Table
# S14). This is why the microbial data are rarefied.
# =============================================================================
f <- add_stage(subset(read.csv("data/full_data_by_quadrat.csv"), in_analysis == "yes"))
lim <- c(0, max(f$bacteria_reads, f$fungi_reads, na.rm = TRUE) / 1000 * 1.05)
depth <- function(tax, first) { d <- f[!is.na(f[[paste0(tax, "_reads")]]), ]; d$y <- d[[paste0(tax, "_reads")]] / 1000
  g <- ggplot(d, aes(stage, y, colour = stage)) + geom_jitter(width = .22, height = 0, size = 1.1, alpha = .65) +
    stat_summary(fun = median, geom = "crossbar", width = .6, linewidth = .4) + scale_colour_manual(values = COL, guide = "none") +
    scale_x_discrete(labels = XLAB) + coord_cartesian(ylim = lim) +
    labs(title = TAXA[[tax]], x = NULL, y = if (first) "thousand reads" else NULL) + theme_classic(base_size = 9) + theme(plot.title = element_text(size = 9))
  if (!first) g <- g + theme(axis.text.y = element_blank()); g }
s8 <- (rowlab("Library size before rarefaction") / (depth("bacteria", TRUE) + depth("fungi", FALSE))) + plot_layout(heights = c(.1, 1)) + plot_annotation(tag_levels = "a")
save2(s8, "FigS8_depth", 6.4, 3.2)
cat("figures written to out/\n")
