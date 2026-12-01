# =============================================================================
# 04_composition.R   Community composition at the site level. Writes Tables S3 and S4.
#
# Stage is a property of the site, so the site is the unit here. Each site's
# community is the mean relative abundance over its quadrats (microbes from
# rarefied counts, plants from percent cover). Bray-Curtis among the 52 sites.
#
# Microbes are rarefied 10 times. The Bray-Curtis matrix is computed for each
# draw and the 10 matrices are averaged, and every analysis below is then run
# once on that averaged matrix. Each result therefore has one confidence
# interval and one p-value. The plant data need no rarefaction.
#
#   PERMANOVA  adonis2(dist ~ covariates + stage, by = "margin"): does stage
#              explain composition after the covariates? 9999 permutations of
#              sites, which are the independent units. The same test is then run
#              for each pair of the three categories (reference, degraded,
#              restored), using only the sites of that pair.
#   Similarity to the reference meadows. For each site, the mean Bray-Curtis
#              similarity (1 - dissimilarity) to the reference sites; for a
#              reference site, to the other ten. Modelled as log(similarity)
#              with the same stage + covariates model as the functions, so a
#              contrast is a ratio: 1 means a site is as similar to reference
#              meadows as reference meadows are to each other. This is the
#              composition measure shown in Figs 1b and S3.
#   Distance to own-stage centroid, the dispersion within a stage (Fig. S4).
#              The centroid is that of all sites of the stage. A stage with few
#              sites has its sites pulled closer to their own centroid, so each
#              distance is multiplied by sqrt(n / (n - 1)), n being the number
#              of sites in the stage (the small-sample correction of
#              vegan::betadisper). Modelled untransformed with the same stage +
#              covariates model.
#   PCoA axes 1 and 2 for Figure 2.
#
# The distance to a centroid is computed directly from the squared Bray-Curtis
# dissimilarities, without an ordination:
#   d^2(site i, centroid of set S) = mean_j D2[i, j] - sum_jk D2[j, k] / (2 m^2),
# j and k running over the m sites of S. This is the exact distance in the
# Bray-Curtis space. Summing over PCoA axes gives the same number only if the
# axes with negative eigenvalues are subtracted, which cmdscale() does not do.
#
# The two sites that share a GPS reading, MD_ED1 and MD_NG1, also share
# covariates; this does not affect the composition analysis.
# =============================================================================
source("R/00_setup.R"); set.seed(2026)
site <- read.csv("out/site_level.csv"); quad <- read.csv("out/quadrat_level.csv")
site <- scale_cov(add_stage(site), site); NDRAW <- 10; NPERM <- 9999

# quadrats x taxa (counts or cover) -> sites x taxa (mean relative abundance over the site's quadrats)
site_matrix <- function(Q) {
  stopifnot(all(rowSums(Q) > 0))
  Q <- Q / rowSums(Q); s <- sub("_[0-9]+$", "", rownames(Q)); S <- rowsum(Q, s)
  S <- S / as.numeric(table(s)[rownames(S)])
  stopifnot(setequal(rownames(S), site$site_id), all(abs(rowSums(S) - 1) < 1e-9))
  S[site$site_id, ]                                   # rows in the order of the site table
}
bray <- function(M) as.matrix(vegdist(M, "bray"))
d2_centroid <- function(D2, i, S) mean(D2[i, S]) - sum(D2[S, S]) / (2 * length(S)^2)

analyse <- function(D) {                              # D: 52 x 52 Bray-Curtis matrix, rows as in `site`
  stopifnot(identical(rownames(D), site$site_id))
  st <- as.character(site$stage); n <- nrow(D); D2 <- D^2; ref <- which(st == "reference"); Dd <- as.dist(D)
  pa <- adonis2(as.formula(paste("Dd ~", COV, "+ stage")), data = site, permutations = NPERM, by = "margin")
  d_own <- sapply(1:n, function(i) { o <- which(st == st[i]); m <- length(o); sqrt(max(0, d2_centroid(D2, i, o))) * sqrt(m / (m - 1)) })
  sim_ref <- sapply(1:n, function(i) mean(1 - D[i, setdiff(ref, i)]))
  stopifnot(all(sim_ref > 0))                         # the log needs every site to share something with the reference sites
  pc <- cmdscale(Dd, k = 2, eig = TRUE)
  s <- site; s$d_own <- d_own; s$sim_ref <- sim_ref; s$pc1 <- pc$points[, 1]; s$pc2 <- pc$points[, 2]
  con <- lapply(c(sim_ref = "log(sim_ref)", d_own = "d_own"), function(v) contrast_set(lm(as.formula(paste(v, "~ stage +", COV)), s)))
  for (v in names(con)) con[[v]]$ref_mean <- mean(s[[v]][s$stage == "reference"])
  list(perm = data.frame(test = "five stages", n_sites = n, df = pa["stage", "Df"], df_residual = pa["Residual", "Df"], R2 = pa["stage", "R2"],
                         pseudo_F = pa["stage", "F"], p = pa["stage", "Pr(>F)"], permutations = NPERM),
       con = con, sites = s[, c("site_id", "stage", "sim_ref", "d_own", "pc1", "pc2")],
       prop = pc$eig[1:2] / sum(pc$eig[pc$eig > 0]), D = D)
}

# the same marginal test for one pair of categories, using only the sites of that pair
pairwise <- function(D, a, b) {
  k <- which(site$category %in% c(a, b)); s <- site[k, ]; s$category <- factor(s$category, c(a, b)); Dk <- as.dist(D[k, k])
  pa <- adonis2(as.formula(paste("Dk ~", COV, "+ category")), data = s, permutations = NPERM, by = "margin")
  data.frame(test = paste(b, "vs", a), n_sites = length(k), df = pa["category", "Df"], df_residual = pa["Residual", "Df"], R2 = pa["category", "R2"],
             pseudo_F = pa["category", "F"], p = pa["category", "Pr(>F)"], permutations = NPERM)
}

results <- list()
for (tax in c("bacteria", "fungi")) {
  depth <- c(bacteria = 18920, fungi = 40729)[[tax]]; counts <- microbe_counts(tax, quad)
  stopifnot(all(rowSums(counts) >= depth))
  D <- Reduce(`+`, lapply(1:NDRAW, function(k) bray(site_matrix(rrarefy(counts, depth))))) / NDRAW
  results[[tax]] <- c(analyse(D), ndraw = NDRAW)
}
results[["plant"]] <- c(analyse(bray(site_matrix(plant_cover(quad)))), ndraw = 1)

# The tables list plants first, then bacteria and fungi. The order of the calculations above is
# left as it is, because the random numbers used by a result depend on what was computed before it.
MEASURE <- c(sim_ref = "similarity to reference sites", d_own = "distance to own-stage centroid")
rows <- list(); perm <- list(); axes <- list()
for (tax in names(TAXA)) { res <- results[[tax]]
  for (v in names(MEASURE)) { x <- res$con[[v]]
    rows[[paste(tax, v)]] <- cbind(taxon = TAXA[[tax]], measure = MEASURE[[v]], scale = if (v == "sim_ref") "log (estimate is a log ratio)" else "untransformed", x) }
  perm[[tax]] <- cbind(taxon = TAXA[[tax]], res$perm)
  axes[[tax]] <- data.frame(taxon = tax, axis1 = res$prop[1], axis2 = res$prop[2], rarefaction_draws = res$ndraw)
  write.csv(res$sites, paste0("out/comp_", tax, "_sites.csv"), row.names = FALSE) }
T3 <- do.call(rbind, rows); rownames(T3) <- NULL
write.csv(T3, "out/TableS3_composition_contrasts.csv", row.names = FALSE)
write.csv(do.call(rbind, axes), "out/comp_pcoa_axes.csv", row.names = FALSE)

# Pairwise tests come last, so that the random numbers used above are the same with or without them.
pw <- list()
for (tax in names(results)) pw[[tax]] <- cbind(taxon = TAXA[[tax]], rbind(
  pairwise(results[[tax]]$D, "reference", "degraded"), pairwise(results[[tax]]$D, "reference", "restored"), pairwise(results[[tax]]$D, "degraded", "restored")))
T4 <- do.call(rbind, lapply(names(TAXA), function(tax) rbind(perm[[tax]], pw[[tax]]))); rownames(T4) <- NULL
write.csv(T4, "out/TableS4_composition_permanova.csv", row.names = FALSE); print(T4, digits = 3)
