# =============================================================================
# 05_gamma.R   Diversity of the whole site (the quadrats of a site pooled). Writes Table S2.
#
# The quadrats of a site are pooled. Plant cover is summed over the three quadrats.
# Microbial raw counts are summed over the quadrats that have a library (three at
# most sites, two at three sites for bacteria and at two sites for fungi; the
# number is in the *_n_samples columns of site_gamma.csv). The pool is rarefied to
# twice the per-sample depth, so every site is compared at the same number of
# reads (averaged over 10 draws). A site with two libraries still covers two
# quadrats of ground and not three. Hill q0, q1, q2 of the pool, then the same log-scale
# stage model as 02_primary.R, at the site level.
# =============================================================================
source("R/00_setup.R"); set.seed(7)
site <- read.csv("out/site_level.csv"); quad <- read.csv("out/quadrat_level.csv")
site <- scale_cov(add_stage(site), site)
G <- site[, c("site_id", "stage", "age_years", paste0(COVARIATES, "_s"))]
for (tax in c("bacteria", "fungi")) {
  depth <- c(bacteria = 18920, fungi = 40729)[[tax]]; counts <- microbe_counts(tax, quad)
  s <- sub("_[0-9]+$", "", rownames(counts)); pooled <- rowsum(counts, s); nq <- as.numeric(table(s)[rownames(pooled)])
  h <- t(sapply(rownames(pooled), function(x) rowMeans(sapply(1:10, function(k) hill3(rrarefy(pooled[x, , drop = FALSE], 2 * depth)[1, ])))))
  colnames(h) <- paste0(tax, "_gamma_q", 0:2)
  G <- merge(G, data.frame(site_id = rownames(h), h, setNames(list(nq), paste0(tax, "_n_samples")), check.names = FALSE), by = "site_id", all.x = TRUE)
}
P <- plant_cover(quad); pooled <- rowsum(P, sub("_[0-9]+$", "", rownames(P)))
h <- t(apply(pooled, 1, hill3)); colnames(h) <- paste0("plant_gamma_q", 0:2)
G <- merge(G, data.frame(site_id = rownames(h), h, check.names = FALSE), by = "site_id", all.x = TRUE)
write.csv(G, "out/site_gamma.csv", row.names = FALSE)
G$stage <- factor(G$stage, levels = STAGES)
rows <- list()
for (tax in c("plant", "bacteria", "fungi")) for (q in 0:2) {
  col <- paste0(tax, "_gamma_q", q); d <- G[!is.na(G[[col]]), ]
  fit <- lm(as.formula(paste0("log(", col, ") ~ stage + ", COV)), d)
  r <- cbind(response = paste(TAXA[[tax]], paste0("q", q)), as_pct(contrast_set(fit))); r$n <- nrow(d)
  r$ref_mean <- mean(d[[col]][d$stage == "reference"]); rows[[col]] <- r }
write.csv(do.call(rbind, rows), "out/TableS2_site_pooled_diversity.csv", row.names = FALSE)
