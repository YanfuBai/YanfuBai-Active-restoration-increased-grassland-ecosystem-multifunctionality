# =============================================================================
# 09_function_space.R   The eight functions treated as a multivariate response,
# in the same way as species composition in 04_composition.R. Input for Fig. 3.
# Writes Tables S9 and S10.
#
# Each site has eight function values (site means, 0-10 cm for roots and soil).
# They are log-transformed, as in the models of 02_primary.R, and each function
# is centred and scaled to unit variance over the 52 sites, so that all eight
# count equally.
#
#   PCA        prcomp() of the 52 x 7 matrix. Site scores and function loadings
#              on the first two axes are drawn in Fig. 3a. The sign of a PCA
#              axis is arbitrary, so the axes are turned to a fixed direction:
#              root C stock loads positively on axis 1 and aboveground biomass
#              on axis 2.
#   PERMANOVA  Euclidean distance among sites on the same eight standardised
#              functions. adonis2(dist ~ covariates + stage, by = "margin"),
#              9999 permutations, then the same test for each pair of the three
#              categories. This is the test used for composition, applied to
#              functions.
#
# Outputs
#   TableS9_function_permanova.csv  the five-stage test and the three pairwise tests
#   TableS10_function_pca.csv        loadings of the eight functions on all eight
#                                   axes, and the percent of variance of each axis
#   function_space_sites.csv        site scores on axes 1 and 2, with stage
# =============================================================================
source("R/00_setup.R"); set.seed(2026)
site <- read.csv("out/site_level.csv"); site <- scale_cov(add_stage(site), site); NPERM <- 9999
stopifnot(nrow(site) == 52, !anyNA(site[, unname(FUNCTIONS)]))

X <- scale(log(as.matrix(site[, unname(FUNCTIONS)]))); colnames(X) <- names(FUNCTIONS); rownames(X) <- site$site_id
pc <- prcomp(X, center = FALSE, scale. = FALSE)          # X is already centred and scaled
flip <- c(sign(pc$rotation["Root C stock", 1]), sign(pc$rotation["Aboveground biomass", 2]), rep(1, ncol(X) - 2))
pc$rotation <- sweep(pc$rotation, 2, flip, "*"); pc$x <- sweep(pc$x, 2, flip, "*")
pct <- 100 * pc$sdev^2 / sum(pc$sdev^2)

write.csv(data.frame(site_id = site$site_id, stage = site$stage, pc1 = pc$x[, 1], pc2 = pc$x[, 2]), "out/function_space_sites.csv", row.names = FALSE)
L <- rbind(data.frame(row = colnames(X), pc$rotation, row.names = NULL), data.frame(row = "percent of variance", t(setNames(pct, colnames(pc$rotation)))))
names(L) <- c("variable", paste0("pc", seq_len(ncol(X))))
write.csv(L, "out/TableS10_function_pca.csv", row.names = FALSE); print(L, digits = 2)

D <- as.matrix(dist(X))
test <- function(k, term, label) {
  s <- site[k, ]; if (term == "category") s$category <- factor(s$category); Dk <- as.dist(D[k, k])
  pa <- adonis2(as.formula(paste("Dk ~", COV, "+", term)), data = s, permutations = NPERM, by = "margin")
  data.frame(test = label, n_sites = length(k), df = pa[term, "Df"], df_residual = pa["Residual", "Df"], R2 = pa[term, "R2"], pseudo_F = pa[term, "F"], p = pa[term, "Pr(>F)"], permutations = NPERM)
}
pair <- function(a, b) test(which(site$category %in% c(a, b)), "category", paste(b, "vs", a))
P <- rbind(test(seq_len(nrow(site)), "stage", "five stages"), pair("reference", "degraded"), pair("reference", "restored"), pair("degraded", "restored"))
write.csv(P, "out/TableS9_function_permanova.csv", row.names = FALSE); print(P, digits = 3)
