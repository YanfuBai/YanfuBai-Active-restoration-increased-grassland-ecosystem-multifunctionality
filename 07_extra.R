# =============================================================================
# 07_extra.R   Two inputs for Figure 2 (composition). Writes Table S5.
#
#   TableS5_plant_species.csv   where each species sits on the plant PCoA from
#        04_composition.R. A species' score is the weighted average of the site
#        scores, weighted by the species' relative cover at each site (the usual
#        way to add species to a PCoA). mean_rel_cover is kept so the figure can
#        label only the common species; rare species get extreme scores.
#   plant_groups_cover_sites.csv   percent cover per site of the Kobresia-type
#        sedges that dominate reference meadows (Carex parvula = Kobresia
#        pygmaea, C. alatauensis = K. humilis, C. atrofusca) and of the grasses
#        in the sowing mixtures (Elymus nutans, Festuca sinensis and Poa
#        crymophila).
#
# The Poa of these grasslands is Poa crymophila. The survey sheets and the data
# files name it Poa annua. The data files are left as they are, and the name is
# corrected here in the species table.
# =============================================================================
source("R/00_setup.R")
quad <- read.csv("out/quadrat_level.csv"); site <- add_stage(read.csv("out/site_level.csv"))
P <- plant_cover(quad)                                  # quadrats x species, percent cover
sid <- sub("_[0-9]+$", "", rownames(P))

# site x species mean relative cover, then weighted-average species scores
R <- P / rowSums(P); R[is.na(R)] <- 0; S <- rowsum(R, sid) / as.numeric(table(sid)[rownames(rowsum(R, sid))])
C <- read.csv("out/comp_plant_sites.csv"); C <- C[match(rownames(S), C$site_id), ]
w <- sweep(S, 2, colSums(S), "/")                       # each species' weights over sites sum to 1
sc <- data.frame(species = gsub("_", " ", colnames(S)), pc1 = as.numeric(t(w) %*% C$pc1), pc2 = as.numeric(t(w) %*% C$pc2),
                 mean_rel_cover = colMeans(S))
stopifnot(sum(sc$species == "Poa annua") == 1, !"Poa crymophila" %in% sc$species)
sc$species[sc$species == "Poa annua"] <- "Poa crymophila"
# mean percent cover of each species in reference, degraded and restored sites (mean of the site means)
A <- rowsum(P, sid) / as.numeric(table(sid)[rownames(rowsum(P, sid))]); cat_of <- site$category[match(rownames(A), site$site_id)]
stopifnot(!anyNA(cat_of), identical(colnames(A), colnames(S)), identical(sub("Poa crymophila", "Poa annua", sc$species), gsub("_", " ", colnames(S))))
for (k in c("reference", "degraded", "restored")) sc[[paste0("cover_", k)]] <- colMeans(A[cat_of == k, , drop = FALSE])
sc <- sc[order(-sc$mean_rel_cover), ]
write.csv(sc, "out/TableS5_plant_species.csv", row.names = FALSE)

# sedge and sown-grass cover by site
SEDGES <- c("Carex_parvula", "Carex_alatauensis", "Carex_atrofusca")
SOWN   <- c("Elymus_nutans", "Festuca_sinensis", "Poa_annua")      # Poa_annua is the data name of Poa crymophila
stopifnot(all(c(SEDGES, SOWN) %in% colnames(P)))
cov <- rowsum(P[, c(SEDGES, SOWN)], sid) / as.numeric(table(sid)[rownames(rowsum(P, sid))])   # site mean % cover
g <- data.frame(site_id = rownames(cov), sedges_pct = rowSums(cov[, SEDGES, drop = FALSE]),
                sown_grasses_pct = rowSums(cov[, SOWN, drop = FALSE]))
g <- merge(g, site[, c("site_id", "stage", "age_years")], by = "site_id")
write.csv(g, "out/plant_groups_cover_sites.csv", row.names = FALSE)
print(g %>% group_by(stage) %>% summarise(sedges = round(mean(sedges_pct), 1), sown = round(mean(sown_grasses_pct), 1)))
print(head(sc, 10), digits = 3)
