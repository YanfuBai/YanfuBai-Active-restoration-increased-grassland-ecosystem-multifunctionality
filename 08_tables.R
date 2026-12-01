# =============================================================================
# 08_tables.R   Two bookkeeping tables for the supplement, straight from the data.
#
#   TableS13_protocols.csv     how many analysed restored sites follow each
#        restoration protocol, by stage. 21 of 25 share one protocol; the four
#        others are listed with their stage (two are 1-3 yr and two are 4-6 yr).
#   TableS15_excluded.csv      the sites not analysed (with the reason in the
#        site table) and the analysed quadrats without a usable microbial library.
# =============================================================================
source("R/00_setup.R")
st <- read.csv("data/site_table.csv"); full <- read.csv("data/full_data_by_quadrat.csv")

r <- add_stage(st[st$in_analysis == "yes" & st$category == "restored", ])
pv <- r %>% group_by(restoration_protocol, stage) %>% summarise(n_sites = n(), sites = paste(site_id, collapse = ", "), .groups = "drop") %>%
  arrange(desc(n_sites)) %>% as.data.frame()
pv$stage <- STAGE_LABELS[as.character(pv$stage)]
write.csv(pv, "out/TableS13_protocols.csv", row.names = FALSE); print(pv, width = 200)

ex_sites <- st[st$in_analysis != "yes", c("site_id", "county", "category", "age_years", "note")]
ex_sites$level <- "site"; names(ex_sites)[names(ex_sites) == "note"] <- "reason"; ex_sites$quadrat <- NA
y <- full[full$in_analysis == "yes", ]
ex_q <- y[is.na(y$bacteria_reads) | is.na(y$fungi_reads), c("site_id", "quadrat", "county", "category", "age_years")]
ex_q$reason <- ifelse(is.na(y$bacteria_reads[match(paste(ex_q$site_id, ex_q$quadrat), paste(y$site_id, y$quadrat))]) &
                      is.na(y$fungi_reads[match(paste(ex_q$site_id, ex_q$quadrat), paste(y$site_id, y$quadrat))]),
                      "no usable bacterial or fungal library; quadrat kept for plants and functions",
               ifelse(is.na(y$bacteria_reads[match(paste(ex_q$site_id, ex_q$quadrat), paste(y$site_id, y$quadrat))]),
                      "no usable bacterial library; see data/README.md", "no usable fungal library; see data/README.md"))
ex_q$level <- "quadrat"
ex <- rbind(ex_sites[, c("level", "site_id", "quadrat", "county", "category", "age_years", "reason")],
            ex_q[, c("level", "site_id", "quadrat", "county", "category", "age_years", "reason")])
write.csv(ex, "out/TableS15_excluded.csv", row.names = FALSE); print(ex, row.names = FALSE)
