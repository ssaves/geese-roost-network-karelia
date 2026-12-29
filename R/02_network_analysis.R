# ============================================================
# 02_network_analysis.R
# Q, Mantel, ANOSIM, LISA, early/late, Ward (k = 4), KNN-4
# ============================================================
source("R/00_setup.R")

# --- 1. Read main matrix ---
usage <- read_csv2("results/tables/usage_matrix_main.csv") %>%
  column_to_rownames("station") %>% as.matrix()

modelled_bn <- read_csv2("results/tables/modelled_bird_nights_main.csv")

loc <- read_locations() %>% filter(kod != 35) %>%
  mutate(N = fix_num(N), E = fix_num(E), area = fix_num(area))

# --- 2. Network and Louvain ---
nm <- network_metrics(usage, thr = 0.25)
comm <- nm$comm; mod_of <- nm$mod_of
g <- nm$g

cat("\n=== Network metrics ===\n")
cat("Q =", nm$Q, "\n")
cat("Modules:", nm$n_modules, "| sizes:", nm$sizes, "\n")
cat("Edges (Jaccard >= 0.25):", nm$n_edges, "\n")
cat("Key (4) in one module:", nm$key_stable, "\n")

# --- 3. Null model (999 permutations) ---
set.seed(42)
Q_null <- replicate(999, {
  gr <- sample_degseq(degree(g), method = "vl")
  modularity(cluster_louvain(gr))
})
p_null <- mean(Q_null >= nm$Q)
cat("Null Q:", round(mean(Q_null), 4), "+/-", round(sd(Q_null), 4), "\n")
cat("p < 0.001:", p_null < 0.001, "\n")
cat("SD above null:", round((nm$Q - mean(Q_null)) / sd(Q_null), 1), "\n")

# --- 4. Walktrap + ARI ---
comm_wt <- cluster_walktrap(g, weights = E(g)$weight)
Q_wt <- modularity(comm_wt)
ARI <- mclust::adjustedRandIndex(as.integer(membership(comm)),
                                  as.integer(membership(comm_wt)))
cat("Walktrap Q =", round(Q_wt, 3), "| ARI =", round(ARI, 3), "\n")

# --- 5. Mantel ---
dist_km <- matrix(NA_real_, n_loc <- nrow(loc), n_loc,
                  dimnames = list(loc$name, loc$name))
for (i in seq_len(n_loc)) {
  dist_km[i, ] <- distHaversine(
    c(loc$E[i], loc$N[i]),
    cbind(loc$E, loc$N)
  ) / 1000
}

used <- usage > 0
m_jac  <- mantel(as.dist(dist_km), vegdist(used,  method = "jaccard"),
                 permutations = 9999, method = "spearman")
m_bray <- mantel(as.dist(dist_km), vegdist(usage, method = "bray"),
                 permutations = 9999, method = "spearman")
cat("\nMantel Jaccard: r =", round(m_jac$statistic, 3),
    "p =", m_jac$signif, "\n")
cat("Mantel Bray:    r =", round(m_bray$statistic, 3),
    "p =", m_bray$signif, "\n")

# --- 6. ANOSIM ---
ok <- !is.na(mod_of)
ano <- anosim(vegdist(used[ok, ], method = "jaccard"),
              mod_of[ok], permutations = 9999)
cat("ANOSIM: R =", round(ano$statistic, 3), "p =", ano$signif, "\n")

# --- 7. Ward k = 4 ---
usage_hel <- decostand(usage, method = "hellinger")
bc <- vegdist(usage_hel, method = "bray")
hc <- hclust(bc, method = "ward.D2")
sil <- sapply(2:6, function(k) mean(silhouette(cutree(hc, k), bc)[, "sil_width"]))
names(sil) <- paste0("k=", 2:6)
cat("\nSilhouette by k:", paste(names(sil), round(sil, 3), collapse = ", "), "\n")

cl_use <- cutree(hc, k = 4)   # k = 4

# Within/between for k = 4
wb <- function(cl, dmat) {
  cl <- as.factor(cl)
  pr <- combn(seq_along(cl), 2)
  same <- cl[pr[1, ]] == cl[pr[2, ]]
  data.frame(
    within  = mean(dmat[cbind(pr[1, ][same],  pr[2, ][same])]),
    between = mean(dmat[cbind(pr[1, ][!same], pr[2, ][!same])])
  )
}
wb_obs <- wb(cl_use, dist_km)
cat("Within/between:", round(wb_obs$within, 1), "/",
    round(wb_obs$between, 1), "km\n")
cat("Cluster sizes (k = 4):\n")
print(table(cl_use))

# --- 8. LISA ---
coords_utm <- st_transform(
  st_as_sf(loc, coords = c("E", "N"), crs = 4326), 32636
) %>% st_coordinates()
nb <- knn2nb(knearneigh(coords_utm, k = 4), row.names = loc$name)
lw <- nb2listw(nb, style = "W")
locm <- localmoran(rowSums(usage), lw)

lag_val <- lag.listw(lw, rowSums(usage))
m <- rowSums(usage) - mean(rowSums(usage))
m_lag <- lag_val - mean(lag_val)
p_moran <- locm[, "Pr(z != E(Ii))"]
quadrant <- case_when(
  p_moran < 0.05 & m > 0 & m_lag > 0 ~ "HH",
  p_moran < 0.05 & m < 0 & m_lag < 0 ~ "LL",
  p_moran < 0.05 & m > 0 & m_lag < 0 ~ "HL",
  p_moran < 0.05 & m < 0 & m_lag > 0 ~ "LH",
  TRUE ~ "NS"
)
cat("\nLISA:", paste(names(table(quadrant)), table(quadrant),
                     sep = "=", collapse = ", "), "\n")

# --- 9. KNN-4 ---
nb4326 <- knn2nb(
  knearneigh(st_coordinates(st_transform(
    st_as_sf(loc, coords = c("E", "N"), crs = 4326), 32636)), k = 4),
  row.names = loc$name
)

nb_to_igraph <- function(nb) {
  ids <- attr(nb, "region.id")
  edges <- do.call(rbind, lapply(seq_along(nb), function(i) {
    if (length(nb[[i]]) == 0 || nb[[i]][1] == 0) return(NULL)
    data.frame(from = ids[i], to = ids[nb[[i]]], stringsAsFactors = FALSE)
  }))
  edges <- edges %>%
    dplyr::rowwise() %>%
    dplyr::mutate(key = paste(sort(c(from, to)), collapse = "|")) %>%
    dplyr::ungroup() %>%
    dplyr::distinct(key, .keep_all = TRUE) %>%
    dplyr::select(from, to)

  igraph::graph_from_data_frame(
    edges, directed = FALSE,
    vertices = data.frame(name = ids)
  )
}

g_knn <- nb_to_igraph(nb4326)
knn_comp <- igraph::components(g_knn)$membership
agree <- sum(knn_comp == mod_of[names(knn_comp)]) / length(mod_of)
cat("\nKNN-4 vs Louvain agreement:", round(agree * 100, 1), "%\n")

# --- 10. Early / Late ---
date_cols <- colnames(usage)
date_objs <- as.Date(date_cols, format = "%d.%m.%Y")
early_cols <- date_cols[date_objs <  as.Date("2026-05-01")]
late_cols  <- date_cols[date_objs >= as.Date("2026-05-01")]
cat("\nEarly nights:", length(early_cols),
    "| Late nights:", length(late_cols), "\n")

nm_early <- network_metrics(usage[, early_cols, drop = FALSE])
nm_late  <- network_metrics(usage[, late_cols,  drop = FALSE])
cat("Early Q =", nm_early$Q, "| Late Q =", nm_late$Q, "\n")
cat("Early edges =", nm_early$n_edges, "| Late edges =", nm_late$n_edges, "\n")

# --- 11. Save results ---
summary_tbl <- tibble(
  name = loc$name,
  module = mod_of[loc$name],
  cl_use = cl_use[loc$name],
  modelled_bird_nights = rowSums(usage)[loc$name],
  Ii = as.numeric(locm[, "Ii"]),
  p_moran = p_moran,
  lisa = quadrant,
  area = loc$area, N_lat = loc$N, E_lon = loc$E
) %>% arrange(desc(modelled_bird_nights))

write_csv2(summary_tbl, "results/tables/sites_summary.csv")

cat("\n=== Done: network analysis (k = 4) ===\n")