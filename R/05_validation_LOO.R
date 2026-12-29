# ============================================================
# 05_validation_LOO.R - Leave-one-station-out (Table S7b)
# ============================================================
source("R/00_setup.R")

obs <- read_obs()
loc <- read_locations() %>% filter(kod != 35)
loc <- loc %>% mutate(kod=as.integer(kod), N=fix_num(N), E=fix_num(E))
obs <- obs %>% mutate(N=fix_num(N), E=fix_num(E),
                       number=fix_num(number), direction_num=fix_num(direction))

n_obs <- nrow(obs); n_loc <- nrow(loc)
bearing_mat <- matrix(NA_real_, n_obs, n_loc)
dist_mat    <- matrix(NA_real_, n_obs, n_loc)
for (i in seq_len(n_obs)) {
  if (is.na(obs$N[i]) || is.na(obs$E[i])) next
  bearing_mat[i, ] <- bearing(c(obs$E[i], obs$N[i]), cbind(loc$E, loc$N)) %% 360
  dist_mat[i, ] <- distHaversine(c(obs$E[i], obs$N[i]),
                                  cbind(loc$E, loc$N)) / 1000
}

idx_dir <- which(!is.na(obs$direction_num))
idx_loc_all <- which(is.na(obs$direction_num))
map_code_to_name <- make_map_code_to_name()

# Sites with loc records
loc_sites <- obs %>%
  filter(is.na(direction_num)) %>%
  mutate(name = map_code_to_name[loc]) %>%
  group_by(name) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(desc(n)) %>%
  pull(name)

cat("Sites with loc records:", paste(loc_sites, collapse = ", "), "\n")

# LOO for each site
loo_results <- lapply(loc_sites, function(site_drop) {
  drop_idx <- which(is.na(obs$direction_num) &
                     map_code_to_name[obs$loc] == site_drop)
  idx_loc_fit <- setdiff(idx_loc_all, drop_idx)

  cat("  LOO", site_drop, ": drop", length(drop_idx), "records\n")

  M <- attribute_once(obs, loc, bearing_mat, dist_mat,
                       idx_dir, idx_loc_fit,
                       SIGMA, TAU_LAD, LAD_MIN, LAD_MAX,
                       CUTOFF, R0, LOC_TOP_N)

  bn <- tibble(name = colnames(M),
               modelled_bird_nights = as.numeric(colSums(M, na.rm = TRUE))) %>%
    filter(!name %in% c("loc35", "unassigned")) %>%
    arrange(desc(modelled_bird_nights)) %>%
    mutate(rank = row_number())

  r <- bn %>% filter(name == site_drop) %>% pull(rank)
  data.frame(site = site_drop,
             n_dropped = length(drop_idx),
             rank_in_loo = if (length(r) == 0) NA_integer_ else r,
             in_top10_loo = if (length(r) == 0) FALSE else r <= 10)
}) %>% bind_rows() %>% arrange(rank_in_loo)

print(loo_results)
write_excel_csv2(loo_results, "results/tables/Table_S7b_LOO_validation.csv")
cat("\nIn top-10:", sum(loo_results$in_top10_loo), "of", nrow(loo_results), "\n")