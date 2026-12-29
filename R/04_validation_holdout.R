# ============================================================
# 04_validation_holdout.R - 30% holdout (Table S7a)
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

# --- Holdout 30% ---
set.seed(42)
n_val <- round(length(idx_loc_all) * 0.3)
idx_val <- sample(idx_loc_all, n_val)
idx_loc_fit <- setdiff(idx_loc_all, idx_val)

cat("Loc observations total:", length(idx_loc_all), "\n")
cat("In holdout:", length(idx_val), "\n")
cat("In model:", length(idx_loc_fit), "\n")

# --- Attribution ---
M <- attribute_once(obs, loc, bearing_mat, dist_mat,
                     idx_dir, idx_loc_fit,
                     SIGMA, TAU_LAD, LAD_MIN, LAD_MAX,
                     CUTOFF, R0, LOC_TOP_N)

days <- sort(unique(obs$day))
usage <- matrix(0, nrow = n_loc, ncol = length(days),
                dimnames = list(loc$name, as.character(days)))
for (dd in days) {
  idx <- which(obs$day == dd)
  usage[, as.character(dd)] <- colSums(M[idx, 1:n_loc, drop = FALSE])
}

modelled_bn <- tibble(
  name = colnames(M),
  modelled_bird_nights = as.numeric(colSums(M, na.rm = TRUE))
)

# --- Rank among 34 sites ---
ranked <- modelled_bn %>%
  filter(!name %in% c("loc35", "unassigned")) %>%
  arrange(desc(modelled_bird_nights)) %>%
  mutate(rank = row_number())

# --- Observed sites in holdout ---
map_code_to_name <- make_map_code_to_name()
observed <- obs[idx_val, ] %>%
  mutate(name = map_code_to_name[loc]) %>%
  group_by(name) %>%
  summarise(n_records_held_out = n(),
            observed_birds = sum(number, na.rm = TRUE), .groups = "drop")

# --- Table S7a ---
table_s7a <- observed %>%
  left_join(ranked %>% dplyr::select(name, modelled_bird_nights, rank),
            by = "name") %>%
  mutate(in_top10 = rank <= 10) %>%
  rename(Model_rank = rank, Top_10_predicted = in_top10) %>%
  arrange(Model_rank)

write_excel_csv2(table_s7a, "results/tables/Table_S7a_holdout_validation.csv")
print(table_s7a)
cat("\nIn top-10:", sum(table_s7a$Top_10_predicted, na.rm = TRUE),
    "of", nrow(table_s7a), "\n")