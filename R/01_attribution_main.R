# ============================================================
# 01_attribution_main.R
# Main matrix: VALIDATION_FRAC = 0 (all 47 "loc" records in model)
# ============================================================
source("R/00_setup.R")

# --- 1. Read ---
obs <- read_obs()
loc <- read_locations()
map_code_to_name <- make_map_code_to_name()

# --- 2. Exclude Ladoga from site list ---
loc <- loc %>% filter(kod != 35)
n_loc <- nrow(loc)

# --- 3. Type coercion ---
obs <- obs %>%
  mutate(
    N = fix_num(N), E = fix_num(E),
    number = fix_num(number),
    direction_num = fix_num(direction)
  )

loc <- loc %>%
  mutate(
    kod = as.integer(kod),
    N = fix_num(N), E = fix_num(E),
    area = fix_num(area), distance = fix_num(distance)
  )

# --- 4. Bearing / dist matrices ---
n_obs <- nrow(obs)
bearing_mat <- matrix(NA_real_, n_obs, n_loc)
dist_mat    <- matrix(NA_real_, n_obs, n_loc)

for (i in seq_len(n_obs)) {
  if (is.na(obs$N[i]) || is.na(obs$E[i])) next
  bearing_mat[i, ] <- bearing(
    c(obs$E[i], obs$N[i]),
    cbind(loc$E, loc$N)
  ) %% 360
  dist_mat[i, ] <- distHaversine(
    c(obs$E[i], obs$N[i]),
    cbind(loc$E, loc$N)
  ) / 1000
}

# --- 5. Indices ---
idx_dir <- which(!is.na(obs$direction_num))
idx_loc <- which(is.na(obs$direction_num))

cat("Total rows:", n_obs, "\n")
cat("Directed:", length(idx_dir), "\n")
cat("Loc observations:", length(idx_loc), "\n")
cat("Total birds:", sum(obs$number, na.rm = TRUE), "\n")

# --- 6. Attribution (all 47 loc in model) ---
M_full <- attribute_once(
  obs, loc, bearing_mat, dist_mat,
  idx_dir = idx_dir, idx_loc_fit = idx_loc,
  SIGMA = SIGMA, TAU_LAD = TAU_LAD,
  LAD_MIN = LAD_MIN, LAD_MAX = LAD_MAX,
  CUTOFF = CUTOFF, R0 = R0, LOC_TOP_N = LOC_TOP_N
)

# --- 7. Usage matrix (34 sites x 25 nights) ---
days <- sort(unique(obs$day))
usage <- matrix(0, nrow = n_loc, ncol = length(days),
                dimnames = list(loc$name, as.character(days)))

for (dd in days) {
  idx <- which(obs$day == dd)
  usage[, as.character(dd)] <- colSums(M_full[idx, 1:n_loc, drop = FALSE])
}

cat("Usage matrix:", nrow(usage), "sites x", ncol(usage), "nights\n")

# --- 8. Modelled bird-nights ---
modelled_bn <- tibble(
  name = colnames(M_full),
  modelled_bird_nights = as.numeric(colSums(M_full, na.rm = TRUE))
) %>% arrange(desc(modelled_bird_nights))

print(modelled_bn, n = 40)

# --- 9. Save ---
write_excel_csv2(
  as.data.frame(usage) %>% rownames_to_column("station"),
  "results/tables/usage_matrix_main.csv"
)
write_excel_csv2(modelled_bn, "results/tables/modelled_bird_nights_main.csv")

# --- 10. Attribution by observation (for Supplementary/check) ---
attribution_by_obs <- bind_cols(
  obs %>% dplyr::select(day, loc, N, E, species, time, number, direction),
  as_tibble(M_full, .name_repair = "unique")
)
write_excel_csv2(attribution_by_obs, "results/tables/attribution_by_observation_main.csv")

cat("\n=== Done: main matrix ===\n")