# ============================================================
# 03_sensitivity.R - 324 combinations
# ============================================================
source("R/00_setup.R")

obs <- read_obs()
loc <- read_locations() %>% filter(kod != 35)
loc <- loc %>% mutate(kod=as.integer(kod), N=fix_num(N), E=fix_num(E),
                       area=fix_num(area), distance=fix_num(distance))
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
idx_loc <- which(is.na(obs$direction_num))
days <- sort(unique(obs$day))

grid <- expand.grid(
  SIGMA     = c(10, 15, 20, 25),
  TAU_LAD   = c(10, 20, 30),
  CUTOFF    = c(0.01, 0.05, 0.10),
  R0        = c(2, 5, 10),
  LOC_TOP_N = c(1, 3, 5),
  stringsAsFactors = FALSE
)

cat("Combinations:", nrow(grid), "\n")
results <- vector("list", nrow(grid))
t0 <- Sys.time()

for (i in seq_len(nrow(grid))) {
  p <- grid[i, ]
  M <- attribute_once(obs, loc, bearing_mat, dist_mat,
                       idx_dir, idx_loc,
                       p$SIGMA, p$TAU_LAD, LAD_MIN, LAD_MAX,
                       p$CUTOFF, p$R0, p$LOC_TOP_N)
  usage <- matrix(0, nrow = n_loc, ncol = length(days),
                  dimnames = list(loc$name, as.character(days)))
  for (dd in days) {
    idx <- which(obs$day == dd)
    usage[, as.character(dd)] <- colSums(M[idx, 1:n_loc, drop = FALSE])
  }
  nm <- network_metrics(usage)
  results[[i]] <- data.frame(p,
                              Q = nm$Q, n_modules = nm$n_modules,
                              key_stable = nm$key_stable,
                              n_edges = nm$n_edges,
                              mod_sizes = nm$sizes,
                              stringsAsFactors = FALSE)
  if (i %% 50 == 0) cat(sprintf("%d/%d (%.1f min)\n", i, nrow(grid),
                                 as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

sensitivity <- bind_rows(results)
write_excel_csv2(sensitivity, "results/tables/Table_S6a_sensitivity_324.csv")

# --- Table S6b (summary) ---
summarise_by_param <- function(data, pname) {
  data %>% group_by(value = .data[[pname]]) %>%
    summarise(n = n(),
              key_stable_pct = round(mean(key_stable, na.rm = TRUE) * 100, 1),
              n_2_modules_pct = round(mean(n_modules == 2, na.rm = TRUE) * 100, 1),
              Q_mean = round(mean(Q, na.rm = TRUE), 3),
              Q_min  = round(min(Q, na.rm = TRUE), 3),
              Q_max  = round(max(Q, na.rm = TRUE), 3),
              .groups = "drop") %>%
    mutate(Parameter = pname) %>%
    dplyr::select(Parameter, Value = value, everything())
}

table_s6b <- bind_rows(
  summarise_by_param(sensitivity, "SIGMA"),
  summarise_by_param(sensitivity, "TAU_LAD"),
  summarise_by_param(sensitivity, "CUTOFF"),
  summarise_by_param(sensitivity, "R0"),
  summarise_by_param(sensitivity, "LOC_TOP_N")
) %>% mutate(Parameter = recode(Parameter,
    "SIGMA" = "sigma (deg)", "TAU_LAD" = "tau (deg)",
    "CUTOFF" = "Cutoff", "R0" = "r0 (km)", "LOC_TOP_N" = "k_loc"))

write_excel_csv2(table_s6b, "results/tables/Table_S6b_sensitivity_summary.csv")

# --- Table S6c (unstable) ---
unstable <- sensitivity %>% filter(!key_stable | is.na(key_stable))
write_excel_csv2(unstable, "results/tables/Table_S6c_unstable_combinations.csv")

# --- Summary ---
cat("\n=== SENSITIVITY SUMMARY ===\n")
cat("Combinations:", nrow(sensitivity),
    "| key_stable:", sum(sensitivity$key