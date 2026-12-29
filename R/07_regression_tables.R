# ============================================================
# 07_regression_tables.R - Table S2 (OLS), S3 (robust vs OLS)
# ============================================================
source("R/00_setup.R")

modelled_bn <- read_csv2("results/tables/modelled_bird_nights_main.csv")

loc <- read_locations() %>% filter(kod != 35) %>%
  mutate(N = fix_num(N), E = fix_num(E),
         area = fix_num(area), distance = fix_num(distance))

model_loc <- read_csv2("data/model_locations.csv",
                        col_types = cols(.default = "c")) %>%
  mutate(water = fix_num(water), forest = fix_num(forest))

# --- Data (all select via dplyr::) ---
dat <- loc %>%
  dplyr::select(name, area, distance) %>%
  left_join(
    model_loc %>% dplyr::select(location, water, forest),
    by = c("name" = "location")
  ) %>%
  left_join(
    modelled_bn %>%
      filter(!name %in% c("loc35", "unassigned")) %>%
      dplyr::select(name, modelled_bird_nights),
    by = "name"
  ) %>%
  mutate(
    log10_N = log10(modelled_bird_nights + 1),
    log10_S = log10(area)
  )

cat("Observations:", nrow(dat), "\n")
stopifnot(nrow(dat) == 34)

# --- Models (MASS:: explicitly) ---
lm_mod  <- lm(log10_N ~ log10_S + distance + water, data = dat)
rlm_mod <- MASS::rlm(log10_N ~ log10_S + distance + water, data = dat)

# --- Table S2 (OLS + VIF) ---
vif_vals <- car::vif(lm_mod)

table_s2 <- broom::tidy(lm_mod, conf.int = TRUE) %>%
  mutate(VIF = if_else(term == "(Intercept)", NA_real_, vif_vals[term])) %>%
  rename(Predictor = term, Beta = estimate, SE = std.error,
         t = statistic, p = p.value, CI_low = conf.low, CI_high = conf.high) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

write_excel_csv2(table_s2, "results/tables/Table_S2_OLS_coefficients.csv")
print(table_s2)

# --- Table S3 (OLS vs RLM) ---
tidy_lm  <- broom::tidy(lm_mod,  conf.int = TRUE) %>% mutate(Model = "OLS")
tidy_rlm <- broom::tidy(rlm_mod, conf.int = TRUE) %>% mutate(Model = "Robust")

table_s3 <- bind_rows(tidy_lm, tidy_rlm) %>%
  dplyr::select(Model, Predictor = term, Beta = estimate, SE = std.error,
                t = statistic, p = p.value, CI_low = conf.low, CI_high = conf.high) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

write_excel_csv2(table_s3, "results/tables/Table_S3_OLS_vs_RLM.csv")
print(table_s3)

# --- Model fit ---
s <- summary(lm_mod); fs <- s$fstatistic
fit <- data.frame(
  Model = c("OLS", "Robust"),
  R2 = round(c(s$r.squared,
               1 - (summary(rlm_mod)$sigma^2 / var(dat$log10_N))), 3),
  adj_R2 = round(c(s$adj.r.squared, NA), 3),
  F = round(c(fs["value"], NA), 2),
  p = signif(c(pf(fs["value"], fs["numdf"], fs["dendf"], lower.tail = FALSE), NA), 3),
  AIC = round(c(AIC(lm_mod), NA), 1)
)

write_excel_csv2(fit, "results/tables/Table_S2_S3_model_fit.csv")
print(fit)

cat("\n=== Done: regression tables ===\n")