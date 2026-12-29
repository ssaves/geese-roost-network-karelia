# ============================================================
# 06_weather_tables.R - Table S1b (coefficients), S1c (fit)
# ============================================================
source("R/00_setup.R")
library(broom)

df <- read.csv2("data/Weather and number_NORM.csv",
                header = TRUE, dec = ",",
                stringsAsFactors = FALSE, na.strings = c("NA", ""),
                fileEncoding = "UTF-8-BOM")
names(df) <- trimws(names(df))
df$Date <- as.Date(df$Date, format = "%d.%m.%Y")
for (col in setdiff(names(df), "Date")) df[[col]] <- suppressWarnings(as.numeric(df[[col]]))

slot_cols <- grep("^Slot_", names(df), value = TRUE)
minutes <- as.numeric(sub("Slot_", "", slot_cols))
ord <- order(minutes); slot_cols <- slot_cols[ord]; minutes <- minutes[ord]
df[, slot_cols][is.na(df[, slot_cols])] <- 0

predictors <- c("Temperature", "Humidity", "Pressure", "Speed", "Direction")
cov_label <- c(Temperature = "Temperature (deg C)", Humidity = "Humidity (%)",
               Pressure = "Pressure (mm Hg)", Speed = "Wind speed (m/s)",
               Direction = "Wind direction (deg)")

coef_tbl <- data.frame(); fit_tbl <- data.frame()
for (i in seq_along(slot_cols)) {
  col <- slot_cols[i]
  m <- lm(as.formula(paste(col, "~", paste(predictors, collapse = " + "))), data = df)
  t <- broom::tidy(m, conf.int = TRUE) %>% filter(term != "(Intercept)") %>%
    mutate(interval_min = minutes[i])
  coef_tbl <- bind_rows(coef_tbl, t)
  s <- summary(m); fs <- s$fstatistic
  fit_tbl <- bind_rows(fit_tbl, data.frame(
    interval_min = minutes[i], n_obs = nobs(m),
    r_squared = round(s$r.squared, 3),
    adj_r_squared = round(s$adj.r.squared, 3),
    F_statistic = round(fs["value"], 2),
    df1 = unname(fs["numdf"]), df2 = unname(fs["dendf"]),
    F_p_value = signif(pf(fs["value"], fs["numdf"], fs["dendf"],
                           lower.tail = FALSE), 3)))
}

table_s1b <- coef_tbl %>%
  mutate(covariate = cov_label[term],
         significant = if_else(p.value < 0.05, "Yes", "No")) %>%
  dplyr::select(interval_min, covariate, beta = estimate, se = std.error,
                t = statistic, p = p.value, ci_low = conf.low, ci_high = conf.high,
                significant) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

write_excel_csv2(table_s1b, "results/tables/Table_S1b_weather_coefficients_long.csv")
write_excel_csv2(fit_tbl, "results/tables/Table_S1c_weather_model_fit.csv")

# Wide format
table_s1b_wide <- table_s1b %>%
  mutate(cell = sprintf("%.1f (%.1f)%s", beta, se,
                        if_else(significant == "Yes", "*", ""))) %>%
  dplyr::select(interval_min, covariate, cell) %>%
  pivot_wider(names_from = covariate, values_from = cell) %>%
  arrange(interval_min)

write_excel_csv2(table_s1b_wide, "results/tables/Table_S1b_weather_coefficients_wide.csv")
print(table_s1b_wide)
cat("\n=== Done: weather tables ===\n")