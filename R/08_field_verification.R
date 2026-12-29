# ============================================================
# 08_field_verification.R - Table S5 (species), verification
# ============================================================
source("R/00_setup.R")

raw <- read_csv2("data/real_raw.csv", col_types = cols(.default = "c")) %>%
  mutate(quantity = fix_num(quantity), azimuth = str_trim(azimuth),
         is_local = azimuth == "loc",
         species = str_replace(species, "^Brantha", "Branta"))

# --- Table S5: species composition ---
species_by_station <- raw %>%
  filter(!is.na(quantity), quantity > 0,
         str_detect(species, "Anser|Branta")) %>%
  group_by(name, species) %>%
  summarise(birds = sum(quantity), .groups = "drop") %>%
  pivot_wider(names_from = species, values_from = birds, values_fill = 0) %>%
  arrange(name)

write_csv2(species_by_station, "results/tables/Table_S5_species_composition.csv")

# --- Field verification table ---
loc_evidence <- raw %>% filter(is_local) %>%
  group_by(name) %>%
  summarise(n_local_records = n(), n_local_birds = sum(quantity, na.rm = TRUE),
            n_local_nights = n_distinct(date), .groups = "drop")

modelled_bn <- read_csv2("results/tables/modelled_bird_nights_main.csv")
summary_tbl <- read_csv2("results/tables/sites_summary.csv")

verification <- summary_tbl %>%
  dplyr::select(name, module, cl_use, modelled_bird_nights) %>%
  left_join(loc_evidence, by = "name") %>%
  mutate(across(c(n_local_records, n_local_birds, n_local_nights), ~ replace_na(.x, 0)),
         field_confirmed = n_local_records > 0) %>%
  arrange(desc(field_confirmed), desc(modelled_bird_nights))

write_csv2(verification, "results/tables/field_verification.csv")
cat("\n=== Done: field verification ===\n")