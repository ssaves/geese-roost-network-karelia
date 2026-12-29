# ============================================================
# 10_table_S1d_S1e.R
# Table S1d - Summary of raw field observations per site
# Table S1e - Summary by species (optional)
# ============================================================
source("R/00_setup.R")

# --- 1. Read and clean raw data ---
raw <- read_csv2("data/real_raw.csv", col_types = cols(.default = "c")) %>%
  mutate(
    date     = as.Date(date, format = "%d.%m.%Y"),
    quantity = fix_num(quantity),
    height   = fix_num(height),
    azimuth  = str_trim(azimuth),
    species  = str_replace(species, "^Brantha", "Branta"),
    is_local = azimuth == "loc",
    is_bird  = str_detect(species, "Anser|Branta")
  )

# Exclude non-bird records (e.g., shooting activity) and NA
raw_birds <- raw %>%
  filter(!is.na(quantity), quantity > 0, is_bird)

cat("\n=== Raw data ===\n")
cat("Records total:        ", nrow(raw), "\n")
cat("Records (birds only): ", nrow(raw_birds), "\n")
cat("Records excluded:     ", nrow(raw) - nrow(raw_birds), "\n")
cat("Total birds:          ", sum(raw_birds$quantity, na.rm = TRUE), "\n")
cat("Unique sites:         ", n_distinct(raw_birds$name), "\n")
cat("Unique dates:         ", n_distinct(raw_birds$date), "\n")
cat("Period:               ", format(min(raw_birds$date)),
    "-", format(max(raw_birds$date)), "\n")
cat("Species:              ",
    paste(sort(unique(raw_birds$species)), collapse = ", "), "\n")

# --- 2. Aggregate per site ---
obs_by_site <- raw_birds %>%
  group_by(name) %>%
  summarise(
    records_total   = n(),
    nights_total    = n_distinct(date),
    first_date      = min(date),
    last_date       = max(date),
    birds_total     = sum(quantity, na.rm = TRUE),
    birds_mean      = round(mean(quantity, na.rm = TRUE), 1),
    birds_max       = max(quantity, na.rm = TRUE),
    species_count   = n_distinct(species),
    species_list    = paste(sort(unique(species)), collapse = "; "),
    local_records   = sum(is_local, na.rm = TRUE),
    local_birds     = sum(quantity[is_local], na.rm = TRUE),
    transit_records = sum(!is_local, na.rm = TRUE),
    transit_birds   = sum(quantity[!is_local], na.rm = TRUE),
    median_height   = if (any(!is_local)) {
      round(median(height[!is_local], na.rm = TRUE), 0)
    } else NA_real_,
    .groups = "drop"
  ) %>%
  arrange(desc(birds_total))

# --- 3. Merge with locations (coords, area, distance, namerus) ---
loc_ref <- read_locations() %>%
  dplyr::select(kod, name, namerus, N, E, area, distance) %>%
  mutate(across(c(N, E, area, distance), fix_num))

obs_full <- obs_by_site %>%
  left_join(loc_ref, by = "name") %>%
  mutate(
    # Append " (sector)" to Lake Ladoga entry (namerus value comes from CSV)
    namerus = if_else(name == "loc35" & !is.na(namerus),
                      paste0(namerus, " (sector)"),
                      namerus)
  ) %>%
  dplyr::select(
    name, namerus,
    N, E, area, distance,
    records_total, nights_total, first_date, last_date,
    birds_total, birds_mean, birds_max,
    species_count, species_list,
    local_records, local_birds, transit_records, transit_birds,
    median_height
  )

# --- 4. Split: roost sites (loc1-loc34) vs Ladoga sector (loc35) ---
roost_sites   <- obs_full %>% filter(name != "loc35")
ladoga_sector <- obs_full %>% filter(name == "loc35")

# --- 5. Totals row ---
total_row <- obs_full %>%
  summarise(
    name            = "TOTAL",
    namerus         = NA_character_,
    N = NA_real_, E = NA_real_,
    area = NA_real_, distance = NA_real_,
    records_total   = sum(records_total),
    nights_total    = sum(nights_total),
    first_date      = min(first_date, na.rm = TRUE),
    last_date       = max(last_date, na.rm = TRUE),
    birds_total     = sum(birds_total),
    birds_mean      = NA_real_,
    birds_max       = NA_real_,
    species_count   = n_distinct(raw_birds$species),
    species_list    = NA_character_,
    local_records   = sum(local_records),
    local_birds     = sum(local_birds),
    transit_records = sum(transit_records),
    transit_birds   = sum(transit_birds),
    median_height   = NA_real_
  )

# --- 6. Assemble and export ---
table_s1d <- bind_rows(roost_sites, ladoga_sector, total_row)

write_excel_csv2(table_s1d, "results/tables/Table_S1d_field_observations.csv")

cat("\n=== Table S1d ready ===\n")
print(table_s1d, n = 40)

# --- 7. Optional: summary by species ---
species_summary <- raw_birds %>%
  group_by(species) %>%
  summarise(
    records = n(),
    birds   = sum(quantity, na.rm = TRUE),
    sites   = n_distinct(name),
    .groups = "drop"
  ) %>%
  mutate(share_pct = round(100 * birds / sum(birds), 1)) %>%
  arrange(desc(birds))

write_csv2(species_summary,
           "results/tables/Table_S1e_field_observations_by_species.csv")

cat("\n=== Table S1e ready (by species) ===\n")
print(species_summary)