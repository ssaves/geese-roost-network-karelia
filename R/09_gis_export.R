# ============================================================
# 09_gis_export.R - GeoPackage for Fig. 7-9
# ============================================================
source("R/00_setup.R")
library(sf); library(igraph)

# --- 1. Data ---
summary_tbl <- read_csv2("results/tables/sites_summary.csv")
usage <- read_csv2("results/tables/usage_matrix_main.csv") %>%
  column_to_rownames("station") %>% as.matrix()

# --- 2. Sites layers ---
sites_sf <- summary_tbl %>%
  dplyr::select(name, module, cl_use, Ii, p_moran, lisa,
         modelled_bird_nights, area, N_lat, E_lon) %>%
  st_as_sf(coords = c("E_lon", "N_lat"), crs = 4326)

# --- 3. Network edges ---
used <- usage > 0
co <- used %*% t(used); nu <- rowSums(used)
j <- co / (outer(nu, nu, "+") - co); j[is.na(j)] <- 0; diag(j) <- 0

# Convert factor columns to character before filtering
edges <- as.data.frame(as.table(j)) %>%
  mutate(from   = as.character(Var1),
         to     = as.character(Var2),
         weight = as.numeric(Freq)) %>%
  dplyr::select(from, to, weight) %>%
  filter(from < to, weight >= 0.25) %>%
  mutate(edge_type = if_else(
    summary_tbl$module[match(from, summary_tbl$name)] ==
    summary_tbl$module[match(to, summary_tbl$name)],
    "intra", "inter"))

cat("Edges:", nrow(edges), "| intra:", sum(edges$edge_type == "intra"),
    "| inter:", sum(edges$edge_type == "inter"), "\n")

coords <- summary_tbl %>%
  dplyr::select(name, E_lon, N_lat) %>%
  column_to_rownames("name") %>%
  as.matrix()

edges_sf <- edges %>%
  rowwise() %>%
  mutate(geometry = st_sfc(st_linestring(rbind(
    coords[from, ], coords[to, ]
  )), crs = 4326)) %>%
  st_as_sf() %>%
  dplyr::select(from, to, weight, edge_type)

# --- 4. Hotspots ---
hotspots <- sites_sf %>% filter(lisa != "NS")

# --- 5. Buffer 30 km ---
buffer <- sites_sf %>% st_union() %>% st_centroid() %>%
  st_buffer(dist = units::set_units(30000, "m")) %>%
  st_sf(radius_km = 30, geometry = .)

# --- 6. Export ---
gpkg_path <- "results/gis/geese_roosts.gpkg"
if (file.exists(gpkg_path)) file.remove(gpkg_path)

st_write(sites_sf,  gpkg_path, layer = "roost_sites", delete_datasource = TRUE)
st_write(edges_sf,  gpkg_path, layer = "network_edges", append = TRUE)
st_write(hotspots,  gpkg_path, layer = "hotspots", append = TRUE)
st_write(buffer,    gpkg_path, layer = "buffer_30km", append = TRUE)

cat("\n=== Done: GIS ===\n")
cat("GeoPackage:", gpkg_path, "\n")
cat("Layers: roost_sites, network_edges, hotspots, buffer_30km\n")