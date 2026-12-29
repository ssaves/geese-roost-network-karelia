# ============================================================
# 00_setup.R - common parameters, functions, packages
# source("R/00_setup.R") in each script
# ============================================================

# --- Packages ---
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(tibble)
  library(stringr); library(geosphere); library(igraph)
  library(vegan); library(cluster); library(mclust)
  library(broom); library(car)
  library(sf); library(spdep); library(units)
})

setwd("/***/new_project")

# --- Directories ---
dir.create("results/tables",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/gis",     recursive = TRUE, showWarnings = FALSE)

# --- Model parameters (baseline) ---
SIGMA       <- 15     # deg - angular spread (formula 5)
TAU_LAD     <- 20     # deg - transition zone width (formula 7)
LAD_MIN     <- 180    # deg - start of Ladoga core sector
LAD_MAX     <- 300    # deg - end of Ladoga core sector
CUTOFF      <- 0.05   # weight cutoff threshold (formula 6)
R0          <- 5      # km - scale for loc observations (formula 9)
LOC_TOP_N   <- 3      # k_loc - number of nearest sites (formula 9)

# --- Helpers ---
fix_num <- function(x) {
  x <- as.character(x)
  x <- gsub("\\s+", "", x)
  x <- gsub(",", ".", x)
  suppressWarnings(as.numeric(x))
}

read_obs <- function(path = "data/azimuth-number.csv") {
  d <- read.csv2(path, header = TRUE, dec = ",",
                 stringsAsFactors = FALSE, na.strings = c("NA", ""),
                 check.names = FALSE)
  names(d) <- c("day", "loc", "N", "E", "species",
                "time", "time10", "number", "direction", "height")
  d
}

read_locations <- function(path = "data/locations.csv") {
  d <- read.csv2(path,
                 header = TRUE, dec = ",",
                 stringsAsFactors = FALSE,
                 na.strings = c("NA", ""),
                 check.names = FALSE,
                 fileEncoding = "UTF-8-BOM")

  names(d) <- c("kod", "name", "namerus", "N", "E",
                "area", "distance", "azimuth")

  d %>%
    mutate(
      kod      = as.integer(kod),
      N        = fix_num(N),
      E        = fix_num(E),
      area     = fix_num(area),
      distance = fix_num(distance)
    )
}

make_map_code_to_name <- function(path = "data/real_raw.csv") {
  d <- read.csv2(path, header = TRUE, dec = ",",
                 stringsAsFactors = FALSE, na.strings = c("NA", ""),
                 check.names = FALSE)
  setNames(d$name, d$loccode)
}

# --- Function: single attribution (formulas 3-9) ---
attribute_once <- function(obs, loc, bearing_mat, dist_mat,
                            idx_dir, idx_loc_fit,
                            SIGMA, TAU_LAD, LAD_MIN, LAD_MAX,
                            CUTOFF, R0, LOC_TOP_N) {
  d <- obs$direction_num[idx_dir]

  # (7) probability of leaving for Ladoga
  w_lad <- pmin(
    pmax(0, (d - (LAD_MIN - TAU_LAD)) / TAU_LAD), 1,
    pmax(0, ((LAD_MAX + TAU_LAD) - d) / TAU_LAD)
  )

  # (4)-(5)
  D <- ((d - bearing_mat[idx_dir, ] + 180) %% 360) - 180
  W_raw <- exp(-(D^2) / (2 * SIGMA^2))

  # (6)
  W_cut <- W_raw
  W_cut[W_cut < CUTOFF] <- 0
  rs <- rowSums(W_cut, na.rm = TRUE)

  # unassigned
  unassigned_vec <- numeric(nrow(obs))
  undirected <- which(rs == 0 & w_lad < 1)
  if (length(undirected) > 0) {
    unassigned_vec[idx_dir[undirected]] <-
      obs$number[idx_dir][undirected] * (1 - w_lad[undirected])
    W_cut[undirected, ] <- 0
    rs[undirected] <- 1
  }

  W_dir <- W_cut / rs
  W_dir[is.na(W_dir)] <- 0
  W_dir <- sweep(W_dir, 1, 1 - w_lad, "*")

  # (9) loc observations
  n_loc <- nrow(loc)
  W_loc <- matrix(0, nrow = length(idx_loc_fit), ncol = n_loc)
  if (length(idx_loc_fit) > 0) {
    for (k in seq_along(idx_loc_fit)) {
      i <- idx_loc_fit[k]
      dvec <- dist_mat[i, ]
      o <- order(dvec)
      sel <- o[seq_len(min(LOC_TOP_N, length(o)))]
      w <- exp(-dvec[sel] / R0)
      W_loc[k, sel] <- w
    }
    rs_loc <- rowSums(W_loc, na.rm = TRUE); rs_loc[rs_loc == 0] <- 1
    W_loc <- W_loc / rs_loc
  }

  W_all <- matrix(0, nrow = nrow(obs), ncol = n_loc)
  W_all[idx_dir, ] <- W_dir
  if (length(idx_loc_fit) > 0) W_all[idx_loc_fit, ] <- W_loc

  lad_vec <- numeric(nrow(obs))
  lad_vec[idx_dir] <- w_lad

  M_full <- cbind(W_all * obs$number,
                  loc35 = lad_vec * obs$number,
                  unassigned = unassigned_vec)
  colnames(M_full)[1:n_loc] <- loc$name
  M_full
}

# --- Function: network metrics ---
network_metrics <- function(usage, key = c("loc14","loc20","loc21","loc24"),
                             thr = 0.25) {
  used <- usage > 0
  co <- used %*% t(used); nu <- rowSums(used)
  j <- co / (outer(nu, nu, "+") - co); j[is.na(j)] <- 0; diag(j) <- 0

  g <- graph_from_adjacency_matrix(j, mode = "undirected",
                                    weighted = TRUE, diag = FALSE)
  g <- delete_edges(g, E(g)[weight < thr])
  g <- delete_vertices(g, degree(g) == 0)

  if (ecount(g) < 3) {
    return(list(Q = NA, n_modules = NA, key_stable = NA,
                n_edges = ecount(g), sizes = NA, g = g))
  }

  comm <- cluster_louvain(g, weights = E(g)$weight)
  mod_of <- setNames(as.integer(membership(comm)), names(membership(comm)))
  ks <- intersect(key, names(mod_of))
  key_stable <- length(ks) >= 2 && length(unique(mod_of[ks])) == 1

  list(
    Q = round(modularity(comm), 3),
    n_modules = length(unique(mod_of)),
    key_stable = key_stable,
    n_edges = ecount(g),
    sizes = paste(sort(sizes(comm), decreasing = TRUE), collapse = "+"),
    g = g, comm = comm, mod_of = mod_of
  )
}