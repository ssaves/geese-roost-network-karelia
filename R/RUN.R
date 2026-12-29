# Open new_project/ in RStudio, then run sequentially:

source("R/00_setup.R")            # parameters
source("R/01_attribution_main.R")  # main matrix (~0.2 sec)
source("R/02_network_analysis.R")  # Q, Mantel, ANOSIM, LISA (~3-5 sec)
source("R/03_sensitivity.R")       # 324 combinations (~0.2 min)
source("R/04_validation_holdout.R") # Table S7a (~0.2 sec)
source("R/05_validation_LOO.R")    # Table S7b (~1 sec)
source("R/06_weather_tables.R")    # Table S1b, S1c (~0.1 sec)
source("R/07_regression_tables.R") # Table S2, S3 (~0.1 sec)
source("R/08_field_verification.R") # Table S5 (~0.1 sec)
source("R/09_gis_export.R")        # GeoPackage for Fig. 7-9 (~1 sec)
source("R/10_table_S1d_S1e.R")     # Table S1d, S1e (~0.1 sec)