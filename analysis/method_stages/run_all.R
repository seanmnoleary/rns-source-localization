# Supplementary Figures 1, 2 and 4-7. Uses data/traces_*.rds if they exist; the first script rebuilds them and needs the RAVE recordings.
source(file.path("R", "config.R"))
tr <- vapply(EXAMPLES, function(q) file.path(DATA_DIR, paste0("traces_", q[1], "_", q[2], ".rds")), "")
if (!all(file.exists(tr))) source(file.path("R", "01_extract_traces.R"))
source(file.path("R", "02_figures.R"))
