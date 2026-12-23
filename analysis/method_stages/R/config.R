# Settings for the supplemental method-stage figures.
# Run from this folder (analysis/method_stages): source("run_all.R")
source(file.path("..", "R", "maps.R")); MAPS <- maps_setup("..")                             # saved runs (read only)
PIPELINE_R  <- file.path("..", "..", "localization", "ICA_Pipeline.R")                          # band-power code used for the checks
INPUT_DIR   <- Sys.getenv("RNS_INPUT_DIR", file.path("..", "..", "input"))
RAVE_DATA   <- Sys.getenv("RNS_RAVE_DATA", file.path(Sys.getenv("RNS_RAVE_ROOT", file.path(INPUT_DIR, "rave_data")), "data_dir", "RNS_Study"))    # recordings (read only)
EXAMPLES    <- list(c("PTRNS04", "sz1"), c("PTRNS15", "sz1"))   # first seizures of the two Figure 2 patients
DATA_DIR    <- "data"
OUT_DIR     <- Sys.getenv("RNS_METHOD_FIG_DIR", "output")
for (d in c(DATA_DIR, OUT_DIR, file.path("checks", "components"))) dir.create(d, showWarnings = FALSE, recursive = TRUE)

saved_file <- function(p, z, suffix) {
  f <- list.files(file.path(MAPS$dir(p), z, "FULL_VOLUME"), pattern = paste0("VOLUME_", suffix, "$"), full.names = TRUE)
  if (length(f) == 1) f else stop("expected one ", suffix, " for ", p, " ", z, ", found ", length(f))
}
