# Runs every result of the manuscript from the saved source maps. From a Terminal, in this folder:
#   Rscript run_all.R
# About 10-15 minutes. Any failed step stops the run and names the step. Input files are described in ../README.md.
# It does not repeat the source localization; see ../localization/ for that.
#
#   R/00_prepare_inputs.R   workbook + source maps -> data/ (deidentified)
#   R/01_distances.R        source-map peak to RNS leads by programming mode, per focus and year
#   R/02_models.R           analysis set, covariate models (Supplementary Table 1), models drawn in Figure 5
#   R/03_outcome_models.R   main analysis: 5-year visit, all years, time-varying, sensitivity analyses
#   R/04_primary_model.R    analyses in device-active visits (Supplementary Table 3)
#   R/05_figures.R          Figures 1-5, Supplementary Figures 3 and 9
#   R/06_tables.R           Tables 1-2 and Supplementary Tables 1-4
#   method_stages/          component weights rebuilt from the recordings, Supplementary Figures 1, 2 and 4-7
#   R/07_all_maps_figure.R  Supplementary Figure 8 (threeBrain views; skipped if the views have not been made)
f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(f)) setwd(dirname(normalizePath(sub("^--file=", "", f[1]))))
stopifnot(file.exists(file.path("R", "config.R")))
source(file.path("R", "packages.R"))
# results are written to a temporary folder and copied into output/ at the end, once every step has worked
tmp <- tempfile("rns_analysis_"); dir.create(tmp); Sys.setenv(RNS_OUTPUT_DIR = tmp, RNS_METHOD_FIG_DIR = file.path(tmp, "method_stages"))
source(file.path("R", "config.R"))
step <- function(script, ..., quiet = FALSE) {
  cat("\n==========", script, paste(..., collapse = " "), "==========\n")
  e <- new.env(); args <- list(...); for (k in names(args)) assign(k, args[[k]], envir = e)
  run <- function() sys.source(file.path("R", script), envir = e)
  tryCatch(if (quiet) invisible(capture.output(run())) else run(), error = function(x) stop("STOPPED in ", script, ": ", conditionMessage(x), call. = FALSE))
  invisible(e)
}
t0 <- Sys.time()
step("00_prepare_inputs.R")
for (def in FOCUS_DEFINITIONS) step("01_distances.R", FOCUS_DEFINITION = def, quiet = TRUE)
step("02_models.R", quiet = TRUE)
step("03_outcome_models.R")
step("04_primary_model.R")
step("05_figures.R")
step("06_tables.R")
sub_run <- function(dir, ..., what) {
  cat(" ", what, "\n"); old <- setwd(dir); on.exit(setwd(old))
  if (system2(file.path(R.home("bin"), "Rscript"), c(...)) != 0) stop("STOPPED in ", dir, ": ", what, call. = FALSE)
}
cat("\n========== method_stages ==========\n")
RAVE_DATA <- Sys.getenv("RNS_RAVE_DATA", file.path(Sys.getenv("RNS_RAVE_ROOT", file.path(INPUT_DIR, "rave_data")), "data_dir", "RNS_Study")); MP <- maps_setup(".")
if (dir.exists(RAVE_DATA)) {
  # one table per localized seizure in method_stages/checks/components/; existing tables are kept
  for (p in MP$patients) for (z in basename(list.dirs(MP$dir(p), recursive = FALSE)))
    if (length(list.files(file.path(MP$dir(p), z, "FULL_VOLUME"), pattern = "source_localization\\.rds$")) &&
        !file.exists(file.path("method_stages", "checks", "components", paste0("cmp_", p, "_", z, ".csv"))))
      tryCatch(sub_run("method_stages", "checks/weight_inputs.R", p, z, "checks/components", what = paste("component weights rebuilt from the recording,", p, z)),
               error = function(e) cat("  SKIPPED", p, z, "- the recording could not be read:", conditionMessage(e), "\n"))
  sub_run("method_stages", "R/01_extract_traces.R", what = "component time courses of the two example seizures")
} else cat("  Recordings not found: the saved component tables and time courses are used\n")
sub_run("method_stages", "checks/low_frequency_components.R", what = "low-frequency components")
sub_run("method_stages", "run_all.R", what = "Supplementary Figures 1, 2 and 4-7")
if (length(list.files(VIEWS_DIR, "_right\\.png$"))) step("07_all_maps_figure.R") else cat("Supplementary Figure 8 skipped: no views in", VIEWS_DIR, "\n")
put <- function(from, to) {
  fs <- list.files(from, recursive = TRUE); for (d in unique(dirname(file.path(to, fs)))) dir.create(d, showWarnings = FALSE, recursive = TRUE)
  for (f in fs) { ok <- FALSE; for (k in 1:5) { ok <- suppressWarnings(file.copy(file.path(from, f), file.path(to, f), overwrite = TRUE)); if (ok) break; Sys.sleep(2) }
    if (!ok) stop("Could not write ", file.path(to, f), ". Close the file if it is open, and run again. The results are in ", tmp, call. = FALSE) }
}
put(file.path(tmp, "method_stages"), file.path("method_stages", "output")); unlink(file.path(tmp, "method_stages"), recursive = TRUE)
put(tmp, "output")
cat("\nResults are in", normalizePath("output"), "\n")
cat(sprintf("FINISHED: every step ran (%.0f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
