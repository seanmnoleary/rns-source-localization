# ==============================================================================
# ICA_Patient_Analysis.R
# Batch driver: ICA -> sLORETA volume source localization for every
# subject x seizure in the patient CSV. Saves NIfTI source volumes per seizure
# and the consensus across seizures per subject.
#
# Usage (from the folder that contains ICA_Pipeline.R and mne_seeg_pipeline_volume.py):
#   Rscript ICA_Patient_Analysis.R
# or open in RStudio and Source.
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. CONFIG  (edit this block)
# ------------------------------------------------------------------------------
# Paths come from environment variables (see ../input/README.md); the defaults are folders inside this repository.
.input          <- Sys.getenv("RNS_INPUT_DIR", file.path("..", "input"))
rave_root       <- Sys.getenv("RNS_RAVE_ROOT", file.path(.input, "rave_data"))           # contains data_dir/ and raw_dir/
csv_path        <- Sys.getenv("RNS_PATIENT_CSV", file.path(.input, "patient_runs.csv"))
out_base        <- Sys.getenv("RNS_SOURCE_MAPS_DIR", file.path(.input, "source_localization"))
python_path     <- if (nzchar(Sys.getenv("RNS_PYTHON"))) Sys.getenv("RNS_PYTHON") else NULL   # NULL = reticulate default
# FreeSurfer is only needed to build BEM surfaces for subjects that do not have
# them yet (auto_watershed). Give the folder that contains bin/mri_watershed OR
# its parent: the macOS installer puts each release in its own subfolder
# (/Applications/freesurfer/7.4.1), and the newest one found is used.
freesurfer_home <- Sys.getenv("FREESURFER_HOME", "/Applications/freesurfer")
script_dir      <- NULL            # folder with the pipeline files; NULL = auto-detect

# MNE cache (-src/-fwd/-inv .fif), several GB. It can be deleted; it is rebuilt when needed.
cache_base      <- Sys.getenv("RNS_CACHE_DIR", file.path(.input, "cache_volume"))

cfg <- list(
  # --- forward model --------------------------------------------------------
  # "openmeeg": 3-layer BEM with the potential evaluated at the contacts
  #             (OpenMEEG internal potentials, as in Medina Villalon et al. 2024).
  #             Needs the openmeeg Python package and the watershed BEM surfaces.
  #             ~2 min per channel set on a 4 mm grid, ~8 min at 3 mm, ~30 min at
  #             2 mm (ico 3).
  # "infinite": analytic homogeneous medium (fast, no BEM needed); fallback.
  forward_kind   = "openmeeg",
  openmeeg_ico   = 3,           # BEM mesh density: 3 (~1900 vertices, Brainstorm default) or 4
  # Watershed outer surfaces can intersect the inner skull (implanted hardware in
  # the T1). "auto" uses the three watershed surfaces when they nest and otherwise
  # builds the outer skull / scalp by inflating the inner skull by 6 / 12 mm. If
  # the inner skull is unusable, the run falls back to openmeeg_fallback. The model
  # used is logged and stored per run (forward_kind / openmeeg_layers).
  openmeeg_layers   = "auto",    # "auto" | "inflated" | 3
  openmeeg_fallback = "infinite",
  vol_pos_mm     = 3.0,         # grid spacing; sensor coverage, not the grid, limits resolution
  mindist_mm     = 2.0,         # keep dipoles off the inner-skull surface
  coverage_mode  = "distance",  # "distance" (to nearest contact) or "sensitivity" (lead-field norm)
  coverage_mm    = 25,          # sources farther than this from every contact are "uncovered"
  restrict_to_coverage = FALSE, # seizure peak / top set from the whole map; TRUE would limit them to covered sources

  # --- noise model and regularization --------------------------------------
  # The noise covariance is estimated from the pre-ictal baseline and used for whitening.
  # lambda_method:
  #   "data_discrepancy" : discrepancy principle on the measured onset-window
  #                        data (whitened by the baseline); ONE lambda2 per
  #                        seizure, applied to every retained IC.
  #   "fixed"            : lambda2 = 1/snr^2 (MNE / Brainstorm default, snr = 3).
  noise_cov_kind = "baseline",  # "baseline" | "identity" | "empirical"
  cov_method     = "ledoit_wolf", # "ledoit_wolf" | "oas" (no extra packages) | "shrunk" (needs scikit-learn) | "empirical"
  lambda_method  = "data_discrepancy", # "data_discrepancy" | "fixed" (1/snr^2)
  # --- inverse estimator ----------------------------------------------------
  # NULL uses MNE's own sLORETA. "sLORETA_block" is Pascual-Marqui's form: the 3x3
  # resolution block is inverted, which is exact for a noise-free point source.
  # also_estimators are computed in the same call on the same gain, covariance and
  # lambda2, so the maps differ only by estimator.
  inverse_method  = "sLORETA_block",
  also_estimators = c("sLORETA_trace", "dipole_scan", "MNE"),

  snr            = 3.0,         # only used by lambda_method = "fixed" (and as fallback)

  # --- windows (seconds relative to seizure onset) --------------------------
  #   onset window     = CSV time_window (or time_window_override): what is LOCALIZED
  #   screening window = onset window + screen_post_sec after its end: where each
  #                      component's ictal gain vs baseline is measured (-2..2 -> -2..12)
  #   baseline         = baseline_duration s ending where the onset window starts
  #                      (required: gains and noise covariance come from it)
  #   ICA window       = union of the three (or ica_window), e.g. -12..12
  time_window_override = NULL,
  screen_post_sec      = 10,
  screen_window        = NULL,
  baseline_duration    = 10,
  baseline_window      = NULL,
  ica_window           = NULL,

  # --- components: ictal excess-power weighting ------------------------------
  # Every non-artifact IC is weighted by its ictal excess power in the onset
  # window, rms^2 x (1 - 10^(-gain/10)), gain = max(fast-band, broadband)
  # screening-vs-baseline gain (doubled for network leaders with ic_weight =
  # "h2_leader_boost", below). The seizure map is the root-sum-square of the
  # per-IC sLORETA maps. A seizure with no non-artifact IC at or above
  # min_ictal_gain_db is reported as NO_ICTAL_CHANGE and excluded.
  min_ictal_gain_db      = 3,     # 3 dB = power doubled
  artifact_topo_conc_max = 0.5,   # single-contact artifact: one contact holds > 50% of |loading|
  artifact_line_frac_max = 0.5,   # line-noise artifact
  fast_band            = c(13, 140),
  line_freq            = 60,
  # ICA is variance-driven, so without a high-pass the leading components are
  # drift. The floor keeps enough components for the number of contacts.
  ica_highpass_hz      = 1,       # 1 Hz high-pass before ICA only (0 disables)
  min_ncomp_frac       = 0.1,     # floor: at least 10% of the contacts
  pca_var              = 0.99,
  max_ncomp            = NULL,

  # --- thresholding ----------------------------------------------------------
  p_source_top   = 0.01,

  # --- caching ---------------------------------------------------------------
  cache_forward  = TRUE,
  cache_inverse  = FALSE,       # the baseline covariance makes the inverse seizure-specific

  # --- outputs ---------------------------------------------------------------
  t1_resolution        = TRUE,
  save_plots           = TRUE,
  run_no_resect        = TRUE,
  min_electrodes       = 8,
  consensus_method     = "geometric",
  save_per_seizure_volumes = FALSE,
  consensus_frac       = 0.75,
  auto_watershed       = TRUE,
  overwrite_watershed = TRUE,
  skip_existing        = FALSE,
  n_jobs               = 1,
  mask_space           = "scanner"
)

# ------------------------------------------------------------------------------
# 1b. Values used in the study; they replace those in cfg above.
# ------------------------------------------------------------------------------
CFG <- list(
  consensus_method = "min",              # voxel-wise minimum across seizures
  lambda_method    = "fixed",            # lambda2 = 1/snr^2
  snr              = 3.0,                # lambda2 = 1/9, MNE's default
  coverage_mm      = 30,                 # mm to the nearest contact
  ic_weight        = "h2_leader_boost",  # excess power, doubled for directed-h2 network leaders
  h2_leader_k      = 8,                  # components entering the h2 graph, by ictal excess power
  h2_segment       = "ica",              # h2 estimated on the full +/-12 s ICA window (~23 windows)
  h2_report        = TRUE                # record the leader graph in features; changes no weight
)

cfg <- utils::modifyList(cfg, CFG)

# ------------------------------------------------------------------------------
# 2. Environment
# ------------------------------------------------------------------------------
suppressPackageStartupMessages({ library(reticulate); library(raveio) })
`%||%` <- function(a, b) if (is.null(a)) b else a
if (!is.null(python_path)) reticulate::use_python(python_path, required = TRUE)
if (is.null(script_dir)) {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grepl("^--file=", args)])
  script_dir <- if (length(f) > 0) dirname(normalizePath(f[1])) else {
    p <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
    if (nzchar(p)) dirname(normalizePath(p)) else getwd()
  }
}
source(file.path(script_dir, "ICA_Pipeline.R"))
reticulate::source_python(file.path(script_dir, "mne_seeg_pipeline_volume.py"))
check_python_bridge()

# FreeSurfer is located and exported on the PYTHON side: MNE launches
# mri_watershed with Python's own copy of the environment, which a Sys.setenv()
# in R does not reach once Python is running.
fs_env <- configure_freesurfer(freesurfer_home)
if (isTRUE(fs_env$ok)) {
  cfg$freesurfer_home <- fs_env$freesurfer_home
  Sys.setenv(FREESURFER_HOME = fs_env$freesurfer_home,
             PATH = paste(fs_env$bin_dir, Sys.getenv("PATH"), sep = ":"))
}
logp("[ENV] %s", fs_env$message)

if (identical(cfg$forward_kind, "openmeeg") && !reticulate::py_module_available("openmeeg")) {
  stop("forward_kind = 'openmeeg' needs the OpenMEEG Python package in ", python_path %||% "the reticulate Python",
       ":\n    ", python_path %||% "python", " -m pip install openmeeg\n",
       "or set cfg$forward_kind <- 'infinite'.")
}

configure_rave_paths(rave_root, persist = FALSE)
raw_base <- file.path(rave_root, "raw_dir")
if (is.null(cache_base) || !nzchar(cache_base)) cache_base <- file.path(out_base, "cache_volume")
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_base, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 3. Runs
# ------------------------------------------------------------------------------
patient_runs <- prepare_patient_runs(csv_path, cfg)
logp("[BATCH] %d runs | subjects: %s | forward=%s | grid=%.1f mm | out=%s",
     nrow(patient_runs), paste(unique(patient_runs$subject_code), collapse = ","), cfg$forward_kind, cfg$vol_pos_mm, out_base)
write.csv(patient_runs, file.path(out_base, "batch_runs_planned.csv"), row.names = FALSE)

# BEM preflight: say up front which subjects still need watershed surfaces and
# whether they can be built, instead of discovering it one seizure at a time.
need_bem <- subjects_missing_bem(patient_runs, raw_base)
if (length(need_bem) > 0) {
  if (isTRUE(cfg$auto_watershed) && isTRUE(fs_env$ok)) {
    logp("[BATCH] no BEM surfaces yet for %s: building them with mri_watershed (1-2 min each)", paste(need_bem, collapse = ","))
  } else {
    logp("[BATCH] WARNING: no BEM surfaces for %s and %s. %s", paste(need_bem, collapse = ","),
         if (isTRUE(fs_env$ok)) "auto_watershed = FALSE" else "FreeSurfer was not found",
         if (identical(cfg$forward_kind, "openmeeg")) "Their rows will be reported as ERROR; build the surfaces with ./build_bem_surfaces.sh <subject>."
         else "Their source grid will be bounded by a sphere instead of the inner skull.")
  }
}

# ------------------------------------------------------------------------------
# 4. Batch loop (summary rewritten after every row so progress is never lost)
# ------------------------------------------------------------------------------
summary_file <- file.path(out_base, "batch_summary_VOLUME.csv")
summary_list <- vector("list", nrow(patient_runs))
for (i in seq_len(nrow(patient_runs))) {
  summary_list[[i]] <- run_one_row(patient_runs[i, , drop = FALSE], raw_base, out_base, cache_base, cfg)
  write.csv(do.call(rbind, summary_list[seq_len(i)]), summary_file, row.names = FALSE)
}
summary_df <- do.call(rbind, summary_list)
print(summary_df[, c("subject_code", "condition", "n_used", "ncomp", "max_ictal_gain_db", "n_ictal", "n_retained",
                     "lambda2", "top_in_coverage", "status")])
excl <- summary_df[!grepl("^OK", summary_df$status), , drop = FALSE]
if (nrow(excl) > 0) {
  logp("[BATCH] %d seizure(s) not localized:", nrow(excl))
  for (k in seq_len(nrow(excl))) logp("    %s %s | %s | %s", excl$subject_code[k], excl$condition[k], excl$status[k], excl$message[k])
}

# ------------------------------------------------------------------------------
# 5. Subject-level aggregation across seizures (FULL runs)
# ------------------------------------------------------------------------------
agg_df <- run_subject_aggregation(summary_df, raw_base, out_base, cfg)
if (!is.null(agg_df)) {
  write.csv(agg_df, file.path(out_base, "subject_summary_ALL_SEIZURES_VOLUME.csv"), row.names = FALSE)
  print(agg_df[, c("subject_code", "n_seizures", "consensus_method", "n_consensus_top",
                   "mean_pairwise_spearman", "mean_pairwise_cosine", "mean_pairwise_top_dice")])
}
logp("[BATCH] done. Row summary: %s", summary_file)
