# ------------------------------------------------------------------------------
# shared-module.R
# Glue between the module (settings.yaml / pipeline targets in main.Rmd) and the
# batch library in shared-ica_pipeline.R. The pipeline targets call:
#
#   ica_sl_build_plan()     -> analysis_plan     (windows, run table, config, folders)
#   ica_sl_run_seizures()   -> seizure_results   (one ICA + sLORETA run per seizure)
#   ica_sl_aggregate()      -> subject_consensus (consensus map across seizures)
#   ica_sl_peak_table()     -> peak_table        (peaks, nearest sEEG / RNS contacts)
#
# Each seizure is run by run_one_row() from the batch library, so a run from the
# module gives the same files, in the same folder layout, as ICA_Patient_Analysis.R:
#
#   <output_dir>/<subject>/<condition>/FULL_VOLUME/...      one folder per seizure
#   <output_dir>/<subject>/ALL_SEIZURES_VOLUME/...          consensus across seizures
#   <output_dir>/cache_volume/<subject>/mne/...             forward models (reused)
# ------------------------------------------------------------------------------

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}

ica_sl_blank <- function(x) {
  is.null(x) || !length(x) || all(is.na(x)) || !nzchar(trimws(paste(unlist(x), collapse = "")))
}

ica_sl_path <- function(x) {
  if (ica_sl_blank(x)) return("")
  normalizePath(path.expand(trimws(as.character(x)[[1]])), mustWork = FALSE)
}

# ---- Python half of the pipeline -------------------------------------------------

# mne_seeg_pipeline_volume.py ships in the module's python/ folder. Pipeline targets
# run with the module folder as the working directory; the UI passes
# pipeline$pipeline_path.
ica_sl_python_file <- function(pipeline_path = ".") {
  cands <- unique(c(file.path(pipeline_path, "python", "mne_seeg_pipeline_volume.py"),
                    file.path(getwd(), "python", "mne_seeg_pipeline_volume.py")))
  hit <- cands[file.exists(cands)]
  if (!length(hit)) {
    stop("mne_seeg_pipeline_volume.py was not found in ", paste(dirname(cands), collapse = " or "))
  }
  normalizePath(hit[[1]])
}

# Start Python, load the Python functions and locate FreeSurfer, as
# ICA_Patient_Analysis.R does in its environment section. The Python functions go
# into the global environment, where the batch library looks for them
# (check_python_bridge()). Heavy targets run in a separate R process (callr), so
# this never touches the Python session of the RAVE dashboard itself.
ica_sl_python_init <- function(python_path = "", freesurfer_home = "", forward_kind = "openmeeg",
                               py_file = ica_sl_python_file()) {
  python_raw <- if (ica_sl_blank(python_path)) "" else path.expand(trimws(as.character(python_path)[[1]]))
  python_path <- ica_sl_path(python_path)
  if (nzchar(python_path)) {
    if (!file.exists(python_path)) stop("Python executable not found: ", python_raw)
    if (!reticulate::py_available(initialize = FALSE)) {
      # RAVE sets RETICULATE_PYTHON to its own Python environment, and reticulate
      # gives that variable priority over use_python(): point it at this Python
      Sys.setenv(RETICULATE_PYTHON = python_raw)
      reticulate::use_python(python_raw, required = TRUE)
    }
    current <- reticulate::py_config()$python          # starts Python if needed
    # compare environments (sys.prefix): a venv's python is a link to the base one
    want <- tryCatch(system2(python_raw, c("-I", "-c", shQuote("import sys; print(sys.prefix)")), stdout = TRUE),
                     error = function(e) NA_character_)
    have <- tryCatch(reticulate::import("sys")$prefix, error = function(e) NA_character_)
    same <- if (length(want) == 1 && !is.na(want) && !is.na(have)) {
      normalizePath(want, mustWork = FALSE) == normalizePath(have, mustWork = FALSE)
    } else {
      normalizePath(current, mustWork = FALSE) == python_path
    }
    if (!same) {
      stop("This R process runs Python from ", current, ", not ", python_raw,
           ". Restart R (or RAVE) and run again; Python cannot be switched once started.")
    }
  }
  missing_mods <- Filter(function(m) !reticulate::py_module_available(m), c("numpy", "scipy", "mne", "nibabel"))
  if (length(missing_mods)) {
    py <- reticulate::py_config()$python
    stop("Python ", py, " lacks: ", paste(missing_mods, collapse = ", "),
         ". Install them there (", py, " -m pip install ", paste(missing_mods, collapse = " "),
         ") or enter the Python of your MNE environment.")
  }
  if (!exists("run_seeg_forward_sloreta", envir = globalenv(), inherits = FALSE)) {
    reticulate::source_python(py_file, envir = globalenv())
  }
  check_python_bridge()

  # FreeSurfer is located and exported on the Python side: MNE launches
  # mri_watershed with Python's own copy of the environment.
  fs_env <- tryCatch(
    configure_freesurfer(if (nzchar(ica_sl_path(freesurfer_home))) ica_sl_path(freesurfer_home) else NULL),
    error = function(e) list(ok = FALSE, message = conditionMessage(e))
  )
  if (isTRUE(fs_env$ok)) {
    Sys.setenv(FREESURFER_HOME = fs_env$freesurfer_home,
               PATH = paste(fs_env$bin_dir, Sys.getenv("PATH"), sep = .Platform$path.sep))
  }
  logp("[ENV] Python: %s", reticulate::py_config()$python)
  logp("[ENV] %s", if (is.null(fs_env$message)) "FreeSurfer not checked" else fs_env$message)

  if (identical(forward_kind, "openmeeg") && !reticulate::py_module_available("openmeeg")) {
    stop("forward_kind = 'openmeeg' needs the OpenMEEG Python package in ", reticulate::py_config()$python,
         ":\n    ", reticulate::py_config()$python, " -m pip install openmeeg\n",
         "or choose the infinite-medium forward model.")
  }
  list(
    python = reticulate::py_config()$python,
    freesurfer_ok = isTRUE(fs_env$ok),
    freesurfer_home = if (isTRUE(fs_env$ok)) fs_env$freesurfer_home else NA_character_,
    freesurfer_message = if (is.null(fs_env$message)) "" else as.character(fs_env$message)
  )
}

# Environment report for the UI's "Check environment" button. Runs in a fresh R
# process, so it can start any Python without touching the dashboard's session.
ica_sl_check_environment <- function(python_path = "", freesurfer_home = "", py_file) {
  probe <- function(python_path, freesurfer_home, py_file) {
    out <- list(ok = FALSE, python = NA_character_, packages = list(), freesurfer = NA_character_, error = NULL)
    res <- tryCatch({
      if (nzchar(python_path)) reticulate::use_python(python_path, required = TRUE)
      cfg <- reticulate::py_config()
      out$python <- cfg$python
      for (m in c("numpy", "scipy", "mne", "nibabel", "openmeeg")) {
        out$packages[[m]] <- if (reticulate::py_module_available(m)) {
          v <- tryCatch(reticulate::py_get_attr(reticulate::import(m), "__version__"), error = function(e) "installed")
          as.character(reticulate::py_to_r(v))
        } else "MISSING"
      }
      env <- new.env()
      reticulate::source_python(py_file, envir = env)
      fs <- env$configure_freesurfer(if (nzchar(freesurfer_home)) freesurfer_home else NULL)
      out$freesurfer <- as.character(fs$message)
      out$ok <- all(out$packages[c("numpy", "scipy", "mne", "nibabel")] != "MISSING")
      out
    }, error = function(e) { out$error <- conditionMessage(e); out })
    res
  }
  if (!requireNamespace("callr", quietly = TRUE)) stop("Package 'callr' is needed for the environment check.")
  # keep the path as typed: normalizing it would follow a virtual environment's
  # link to the base Python, which does not have the packages
  python_path <- if (ica_sl_blank(python_path)) "" else path.expand(trimws(as.character(python_path)[[1]]))
  callr::r(probe, args = list(python_path = python_path,
                              freesurfer_home = ica_sl_path(freesurfer_home),
                              py_file = py_file))
}

format_environment_report <- function(rep) {
  if (is.null(rep)) return("")
  lines <- c(sprintf("Python:     %s", rep$python))
  if (length(rep$packages)) {
    lines <- c(lines, vapply(names(rep$packages), function(m) sprintf("  %-9s %s", m, rep$packages[[m]]), character(1)))
  }
  lines <- c(lines, sprintf("FreeSurfer: %s", rep$freesurfer))
  if (!is.null(rep$error)) lines <- c(lines, "", paste("Error:", rep$error))
  if (isTRUE(rep$ok) && identical(rep$packages$openmeeg, "MISSING")) {
    lines <- c(lines, "", "OpenMEEG is missing: only the infinite-medium forward model will work.")
  }
  lines <- c(lines, "", if (isTRUE(rep$ok)) "Ready." else "Not ready: install the missing packages in this Python.")
  paste(lines, collapse = "\n")
}

# ---- Configuration -----------------------------------------------------------------

# Defaults of the `cfg` list passed to run_one_row(), matching ICA_Patient_Analysis.R
# (with its CFG block applied). Every value can be changed from settings.yaml / the UI.
ica_sl_default_config <- function() {
  list(
    # forward model and source space
    forward_kind = "openmeeg", openmeeg_ico = 3, openmeeg_layers = "auto", openmeeg_fallback = "infinite",
    vol_pos_mm = 3, mindist_mm = 2, conductivity = c(0.3, 0.006, 0.3),
    coverage_mode = "distance", coverage_mm = 30, restrict_to_coverage = TRUE,
    # noise model, regularization, estimator
    noise_cov_kind = "baseline", cov_method = "ledoit_wolf", lambda_method = "fixed", snr = 3,
    inverse_method = "sLORETA_block", also_estimators = c("sLORETA_trace", "dipole_scan", "MNE"), depth = NULL,
    # windows (seconds)
    screen_post_sec = 10, baseline_duration = 10,
    # ICA and component weighting
    min_ictal_gain_db = 3, artifact_topo_conc_max = 0.5, artifact_line_frac_max = 0.5,
    fast_band = c(13, 140), line_freq = 60, ica_highpass_hz = 1, min_ncomp_frac = 0.1,
    pca_var = 0.99, max_ncomp = NULL, min_ncomp = 2,
    ic_weight = "h2_leader_boost", h2_leader_k = 8, h2_segment = "ica", h2_report = TRUE,
    # thresholding and seizure consensus
    p_source_top = 0.01, consensus_method = "min", consensus_frac = 0.75,
    # outputs and run control
    t1_resolution = TRUE, save_plots = TRUE, save_per_seizure_volumes = FALSE,
    auto_watershed = TRUE, overwrite_watershed = TRUE, skip_existing = FALSE,
    cache_forward = TRUE, cache_inverse = FALSE, mask_space = "scanner",
    min_electrodes = 8, run_no_resect = FALSE, n_jobs = 1
  )
}

# Merge user settings over the defaults and coerce types (YAML / Shiny give
# lists, integers stored as doubles, "yes"/"no" and so on).
ica_sl_config <- function(config = list()) {
  cfg <- ica_sl_default_config()
  config <- config[!vapply(config, is.null, logical(1))]
  for (nm in names(config)) {
    v <- config[[nm]]
    if (is.list(v)) v <- unlist(v, use.names = FALSE)
    cfg[[nm]] <- v
  }
  num1 <- c("openmeeg_ico", "vol_pos_mm", "mindist_mm", "coverage_mm", "snr", "screen_post_sec",
            "baseline_duration", "min_ictal_gain_db", "artifact_topo_conc_max", "artifact_line_frac_max",
            "line_freq", "ica_highpass_hz", "min_ncomp_frac", "pca_var", "min_ncomp", "h2_leader_k",
            "p_source_top", "consensus_frac", "min_electrodes", "n_jobs")
  for (nm in num1) cfg[[nm]] <- as.numeric(cfg[[nm]])[1]
  cfg$openmeeg_ico <- as.integer(cfg$openmeeg_ico)
  cfg$h2_leader_k <- as.integer(cfg$h2_leader_k)
  cfg$n_jobs <- max(1L, as.integer(cfg$n_jobs))
  cfg$conductivity <- as.numeric(cfg$conductivity)
  cfg$fast_band <- sort(as.numeric(cfg$fast_band))
  cfg$also_estimators <- setdiff(as.character(cfg$also_estimators), c("", cfg$inverse_method))
  lgl <- c("restrict_to_coverage", "h2_report", "t1_resolution", "save_plots", "save_per_seizure_volumes",
           "auto_watershed", "overwrite_watershed", "skip_existing", "cache_forward", "cache_inverse",
           "run_no_resect")
  for (nm in lgl) {
    v <- cfg[[nm]]
    if (is.character(v)) v <- tolower(trimws(v)) %in% c("true", "yes", "y", "1")
    cfg[[nm]] <- isTRUE(as.logical(v)[1])
  }

  stopifnot(length(cfg$conductivity) == 3, length(cfg$fast_band) == 2)
  if (!cfg$forward_kind %in% c("openmeeg", "infinite")) stop("forward_kind must be 'openmeeg' or 'infinite'")
  if (!cfg$consensus_method %in% c("min", "geometric", "mean")) stop("consensus_method must be min, geometric or mean")
  if (!cfg$lambda_method %in% c("fixed", "data_discrepancy")) stop("lambda_method must be 'fixed' or 'data_discrepancy'")
  if (!cfg$noise_cov_kind %in% c("baseline", "identity")) stop("noise_cov_kind must be 'baseline' or 'identity'")
  if (!(cfg$pca_var > 0 && cfg$pca_var <= 1)) stop("pca_var must be in (0, 1]")
  if (!(cfg$p_source_top > 0 && cfg$p_source_top < 1)) stop("p_source_top must be in (0, 1)")
  cfg
}

# ---- Analysis plan -----------------------------------------------------------------

# Default output folder: inside the RAVE subject folder, so results travel with
# the subject. Point output_dir at the batch folder (e.g. source_localization_RNS)
# to write next to the batch results instead; the layout is the same.
ica_sl_default_output_dir <- function(project_name, subject_code) {
  data_dir <- raveio::raveio_getopt("data_dir")
  file.path(data_dir, project_name, subject_code, "rave", "source_localization")
}

ica_sl_windows <- function(onset_window, baseline_duration, screen_post_sec) {
  ow <- as.numeric(unlist(onset_window))
  if (length(ow) != 2 || any(!is.finite(ow)) || ow[1] >= ow[2]) {
    stop("The onset window must be two increasing numbers, e.g. -2 and 2 (seconds from onset).")
  }
  bl <- as.numeric(baseline_duration)[1]
  sp <- as.numeric(screen_post_sec)[1]
  if (!isTRUE(bl >= 2)) stop("The baseline must last at least 2 s (it sets the noise covariance and the ictal gains).")
  if (!isTRUE(sp >= 0)) stop("The screening extension must be zero or positive.")
  w <- list(onset = ow, screening = c(ow[1], ow[2] + sp), baseline = c(ow[1] - bl, ow[1]))
  w$ica <- range(unlist(w))
  w
}

# Seizures to pre-select when a subject is loaded: the last selection when it
# was made for this subject, otherwise every seizure of the epoch
ica_sl_initial_conditions <- function(epoch_conditions, previous = NULL, same_subject = FALSE) {
  epoch_conditions <- unique(as.character(epoch_conditions))
  if (isTRUE(same_subject)) {
    keep <- intersect(as.character(unlist(previous)), epoch_conditions)
    if (length(keep)) return(keep)
  }
  epoch_conditions
}

# Electrode numbers typed in the dashboard ("12-15,20"); a clear message for
# anything else (contact labels such as "LA1" are not accepted here)
ica_sl_parse_electrodes <- function(x, what = "Electrodes") {
  s <- gsub("\\s+", "", paste(unlist(x), collapse = ","))
  s <- gsub(",+", ",", gsub("^,+|,+$", "", s))
  if (!nzchar(s)) return(integer(0))
  if (!grepl("^[0-9]+(-[0-9]+)?(,[0-9]+(-[0-9]+)?)*$", s)) {
    stop(sprintf("%s must be electrode numbers such as 12-15,20 (got \"%s\").", what, s), call. = FALSE)
  }
  parse_svec_safe(s)
}

ica_sl_check_choice <- function(x, choices, what, subject_code) {
  if (ica_sl_blank(x)) {
    stop(sprintf("No %s selected. Open the data loader, choose the %s and load the subject again.", what, what), call. = FALSE)
  }
  if (!as.character(x)[1] %in% choices) {
    stop(sprintf("Subject %s has no %s called '%s'.", subject_code, what, as.character(x)[1]), call. = FALSE)
  }
  invisible(TRUE)
}

ica_sl_build_plan <- function(
    project_name, subject_code, epoch_file_name, reference_name, load_electrodes,
    conditions, onset_window, baseline_duration, screen_post_sec, soz_electrodes = "",
    output_dir = "", cache_dir = "", config = list()
) {
  cfg <- ica_sl_config(config)
  cfg$baseline_duration <- as.numeric(baseline_duration)[1]
  cfg$screen_post_sec <- as.numeric(screen_post_sec)[1]
  windows <- ica_sl_windows(onset_window, cfg$baseline_duration, cfg$screen_post_sec)

  # Stop here, before any earlier result is touched, when the epoch or the
  # reference is blank or does not exist
  subject <- raveio::RAVESubject$new(project_name = project_name, subject_code = subject_code, strict = FALSE)
  ica_sl_check_choice(epoch_file_name, subject$epoch_names, "epoch", subject_code)
  ica_sl_check_choice(reference_name, subject$reference_names, "reference", subject_code)

  conds <- unique(trimws(as.character(unlist(conditions))))
  conds <- conds[!is.na(conds) & nzchar(conds)]
  if (!length(conds)) {
    # nothing selected: every condition of the epoch
    ep <- tryCatch(subject$meta_data(meta_type = "epoch", meta_name = epoch_file_name), error = function(e) NULL)
    conds <- unique(as.character(ep$Condition))
  }
  if (!length(conds)) stop("No seizures selected, and none could be read from epoch '", epoch_file_name, "'.")

  electrodes <- to_svec(ica_sl_parse_electrodes(load_electrodes, "Electrodes to load"))
  n_load <- safe_n_svec(electrodes)
  soz <- to_svec(ica_sl_parse_electrodes(soz_electrodes, "Seizure onset zone contacts"))

  raw_base <- raveio::raveio_getopt("raw_data_dir")
  out_base <- ica_sl_path(output_dir)
  if (!nzchar(out_base)) out_base <- ica_sl_default_output_dir(project_name, subject_code)
  cache_base <- ica_sl_path(cache_dir)
  if (!nzchar(cache_base)) cache_base <- file.path(out_base, "cache_volume")

  runs <- data.frame(
    subject_code = subject_code, project_name = project_name, epoch_file_name = epoch_file_name,
    load_electrodes = electrodes, reference_name = reference_name,
    time_window = paste(windows$onset, collapse = ","), condition = conds,
    baseline_duration = cfg$baseline_duration, Resect = "", SOZ = soz,
    run_type = "FULL", load_electrodes_run = electrodes, n_load = n_load,
    drop_reason = if (n_load == 0) "No electrodes to load" else if (n_load < cfg$min_electrodes)
      sprintf("Too few electrodes (n=%d)", n_load) else NA_character_,
    stringsAsFactors = FALSE
  )

  list(
    project_name = project_name, subject_code = subject_code, epoch_file_name = epoch_file_name,
    reference_name = reference_name, load_electrodes = electrodes, conditions = conds,
    soz_electrodes = soz, windows = windows, runs = runs, cfg = cfg,
    out_base = out_base, cache_base = cache_base, raw_base = raw_base
  )
}

# ---- Seizure runs ----------------------------------------------------------------

ica_sl_run_dir <- function(plan, condition) batch_run_dir(plan$out_base, plan$subject_code, condition, "FULL")

ica_sl_run_file <- function(plan, condition, suffix) {
  tag <- sanitize_filename(batch_run_tag(condition, "FULL"))
  file.path(ica_sl_run_dir(plan, condition), sprintf("%s_%s_%s", plan$subject_code, tag, suffix))
}

# Copy the results that a run is about to replace: the selected seizures, the
# consensus and the two summaries. Returns NULL when there are none.
ica_sl_backup_results <- function(plan) {
  subj_dir <- file.path(plan$out_base, plan$subject_code)
  dirs <- c(vapply(plan$runs$condition, function(cond) ica_sl_run_dir(plan, cond), character(1)),
            file.path(subj_dir, "ALL_SEIZURES_VOLUME"))
  files <- c(list.files(unique(dirs), full.names = TRUE, recursive = TRUE),
             list.files(subj_dir, full.names = TRUE, pattern = "_summary_VOLUME\\.csv$"))
  if (!length(files)) return(NULL)
  dir <- file.path(subj_dir, paste0("previous_run_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  copies <- file.path(dir, substring(files, nchar(subj_dir) + 2L))
  for (d in unique(dirname(copies))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  if (!all(file.copy(files, copies, copy.date = TRUE))) {
    unlink(dir, recursive = TRUE)
    stop("The earlier results in ", subj_dir, " could not be copied, so the run was not started. Is the disk full?", call. = FALSE)
  }
  list(dir = dir, files = files, copies = copies)
}

# Put the copied results back. The logs of the new run are kept, because they
# say why it failed. The copy is deleted only when every file is back.
ica_sl_restore_results <- function(backup) {
  if (is.null(backup)) return(invisible(FALSE))
  back <- !(grepl("_log\\.txt$", backup$files) & file.exists(backup$files))
  for (d in unique(dirname(backup$files))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  ok <- all(file.copy(backup$copies[back], backup$files[back], overwrite = TRUE, copy.date = TRUE))
  if (ok) unlink(backup$dir, recursive = TRUE)
  logp(if (ok) "[MODULE] nothing was localized, or the run stopped early: the earlier results were kept"
       else paste("[MODULE] the earlier results could not all be put back; they are in", backup$dir))
  invisible(ok)
}

ica_sl_run_seizures <- function(plan, python_path = "", freesurfer_home = "") {
  t0 <- Sys.time()
  env <- ica_sl_python_init(python_path, freesurfer_home, forward_kind = plan$cfg$forward_kind)
  cfg <- plan$cfg
  cfg$freesurfer_home <- if (isTRUE(env$freesurfer_ok)) env$freesurfer_home else NULL

  dir.create(file.path(plan$out_base, plan$subject_code), recursive = TRUE, showWarnings = FALSE)
  dir.create(plan$cache_base, recursive = TRUE, showWarnings = FALSE)

  runs <- plan$runs
  if (!is.na(runs$drop_reason[1])) stop(runs$drop_reason[1])

  # A run that localizes nothing, or stops halfway, leaves the earlier results as they were
  backup <- ica_sl_backup_results(plan)
  finished <- FALSE
  on.exit(if (!finished) ica_sl_restore_results(backup), add = TRUE)

  rows <- vector("list", nrow(runs))
  for (i in seq_len(nrow(runs))) {
    logp("[MODULE] %s | seizure %d of %d: %s", plan$subject_code, i, nrow(runs), runs$condition[i])
    rows[[i]] <- run_one_row(runs[i, , drop = FALSE], plan$raw_base, plan$out_base, plan$cache_base, cfg)
  }
  summary <- do.call(rbind, rows)
  summary$run_dir <- vapply(summary$condition, function(cond) ica_sl_run_dir(plan, cond), character(1))
  summary$rds <- vapply(seq_len(nrow(summary)), function(i) {
    f <- batch_rds_file(plan$out_base, summary$subject_code[i], summary$condition[i], summary$run_type[i])
    if (grepl("^OK", summary$status[i]) && file.exists(f)) f else NA_character_
  }, character(1))
  rownames(summary) <- NULL

  any_ok <- any(grepl("^OK", summary$status))
  summary_csv <- file.path(plan$out_base, plan$subject_code, sprintf(
    if (any_ok) "%s_seizure_summary_VOLUME.csv" else "%s_seizure_summary_no_result.csv", plan$subject_code))
  utils::write.csv(summary, summary_csv, row.names = FALSE)
  logp("[MODULE] %s | %d of %d seizure(s) localized in %.1f min | %s", plan$subject_code,
       sum(grepl("^OK", summary$status)), nrow(summary),
       as.numeric(difftime(Sys.time(), t0, units = "mins")), summary_csv)

  if (any_ok) {
    finished <- TRUE
    if (!is.null(backup)) unlink(backup$dir, recursive = TRUE)
    unlink(file.path(dirname(summary_csv), sprintf("%s_seizure_summary_no_result.csv", plan$subject_code)))
  }

  list(summary = summary, summary_csv = summary_csv, environment = env,
       finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
}

# ---- Consensus across seizures -----------------------------------------------------

ica_sl_consensus_rds <- function(plan) {
  file.path(plan$out_base, plan$subject_code, "ALL_SEIZURES_VOLUME",
            sprintf("%s_ALLSZ_source_localization.rds", plan$subject_code))
}

# consensus_method is passed separately from the plan so that changing it only
# re-runs this step, not the seizures.
ica_sl_aggregate <- function(seizure_results, plan, consensus_method = plan$cfg$consensus_method) {
  s <- seizure_results$summary
  cfg <- plan$cfg
  if (!ica_sl_blank(consensus_method)) cfg$consensus_method <- as.character(consensus_method)[1]
  if (!cfg$consensus_method %in% c("min", "geometric", "mean")) stop("consensus_method must be min, geometric or mean")
  # with nothing to combine, the earlier consensus stays
  if (!any(grepl("^OK", s$status))) return(list(summary = NULL, rds = NA_character_))
  agg <- run_subject_aggregation(s, plan$raw_base, plan$out_base, cfg)
  rds <- ica_sl_consensus_rds(plan)
  ok <- !is.null(agg) && file.exists(rds)
  if (ok) {
    utils::write.csv(agg, file.path(plan$out_base, plan$subject_code,
                                    sprintf("%s_consensus_summary_VOLUME.csv", plan$subject_code)),
                     row.names = FALSE)
  }
  list(summary = agg, rds = if (ok) rds else NA_character_)
}

# ---- RNS contacts and peak table ----------------------------------------------------

# RNS contacts are stored in settings.yaml column-wise
# (Label, Coord_x, Coord_y, Coord_z in tkrRAS mm); returns a data frame or NULL.
ica_sl_rns_table <- function(rns_contacts) {
  if (is.null(rns_contacts) || !length(rns_contacts)) return(NULL)
  if (is.data.frame(rns_contacts)) d <- rns_contacts else {
    cols <- lapply(rns_contacts, function(x) unlist(x, use.names = FALSE))
    if (!all(c("Coord_x", "Coord_y", "Coord_z") %in% names(cols))) return(NULL)
    n <- length(cols$Coord_x)
    if (!n) return(NULL)
    d <- data.frame(
      Label = if (length(cols$Label) == n) as.character(cols$Label) else paste0("RNS", seq_len(n)),
      Coord_x = as.numeric(cols$Coord_x), Coord_y = as.numeric(cols$Coord_y), Coord_z = as.numeric(cols$Coord_z),
      stringsAsFactors = FALSE
    )
  }
  d <- d[is.finite(d$Coord_x) & is.finite(d$Coord_y) & is.finite(d$Coord_z), , drop = FALSE]
  if (!nrow(d)) NULL else d
}

# Read an RNS lead file: the RAVE electrode export (Coord_x/y/z) or the outcome
# analysis table (x_tkr/y_tkr/z_tkr), as CSV or Excel. Rows of other patients are
# dropped when the file has a Patient / subject_code column.
ica_sl_read_rns_file <- function(path, subject_code = NULL) {
  d <- if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("Package 'readxl' is needed to read Excel files.")
    as.data.frame(readxl::read_excel(path))
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  }
  names(d) <- trimws(gsub("^﻿", "", names(d)))
  id_col <- intersect(c("Patient", "subject_code", "SubjectCode", "Subject"), names(d))[1]
  if (!is.na(id_col) && !is.null(subject_code)) {
    keep <- trimws(as.character(d[[id_col]])) == subject_code
    if (!any(keep)) stop("The file has no rows for ", subject_code, " (column ", id_col, ").")
    d <- d[keep, , drop = FALSE]
  }
  xyz <- list(c("x_tkr", "y_tkr", "z_tkr"), c("Coord_x", "Coord_y", "Coord_z"), c("x", "y", "z"))
  xyz <- Filter(function(cc) all(cc %in% names(d)), xyz)
  if (!length(xyz)) stop("Need tkrRAS coordinates: columns Coord_x/Coord_y/Coord_z or x_tkr/y_tkr/z_tkr.")
  xyz <- xyz[[1]]
  # Labels: a real Label column wins; RAVE exports without labels carry
  # "NOLABEL<n>", so fall back to the contact number (RNS1, RNS2, ...)
  labels <- NULL
  lab_col <- intersect(c("Label", "label"), names(d))[1]
  if (!is.na(lab_col)) {
    l <- trimws(as.character(d[[lab_col]]))
    if (any(!is.na(l) & nzchar(l) & !grepl("^NOLABEL", l, ignore.case = TRUE))) labels <- l
  }
  if (is.null(labels)) {
    id_col2 <- intersect(c("Contact", "contact", "Electrode"), names(d))[1]
    labels <- if (is.na(id_col2)) paste0("RNS", seq_len(nrow(d))) else paste0("RNS", trimws(as.character(d[[id_col2]])))
  }
  out <- data.frame(Label = labels, Coord_x = as.numeric(d[[xyz[1]]]), Coord_y = as.numeric(d[[xyz[2]]]),
                    Coord_z = as.numeric(d[[xyz[3]]]), stringsAsFactors = FALSE)
  out <- out[is.finite(out$Coord_x) & is.finite(out$Coord_y) & is.finite(out$Coord_z), , drop = FALSE]
  if (!nrow(out)) stop("No valid RNS contact coordinates in the file.")
  out
}

# Column-wise list for settings.yaml
ica_sl_rns_to_settings <- function(rns) {
  if (is.null(rns) || !nrow(rns)) return(list())
  list(Label = as.character(rns$Label), Coord_x = as.numeric(rns$Coord_x),
       Coord_y = as.numeric(rns$Coord_y), Coord_z = as.numeric(rns$Coord_z))
}

ica_sl_nearest <- function(p, tbl) {
  if (is.null(tbl) || !nrow(tbl) || any(!is.finite(p))) return(list(label = NA_character_, dist = NA_real_))
  d <- sqrt((tbl$Coord_x - p[1])^2 + (tbl$Coord_y - p[2])^2 + (tbl$Coord_z - p[3])^2)
  i <- which.min(d)
  list(label = as.character(tbl$Label[i]), dist = d[i])
}

# sEEG contacts (tkrRAS) used for a run, from its result file
ica_sl_electrode_table <- function(seizure_results) {
  s <- seizure_results$summary
  rds <- s$rds[!is.na(s$rds)]
  if (!length(rds)) return(NULL)
  et <- readRDS(rds[[1]])$electrode_table
  et[, intersect(c("Electrode", "Label", "Coord_x", "Coord_y", "Coord_z"), names(et)), drop = FALSE]
}

# One row per map (consensus, then each localized seizure): the source peak in
# tkrRAS and scanner RAS, the nearest sEEG contact, and the nearest RNS contact
# with its distance (for the consensus row this is the peak-to-lead distance).
ica_sl_peak_table <- function(seizure_results, subject_consensus, rns_contacts = NULL,
                              electrode_table = NULL) {
  s <- seizure_results$summary
  et <- if (is.null(electrode_table)) ica_sl_electrode_table(seizure_results) else electrode_table
  rns <- ica_sl_rns_table(rns_contacts)
  rows <- list()
  add_row <- function(map, n_sz, pk, sc) {
    near_seeg <- ica_sl_nearest(pk, et)
    near_rns <- ica_sl_nearest(pk, rns)
    data.frame(
      Map = map, Seizures = n_sz,
      Peak_x_tkr = pk[1], Peak_y_tkr = pk[2], Peak_z_tkr = pk[3],
      Peak_x_scanner = sc[1], Peak_y_scanner = sc[2], Peak_z_scanner = sc[3],
      Nearest_sEEG_contact = near_seeg$label, Distance_to_sEEG_mm = near_seeg$dist,
      Nearest_RNS_contact = near_rns$label, Distance_to_RNS_mm = near_rns$dist,
      stringsAsFactors = FALSE
    )
  }
  if (!is.null(subject_consensus) && !is.na(subject_consensus$rds) && file.exists(subject_consensus$rds)) {
    a <- readRDS(subject_consensus$rds)
    sc <- if (is.null(a$peak_xyz_scanner_mm)) rep(NA_real_, 3) else a$peak_xyz_scanner_mm
    rows[[length(rows) + 1]] <- add_row("Consensus", a$n_seizures, as.numeric(a$peak_xyz_tkr_mm), as.numeric(sc))
  }
  ok <- which(grepl("^OK", s$status))
  for (i in ok) {
    rows[[length(rows) + 1]] <- add_row(
      s$condition[i], 1L,
      as.numeric(unlist(s[i, c("peak_x_tkr", "peak_y_tkr", "peak_z_tkr")])),
      as.numeric(unlist(s[i, c("peak_x_scanner", "peak_y_scanner", "peak_z_scanner")]))
    )
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
