# ==============================================================================
# ICA_Pipeline.R
# sEEG ICA -> sLORETA volume source localization (RAVE + MNE)
#
# Core library sourced by ICA_Patient_Analysis.R.  Requires:
#   * mne_seeg_pipeline_volume.py      (loaded with reticulate::source_python)
#   * raveio / dipsaus                 (RAVE data access)
#
# Main entry points
#   run_seeg_ica_sloreta_volume_pipeline()  one subject x one condition
#   aggregate_subject_source_maps()          combine the seizures of a subject
#
# What is saved per subject x condition (in out_dir):
#   <subj>_<tag>_ICA_component_scores.png        ictal gain and map weight per IC
#   <subj>_<tag>_IC_features.csv                 gains, excess power, weights, artifact flags
#   <subj>_<tag>_ICA_timecourses_{all,retained}_strip.png
#   <subj>_<tag>_ICA_loadings_{all,retained}.png
#   <subj>_<tag>_source_map.nii.gz               combined map, source-grid resolution, scanner RAS
#   <subj>_<tag>_source_map_T1res.nii.gz         same map resampled onto T1.mgz (optional)
#   <subj>_<tag>_top_sources_mask.nii.gz         binary top-p% mask
#   <subj>_<tag>_source_localization.csv         one row per source (tkr + scanner mm, magnitudes)
#   <subj>_<tag>_source_localization.rds         full R object
#   <subj>_<tag>_source_projections.png          headless 3-view PNG
#   <subj>_<tag>_run_info.json                   parameters + file list
# ==============================================================================

suppressPackageStartupMessages({
  library(ica)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(gridExtra)
  library(reticulate)
})

# ------------------------------------------------------------------------------
# 0. Small utilities
# ------------------------------------------------------------------------------

logp <- function(...) { cat(sprintf(...), "\n"); flush.console() }

sanitize_filename <- function(x) {
  x <- gsub("[[:space:]]+", "_", x)
  x <- gsub("[^A-Za-z0-9_\\-]", "", x)
  x
}

# "1-3,5,7-9" -> integer vector (dipsaus if available, base-R fallback)
parse_svec_safe <- function(s) {
  s <- gsub("\\s+", "", as.character(s))
  if (is.na(s) || !nzchar(s)) return(integer(0))
  if (requireNamespace("dipsaus", quietly = TRUE)) {
    v <- try(dipsaus::parse_svec(s), silent = TRUE)
    if (!inherits(v, "try-error")) return(as.integer(v))
  }
  toks <- strsplit(s, ",")[[1]]
  out <- unlist(lapply(toks, function(t) {
    if (grepl("-", t, fixed = TRUE)) {
      ab <- as.integer(strsplit(t, "-", fixed = TRUE)[[1]])
      seq.int(ab[1], ab[2])
    } else as.integer(t)
  }))
  sort(unique(out))
}

# integer vector -> "1-3,5,7-9"
to_svec <- function(v) {
  v <- sort(unique(as.integer(v)))
  v <- v[is.finite(v)]
  if (length(v) == 0) return("")
  d <- diff(v)
  grp <- cumsum(c(TRUE, d != 1))
  starts <- tapply(v, grp, min)
  ends   <- tapply(v, grp, max)
  tokens <- mapply(function(a, b) if (a == b) as.character(a) else paste0(a, "-", b),
                   starts, ends, SIMPLIFY = TRUE)
  paste(tokens, collapse = ",")
}

remove_resect_from_load <- function(load_str, resect_str) {
  one <- function(l, r) {
    li <- parse_svec_safe(l)
    if (length(li) == 0) return("")
    ri <- parse_svec_safe(r)
    if (length(ri) == 0) return(to_svec(li))
    to_svec(setdiff(li, ri))
  }
  mapply(one, load_str, resect_str, USE.NAMES = FALSE)
}

safe_n_svec <- function(s) length(parse_svec_safe(s))

parse_time_window <- function(x) {
  if (is.numeric(x) && length(x) == 2) return(as.numeric(x))
  x <- gsub("\\s", "", as.character(x))
  parts <- strsplit(x, ",")[[1]]
  if (length(parts) != 2) stop("Bad time_window format: ", x, " (expected like -2,2)")
  as.numeric(parts)
}

norm01 <- function(x) {
  r <- range(x, na.rm = TRUE)
  if (!is.finite(r[1]) || !is.finite(r[2]) || (r[2] - r[1]) < 1e-12) return(rep(1, length(x)))
  (x - r[1]) / (r[2] - r[1])
}

centroid3 <- function(X) colMeans(as.matrix(X), na.rm = TRUE)

apply_affine_mm <- function(X3, M4) {
  X3 <- as.matrix(X3)
  Xh <- cbind(X3, 1)
  out <- t(M4 %*% t(Xh))
  out[, 1:3, drop = FALSE]
}

# nearest-neighbour distance from each row of Q to the point set P (base R, no FNN)
nn_dist_mm <- function(Q, P) {
  Q <- as.matrix(Q); P <- as.matrix(P)
  if (nrow(P) == 0 || nrow(Q) == 0) return(rep(NA_real_, nrow(Q)))
  vapply(seq_len(nrow(Q)), function(i) {
    d2 <- (P[, 1] - Q[i, 1])^2 + (P[, 2] - Q[i, 2])^2 + (P[, 3] - Q[i, 3])^2
    sqrt(min(d2))
  }, numeric(1))
}

write_json_simple <- function(x, path) {
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(x, path, auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA)
  } else {
    writeLines(capture.output(str(x, give.attr = FALSE)), path)
  }
}

# ------------------------------------------------------------------------------
# 1. RAVE / FreeSurfer paths
# ------------------------------------------------------------------------------

# Point raveio at a RAVE root (the folder that contains data_dir/ and raw_dir/).
configure_rave_paths <- function(rave_root, persist = FALSE) {
  if (is.null(rave_root) || !nzchar(rave_root)) return(invisible(NULL))
  data_dir <- file.path(rave_root, "data_dir")
  raw_dir  <- file.path(rave_root, "raw_dir")
  if (!dir.exists(data_dir) || !dir.exists(raw_dir)) {
    stop("rave_root must contain data_dir/ and raw_dir/: ", rave_root)
  }
  set_one <- function(key, value) {
    cur <- tryCatch(raveio::raveio_getopt(key), error = function(e) NULL)
    if (!is.null(cur) && normalizePath(cur, mustWork = FALSE) == normalizePath(value, mustWork = FALSE)) return(invisible(NULL))
    ok <- tryCatch({ raveio::raveio_setopt(key, value, .save = persist); TRUE },
                   error = function(e) FALSE)
    if (!ok) raveio::raveio_setopt(key, value)
    logp("[RAVE] %s -> %s%s", key, value, if (persist) " (saved)" else " (this session)")
  }
  set_one("data_dir", data_dir)
  set_one("raw_data_dir", raw_dir)
  invisible(list(data_dir = data_dir, raw_dir = raw_dir))
}

# Locate the FreeSurfer subject for MNE.  RAVE stores it in
#   <raw_dir>/<subject>/rave-imaging/fs/         (subject folder is literally "fs")
# or, in an older layout, <raw_dir>/<subject>/rave-imaging/fs_subjects/<subject>.
# Both layouts are supported; the first one that has mri/T1.mgz wins.
get_fs_subject_info <- function(raw_base, subject_code) {
  img_dir <- file.path(raw_base, subject_code, "rave-imaging")
  cands <- list(
    list(subjects_dir = file.path(img_dir, "fs_subjects"), fs_subject = subject_code),
    list(subjects_dir = img_dir,                           fs_subject = "fs")
  )
  for (cd in cands) {
    fs_dir <- file.path(cd$subjects_dir, cd$fs_subject)
    t1 <- file.path(fs_dir, "mri", "T1.mgz")
    if (file.exists(t1)) {
      bem_dir <- file.path(fs_dir, "bem")
      return(list(
        subjects_dir = cd$subjects_dir,
        fs_subject   = cd$fs_subject,
        fs_dir       = fs_dir,
        t1_path      = t1,
        bem_dir      = bem_dir,
        bem_ok       = all(file.exists(file.path(bem_dir, c("inner_skull.surf", "outer_skull.surf", "outer_skin.surf")))),
        mask_path    = {
          m <- file.path(img_dir, "preop_resection_mask.nii")
          if (file.exists(m)) m else { m2 <- paste0(m, ".gz"); if (file.exists(m2)) m2 else NA_character_ }
        }
      ))
    }
  }
  NULL
}

# ------------------------------------------------------------------------------
# 2. RAVE epoch loading
# ------------------------------------------------------------------------------

load_rave_epoch_matrix <- function(
    project_name,
    subject_code,
    epoch_name,
    condition,
    load_electrodes,
    time_window = c(-2, 2),
    reference_name = "car",
    drop_zero_coords = TRUE
) {
  subject <- raveio::RAVESubject$new(project_name = project_name, subject_code = subject_code)

  repository <- raveio::prepare_subject_voltage_with_epoch(
    subject = subject,
    epoch_name = epoch_name,
    electrodes = load_electrodes,
    time_windows = time_window,
    reference_name = reference_name
  )

  electrodes <- parse_svec_safe(load_electrodes)
  all_el <- tryCatch(as.integer(subject$electrodes), error = function(e) NULL)
  if (!is.null(all_el) && length(all_el) > 0) {
    missing_el <- setdiff(electrodes, all_el)
    if (length(missing_el) > 0) logp("[LOAD] %s | ignoring %d electrode(s) not in the subject: %s", subject_code, length(missing_el), to_svec(missing_el))
    electrodes <- electrodes[electrodes %in% all_el]
  }
  if (length(electrodes) == 0) stop("None of load_electrodes exist for ", subject_code)

  selector <- repository$epoch_table$Condition %in% condition
  trial_list <- repository$epoch_table$Trial[selector]
  if (length(trial_list) == 0) {
    stop(sprintf("Condition '%s' not found in epoch '%s' for %s (available: %s)",
                 condition, epoch_name, subject_code,
                 paste(unique(repository$epoch_table$Condition), collapse = ", ")))
  }

  # collapse trials by condition (one seizure per condition -> just that trial)
  v0 <- repository$voltage$data_list[[sprintf("e_%s", electrodes[1])]]
  collapsed0 <- raveio::collapse2(subset(v0, Trial ~ Trial %in% trial_list), keep = 1)

  electrodes_by_time <- matrix(NA_real_, nrow = length(electrodes), ncol = length(collapsed0))
  for (i in seq_along(electrodes)) {
    e <- electrodes[i]
    v <- repository$voltage$data_list[[sprintf("e_%s", e)]]
    electrodes_by_time[i, ] <- as.numeric(raveio::collapse2(subset(v, Trial ~ Trial %in% trial_list), keep = 1))
  }

  # electrode table
  electrode_table <- subject$get_electrode_table()
  electrode_table <- electrode_table[electrode_table$Electrode %in% electrodes, , drop = FALSE]
  electrode_table <- electrode_table[match(electrodes, electrode_table$Electrode), , drop = FALSE]
  if (is.null(electrode_table$Label) || all(is.na(electrode_table$Label))) {
    electrode_table$Label <- paste0("E", electrode_table$Electrode)
  }
  electrode_table$Label <- make.unique(as.character(electrode_table$Label), sep = "_")

  # remove bad electrodes: NaN signal, NaN coordinates, (0,0,0) coordinates
  nan_time  <- apply(electrodes_by_time, 1, function(row) any(!is.finite(row)))
  nan_coord <- is.na(electrode_table$Coord_x) | is.na(electrode_table$Coord_y) | is.na(electrode_table$Coord_z)
  zero_coord <- if (isTRUE(drop_zero_coords)) {
    (electrode_table$Coord_x == 0 & electrode_table$Coord_y == 0 & electrode_table$Coord_z == 0)
  } else rep(FALSE, nrow(electrode_table))
  zero_coord[is.na(zero_coord)] <- FALSE
  bad <- nan_time | nan_coord | zero_coord

  if (any(bad)) {
    logp("[LOAD] %s | %s | dropping %d electrode(s): NaN signal=%s | NaN coord=%s | (0,0,0) coord=%s",
         subject_code, condition, sum(bad),
         to_svec(electrodes[nan_time]), to_svec(electrodes[nan_coord]), to_svec(electrodes[zero_coord]))
  }

  electrodes <- electrodes[!bad]
  electrode_table <- electrode_table[!bad, , drop = FALSE]
  electrodes_by_time <- electrodes_by_time[!bad, , drop = FALSE]
  stopifnot(all(electrode_table$Electrode == electrodes))
  if (length(electrodes) < 4) stop("Too few usable electrodes (", length(electrodes), ") for ", subject_code)

  electrodes_by_time[!is.finite(electrodes_by_time)] <- 0

  fs <- as.numeric(repository$sample_rate)
  time <- seq(time_window[1], time_window[2], length.out = ncol(electrodes_by_time))

  rownames(electrodes_by_time) <- electrodes
  colnames(electrodes_by_time) <- time

  list(
    subject = subject,
    repository = repository,
    electrodes = electrodes,
    electrode_table = electrode_table,
    electrodes_by_time = electrodes_by_time,
    fs = fs,
    time = time,
    trials = trial_list
  )
}

# ------------------------------------------------------------------------------
# 3. ICA and ictal weighting of the components
#
#  ICA is fitted on a long window (baseline + seizure); the time courses of the
#  baseline, onset (localized) and screening windows come from the same
#  unmixing matrix.  A component's ictal gain is its power in the screening
#  window relative to the baseline, in the fast band and broadband; the larger
#  of the two counts, so both low-voltage fast and slow rhythmic onsets
#  register.  Its ictal EXCESS power in the onset window is
#
#      E_k = rms_onset_k^2 * (1 - 10^(-gain_k / 10))        (0 when gain_k <= 0)
#
#  i.e. the part of its onset power that the baseline does not account for.
#  Every non-artifact component with E_k > 0 is localized with its topography
#  scaled by the square root of its weight. The weight is E_k, or a function of
#  E_k and the directed h2 graph (ic_weight; "h2_leader_boost" doubles E_k for
#  network leaders). The seizure map is the root-sum-square of the per-component
#  sLORETA maps: the components are independent, so their powers add.
#
#  Seizure gate: if no non-artifact component reaches min_ictal_gain_db (3 dB =
#  power doubled) there is no ictal change in the analysed windows (onset time
#  off, onset outside the implant, ...).  The seizure is reported as
#  NO_ICTAL_CHANGE and excluded rather than localizing background activity.
# ------------------------------------------------------------------------------

# Zero-phase FFT high-pass, no package dependency.
#
# ICA is variance-driven, so on unfiltered broadband iEEG the leading components
# are drift and slow artifact rather than the low-amplitude fast activity at
# onset. A 1-2 Hz high-pass before ICA prevents this (Winkler 2015, Klug 2021).
# It is applied to the ICA input only; the voltage used for localization is
# not filtered.
fft_highpass <- function(X, srate, f_cut = 1.0, taper = 0.5) {
  X <- as.matrix(X)
  n <- ncol(X)
  if (!is.finite(srate) || srate <= 0 || n < 8 || !is.finite(f_cut) || f_cut <= 0) return(X)
  mu <- rowMeans(X)
  Xc <- X - mu
  fr <- abs(seq(0, n - 1) - n * (seq(0, n - 1) > n / 2))  # |frequency index|
  fr <- fr * srate / n
  # smooth cosine ramp from 0 at f_cut - taper to 1 at f_cut, so no ringing
  lo <- max(0, f_cut - taper)
  g <- ifelse(fr >= f_cut, 1, ifelse(fr <= lo, 0, 0.5 - 0.5 * cos(pi * (fr - lo) / (f_cut - lo))))
  out <- t(apply(Xc, 1, function(x) Re(stats::fft(stats::fft(x) * g, inverse = TRUE)) / n))
  if (nrow(X) == 1) out <- matrix(out, nrow = 1)
  out
}

fit_ica <- function(X_ica, pca_var = 0.99, max_ncomp = NULL, min_ncomp = 2, seed = 1,
                    highpass_hz = 1, srate = NULL, min_ncomp_frac = 0.1) {
  X <- as.matrix(X_ica)                       # electrodes x time
  nel <- nrow(X)
  if (!is.null(highpass_hz) && is.finite(highpass_hz) && highpass_hz > 0 &&
      !is.null(srate) && is.finite(srate) && srate > 0) {
    X <- fft_highpass(X, srate, f_cut = highpass_hz)
  }
  pca <- prcomp(t(X), center = TRUE)
  var_expl <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
  idx <- which(var_expl >= pca_var)
  ncomp <- if (length(idx) == 0) min(nel, ncol(pca$x)) else idx[1]
  # Floor proportional to the number of contacts: the cumulative-variance rule
  # alone can keep too few components to separate a focal source from background.
  floor_frac <- if (is.finite(min_ncomp_frac)) as.integer(ceiling(min_ncomp_frac * nel)) else 0L
  ncomp <- max(as.integer(min_ncomp), 2L, floor_frac, min(as.integer(ncomp), nel))
  ncomp <- min(ncomp, nel, ncol(pca$x))
  if (!is.null(max_ncomp)) ncomp <- min(ncomp, as.integer(max_ncomp))
  set.seed(seed)
  r <- tryCatch(ica::icaimax(t(X), nc = ncomp),
                error = function(e) stop("ICA failed inside fit_ica(): ", conditionMessage(e)))
  # ica::icaimax: S = Xc %*% t(W) with Xc centred per electrode; X ~ S %*% t(M)
  list(S = r$S, M = r$M, W = r$W, center = rowMeans(X), ncomp = ncomp,
       pca_var_expl = var_expl, n_samples = ncol(X),
       highpass_hz = if (is.null(highpass_hz)) NA_real_ else as.numeric(highpass_hz),
       ncomp_floor = floor_frac)
}

# ------------------------------------------------------------------------------
# ICA cache (optional: used only when cache_dir is given)
# ------------------------------------------------------------------------------
# The key is a fingerprint of the ICA input and of the parameters that define the
# decomposition, so a cached fit is identical to a new one. S is not stored; it is
# recomputed from W, center and X_ica on load.
.ica_fingerprint <- function(X, params) {
  X  <- as.matrix(X)
  rs <- rowSums(X); rq <- rowSums(X * X)
  k  <- min(1024L, length(X))
  sm <- as.numeric(X[as.integer(seq(1, length(X), length.out = k))])
  s  <- paste(c(unlist(lapply(params, function(z)
                  if (is.null(z)) "NULL" else paste(format(z, digits = 17), collapse = ","))),
                dim(X), sprintf("%.17g", c(rs, rq, sm))), collapse = "|")
  if (requireNamespace("digest", quietly = TRUE))
    return(digest::digest(s, algo = "sha1"))
  tf <- tempfile(fileext = ".txt"); on.exit(unlink(tf), add = TRUE)
  writeLines(s, tf)
  unname(tools::md5sum(tf))
}

fit_ica_cached <- function(X_ica, pca_var = 0.99, max_ncomp = NULL, min_ncomp = 2, seed = 1,
                           highpass_hz = 1, srate = NULL, min_ncomp_frac = 0.1,
                           cache_dir = NULL) {
  .fit <- function() fit_ica(X_ica, pca_var = pca_var, max_ncomp = max_ncomp,
                             min_ncomp = min_ncomp, seed = seed, highpass_hz = highpass_hz,
                             srate = srate, min_ncomp_frac = min_ncomp_frac)
  if (is.null(cache_dir) || !nzchar(cache_dir)) return(.fit())
  key <- tryCatch(.ica_fingerprint(X_ica, list(pca_var, max_ncomp, min_ncomp, seed,
                                               highpass_hz, srate, min_ncomp_frac)),
                  error = function(e) NULL)
  if (is.null(key)) return(.fit())
  f <- file.path(cache_dir, paste0("ica_", key, ".rds"))
  if (file.exists(f)) {
    z <- tryCatch(readRDS(f), error = function(e) NULL)
    if (!is.null(z) && !is.null(z$W) && !is.null(z$center)) {
      z$S <- ic_timecourses(z, X_ica)
      logp("[ICA] cache hit (ncomp=%d)", z$ncomp)
      return(z)
    }
  }
  z <- .fit()
  tryCatch({
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    zz <- z; zz$S <- NULL
    saveRDS(zz, f, compress = FALSE)
  }, error = function(e) logp("[ICA] cache write failed: %s", conditionMessage(e)))
  z
}

# Component time courses (time x nc) for any window of the same electrodes
ic_timecourses <- function(ica, X) {
  Xc <- sweep(t(as.matrix(X)), 2, ica$center)
  Xc %*% t(ica$W)
}

# Welch PSD band powers (Hann, 50 % overlap); returns one value per band
welch_band_power <- function(x, fs, bands, win_sec = 1, overlap = 0.5) {
  x <- as.numeric(x); n <- length(x)
  win <- max(16L, min(n, as.integer(round(win_sec * fs))))
  step <- max(1L, as.integer(round(win * (1 - overlap))))
  starts <- seq(1, n - win + 1, by = step)
  h <- 0.5 - 0.5 * cos(2 * pi * (0:(win - 1)) / (win - 1))
  nf <- floor(win / 2) + 1
  freqs <- (0:(nf - 1)) * fs / win
  acc <- numeric(nf)
  for (s0 in starts) {
    seg <- x[s0:(s0 + win - 1)]
    seg <- (seg - mean(seg)) * h
    acc <- acc + Mod(stats::fft(seg))[1:nf]^2
  }
  psd <- acc / (length(starts) * sum(h^2) * fs)
  vapply(bands, function(b) {
    sel <- freqs >= b[1] & freqs <= b[2]
    if (!any(sel)) NA_real_ else sum(psd[sel])
  }, numeric(1))
}

# One row per component: ictal gains (screening window vs baseline), onset
# amplitude and the two artifact indicators.
ic_features <- function(ica, S_screen, S_base, S_onset, fs, fast_band = c(13, 140), line_freq = 60) {
  if (is.null(S_base) || nrow(S_base) < 2 * fs) stop("ic_features: a baseline of at least 2 s is required")
  fb <- c(fast_band[1], min(fast_band[2], fs / 2 - 1))
  bands <- list(fast = fb, broad = c(1, fs / 2 - 1),
                line = c(line_freq - 1, line_freq + 1), line_wide = c(line_freq - 10, line_freq + 10))
  band_powers <- function(S) {
    P <- t(vapply(seq_len(ncol(S)), function(k) welch_band_power(S[, k], fs, bands), numeric(length(bands))))
    colnames(P) <- names(bands); P
  }
  Psc <- band_powers(S_screen); Pba <- band_powers(S_base)
  fast_gain <- 10 * log10(Psc[, "fast"] / Pba[, "fast"])
  broad_gain <- 10 * log10(Psc[, "broad"] / Pba[, "broad"])
  data.frame(
    component = seq_len(ncol(S_screen)),
    fast_gain_db = fast_gain,
    broad_gain_db = broad_gain,
    ictal_gain_db = suppressWarnings(pmax(fast_gain, broad_gain, na.rm = TRUE)),
    rms_onset = sqrt(colMeans(S_onset^2)),
    line_noise_frac = Psc[, "line"] / Psc[, "line_wide"],
    topo_concentration = apply(abs(as.matrix(ica$M)), 2, function(m) max(m) / sum(m)),
    stringsAsFactors = FALSE
  )
}

# Ictal excess power per component, weights, artifact flags and the seizure gate
ictal_component_weights <- function(feat, min_ictal_gain_db = 3, topo_conc_max = 0.5, line_frac_max = 0.5,
                                    major_frac = 0.05, ic_weight = "ictal_power",
                                    out_strength = NULL, net_strength = NULL,
                                    leader_idx = NULL, h2_leader_alpha = 0.5) {
  art_single <- is.finite(feat$topo_concentration) & feat$topo_concentration > topo_conc_max
  art_line <- is.finite(feat$line_noise_frac) & feat$line_noise_frac > line_frac_max
  artifact <- art_single | art_line
  g <- feat$ictal_gain_db; g[!is.finite(g)] <- -Inf
  E <- feat$rms_onset^2 * pmax(1 - 10^(-g / 10), 0)
  E[artifact | !is.finite(E)] <- 0
  max_gain <- if (any(!artifact)) max(g[!artifact]) else -Inf
  cis <- which(E > 0)

  # ---- component weights -------------------------------------------------
  # Admission (cis) and the seizure gate are spectral in every mode; only the weights differ.
  #   ictal_power      w ~ E_k
  #   h2_out_strength  w ~ out_k, graph over every retained component (Wendling network leaders)
  #   h2_hybrid        w ~ E_k * out_k, same graph
  # Leader modes: graph over the K components with the largest excess power, on the full ICA window
  #   h2_leader_only   w ~ E_k on leaders, 0 elsewhere
  #   h2_leader_filter w ~ E_k, zeroing high-power followers
  #   h2_leader_boost  w ~ E_k * (1 + 1[leader])
  #   h2_leader_soft   w ~ E_k * (out_k/max out)^alpha      (alpha = 0 gives ictal_power)
  # leader := out-strength at or above the median of the K candidates AND
  # positive net strength (a net sender, not a receiver).
  H2_SCALE_MODES  <- c("h2_out_strength", "h2_hybrid")
  H2_LEADER_MODES <- c("h2_leader_only", "h2_leader_filter", "h2_leader_boost",
                       "h2_leader_soft")
  h2_fallback <- FALSE
  h2_n_leaders <- NA_integer_
  w <- if (!length(cis)) numeric(0) else {
    base <- E[cis]
    if (identical(ic_weight, "ictal_power")) {
      base / sum(base)
    } else if (ic_weight %in% H2_LEADER_MODES) {
      os <- if (is.null(out_strength)) NULL else pmax(as.numeric(out_strength), 0)
      ns <- if (is.null(net_strength)) NULL else as.numeric(net_strength)
      li <- if (is.null(leader_idx)) NULL else as.integer(leader_idx)
      if (is.null(os) || is.null(li) || !length(li) || !any(os > 0)) {
        h2_fallback <- TRUE
        base / sum(base)
      } else {
        if (length(os) != length(li))
          stop("ictal_component_weights: out_strength has ", length(os),
               " entries for ", length(li), " leader candidate(s)")
        if (is.null(ns)) ns <- rep(0, length(li))
        if (any(li < 1L | li > length(cis)))
          stop("ictal_component_weights: leader_idx out of range for cis")
        is_lead <- os >= stats::median(os) & ns > 0
        leaders   <- li[is_lead]
        followers <- li[!is_lead]
        v <- switch(
          ic_weight,
          h2_leader_only   = { u <- numeric(length(base)); u[leaders] <- base[leaders]; u },
          h2_leader_filter = { u <- base; u[followers] <- 0; u },
          h2_leader_boost  = { u <- base; u[leaders] <- u[leaders] * 2; u },
          h2_leader_soft   = { u <- base
                               mx <- max(os)
                               if (mx > 0) u[li] <- u[li] * (os / mx)^as.numeric(h2_leader_alpha)
                               u }
        )
        h2_n_leaders <- length(leaders)
        if (sum(v) > 0) v / sum(v) else { h2_fallback <- TRUE; base / sum(base) }
      }
    } else if (is.null(out_strength)) {
      h2_fallback <- TRUE                     # caller asked for h2 but supplied none
      base / sum(base)
    } else {
      os <- pmax(as.numeric(out_strength), 0)
      if (length(os) != length(cis))
        stop("ictal_component_weights: out_strength has ", length(os),
             " entries for ", length(cis), " retained component(s)")
      if (!any(os > 0)) {
        h2_fallback <- TRUE                   # degenerate graph for this seizure
        base / sum(base)
      } else switch(
        ic_weight,
        h2_out_strength = os / sum(os),
        h2_hybrid       = { v <- base * os
                            if (sum(v) > 0) v / sum(v) else { h2_fallback <- TRUE; base / sum(base) } },
        stop("unknown ic_weight: ", ic_weight)
      )
    }
  }
  wf <- numeric(nrow(feat)); wf[cis] <- w
  list(
    E = E, cis = cis, w = w, weight_full = wf,
    ic_weight = ic_weight, h2_fallback = h2_fallback, h2_n_leaders = h2_n_leaders,
    major = wf >= major_frac,                       # components shown in the "retained" plots / kept as IC maps
    artifact = artifact,
    reason = ifelse(art_single, "artifact_single_contact", ifelse(art_line, "artifact_line_noise",
             ifelse(E > 0, "ictal_excess", "no_excess"))),
    max_gain_db = max_gain,
    n_ictal = sum(!artifact & g >= min_ictal_gain_db),
    passed = is.finite(max_gain) && max_gain >= min_ictal_gain_db
  )
}

run_ica_and_select <- function(
    X_ica, X_onset, X_base, X_screen, fs, time_screen,
    pca_var = 0.99, max_ncomp = NULL, min_ncomp = 2, seed = 1,
    ica_highpass_hz = 1, min_ncomp_frac = 0.1,
    fast_band = c(13, 140), line_freq = 60,
    min_ictal_gain_db = 3, topo_conc_max = 0.5, line_frac_max = 0.5,
    # Component weighting rule; see ictal_component_weights().
    ic_weight = "ictal_power", h2_target_hz = 500, h2_max_lag_ms = 100, h2_nbins = 16,
    # Leader modes only: number of components (by excess power) entering the graph,
    # and the segment it is estimated on ("ica" = the full +/-12 s ICA window,
    # "onset" = the onset window). K = 8 matches the graph size in
    # Medina Villalon 2024, Fig 2C.
    h2_leader_k = 8, h2_segment = "ica", h2_leader_alpha = 0.5,
    # Compute and record the leader graph even under ic_weight = "ictal_power",
    # where it changes no weight (~1-3 s per seizure at K = 8).
    h2_report = TRUE,
    # Optional ICA cache folder: options(rns.ica_cache_dir = "<dir>"). NULL = no cache.
    ica_cache_dir = getOption("rns.ica_cache_dir", NULL)
) {
  ica <- fit_ica_cached(X_ica, pca_var = pca_var, max_ncomp = max_ncomp, min_ncomp = min_ncomp,
                        seed = seed, highpass_hz = ica_highpass_hz, srate = fs,
                        min_ncomp_frac = min_ncomp_frac, cache_dir = ica_cache_dir)
  S_on <- ic_timecourses(ica, X_onset)
  S_sc <- ic_timecourses(ica, X_screen)
  S_ba <- ic_timecourses(ica, X_base)
  feat <- ic_features(ica, S_sc, S_ba, S_on, fs, fast_band = fast_band, line_freq = line_freq)
  sel <- ictal_component_weights(feat, min_ictal_gain_db = min_ictal_gain_db,
                                 topo_conc_max = topo_conc_max, line_frac_max = line_frac_max)

  # h2 network weighting. Admission and the seizure gate are the same in every mode.
  # The scale modes run the graph over all retained components on the onset segment. The leader
  # modes run it over the top h2_leader_k by ictal excess power, on the full ICA window
  # (Wendling 2001; Medina Villalon 2024). Cost is O(K^2 * n_times).
  #
  # h2_report: compute and record the leader graph even under ic_weight = "ictal_power", where it
  # changes no weight. Columns are appended to feat.
  .h2_leader_modes <- c("h2_leader_only", "h2_leader_filter", "h2_leader_boost",
                        "h2_leader_soft")
  .h2_wants_graph <- !identical(ic_weight, "ictal_power") || isTRUE(h2_report)
  if (.h2_wants_graph && length(sel$cis) >= 2L) {
    if (!exists("ic_h2_out_strength", mode = "function"))
      stop("ic_weight = '", ic_weight, "' needs ic_h2_out_strength() from ",
           "mne_seeg_pipeline_volume.py -- re-run reticulate::source_python() on the current module")
    leader_mode <- ic_weight %in% .h2_leader_modes
    report_only <- identical(ic_weight, "ictal_power")
    if (leader_mode || report_only) {
      # candidates: positions WITHIN sel$cis of the top-K by excess power
      ord <- order(sel$E[sel$cis], decreasing = TRUE)
      li  <- sort(ord[seq_len(min(as.integer(h2_leader_k), length(ord)))])
      S_h2 <- if (identical(h2_segment, "onset")) S_on else ic_timecourses(ica, X_ica)
      cols <- sel$cis[li]
    } else {
      li <- NULL
      S_h2 <- S_on
      cols <- sel$cis
    }
    t0 <- Sys.time()
    h2 <- if (length(cols) < 2L) NULL else tryCatch(
      ic_h2_out_strength(S_h2[, cols, drop = FALSE], fs, target_hz = h2_target_hz,
                         max_lag_ms = h2_max_lag_ms, nbins = h2_nbins),
      error = function(e) { logp("[H2] graph failed (%s) -- keeping ictal_power weights",
                                 conditionMessage(e)); NULL })
    if (!is.null(h2)) {
      w_before <- sel$weight_full
      if (!report_only)
        sel <- ictal_component_weights(feat, min_ictal_gain_db = min_ictal_gain_db,
                                       topo_conc_max = topo_conc_max, line_frac_max = line_frac_max,
                                       ic_weight = ic_weight, out_strength = h2$out_strength,
                                       net_strength = h2$net_strength, leader_idx = li,
                                       h2_leader_alpha = h2_leader_alpha)
      # Record the graph on sel (and below on feat) in every mode.
      os_v <- pmax(as.numeric(h2$out_strength), 0)
      ns_v <- as.numeric(h2$net_strength)
      lead_pos <- if (length(li)) li[os_v >= stats::median(os_v) & ns_v > 0] else integer(0)
      sel$h2 <- list(out_strength = os_v, net_strength = ns_v,
                     candidates = cols, leaders = sel$cis[lead_pos],
                     segment = if (leader_mode || report_only) h2_segment else "onset",
                     n_windows = h2$n_windows, sfreq_used = h2$sfreq_used,
                     mean_h2 = h2$mean_h2, used_for_weights = !report_only)
      if (report_only) sel$h2_n_leaders <- length(lead_pos)
      # The reporting pass must leave the weights unchanged.
      if (report_only && !isTRUE(all.equal(sel$weight_full, w_before)))
        stop("h2_report altered the component weights -- it must not")
      logp("[H2] %s | %d of %d IC(s) | %s segment | %.0f Hz | %d window(s) | %s leader(s) | %.1f s%s%s",
           ic_weight, length(cols), length(sel$cis),
           if (leader_mode || report_only) h2_segment else "onset",
           h2$sfreq_used, h2$n_windows,
           if (is.na(sel$h2_n_leaders)) "-" else as.character(sel$h2_n_leaders),
           as.numeric(difftime(Sys.time(), t0, units = "secs")),
           if (report_only) " | REPORT ONLY, weights unchanged" else "",
           if (isTRUE(sel$h2_fallback)) " | DEGENERATE GRAPH, fell back to ictal_power" else "")
    }
  }
  # h2 columns, present whenever the graph was computed. They describe the leader
  # graph; the weights above already include its effect.
  if (!is.null(sel$h2)) {
    feat$h2_candidate    <- seq_len(nrow(feat)) %in% sel$h2$candidates
    feat$h2_leader       <- seq_len(nrow(feat)) %in% sel$h2$leaders
    feat$h2_out_strength <- NA_real_
    feat$h2_net_strength <- NA_real_
    feat$h2_out_strength[sel$h2$candidates] <- sel$h2$out_strength
    feat$h2_net_strength[sel$h2$candidates] <- sel$h2$net_strength
  }
  feat$artifact <- sel$artifact; feat$reason <- sel$reason
  feat$excess_power <- sel$E; feat$weight <- sel$weight_full; feat$major <- sel$major

  top <- head(order(sel$weight_full, decreasing = TRUE), 3)
  logp("[ICA] ncomp=%d (fit on %d samples) | artifacts %d | max ictal gain %.1f dB | %d IC(s) >= %.0f dB | %d IC(s) with ictal excess power%s",
       ica$ncomp, ica$n_samples, sum(sel$artifact), sel$max_gain_db, sel$n_ictal, min_ictal_gain_db, length(sel$cis),
       if (length(sel$cis)) sprintf(" (largest: %s)", paste(sprintf("IC%d %.0f%%", top, 100 * sel$weight_full[top]),
                                                         collapse = ", ")) else "")

  list(
    ica_result = list(S = S_sc, M = ica$M, W = ica$W),   # S on the screening window (for the plots)
    ica = ica, time_plot = time_screen,
    features = feat, excess_power = sel$E,
    keep = sel$major, cis = sel$cis, w = sel$w, ncomp = ica$ncomp,
    passed = sel$passed, max_ictal_gain_db = sel$max_gain_db, n_ictal = sel$n_ictal,
    min_ictal_gain_db = min_ictal_gain_db, selection_rule = "ictal_power",
    pca_var_expl = ica$pca_var_expl
  )
}

# Condition used to exclude a seizure (reported with its own status, not as an error)
seizure_excluded <- function(status, msg) {
  stop(structure(class = c("seizure_excluded", "error", "condition"),
                 list(message = msg, call = NULL, status = status)))
}

# ------------------------------------------------------------------------------
# 4. ICA figure savers
# ------------------------------------------------------------------------------

save_ica_component_summary <- function(scores, subject_code, condition, out_dir, tag = NULL) {
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  f <- scores$features
  f$component_f <- factor(f$component, levels = f$component)
  f$class <- ifelse(f$artifact, "artifact", ifelse(f$major, "major (>= 5% of excess power)",
             ifelse(f$weight > 0, "minor", "no excess")))
  fill_scale <- scale_fill_manual(values = c("artifact" = "gray40", "major (>= 5% of excess power)" = "#E15759",
                                             "minor" = "#F1A3A4", "no excess" = "gray80"), name = NULL)
  thm <- theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), legend.position = "top",
          plot.title = element_text(face = "bold"))
  p1 <- ggplot(f, aes(x = component_f, y = ictal_gain_db, fill = class)) +
    geom_col(color = "black", linewidth = 0.2) + fill_scale +
    geom_hline(yintercept = scores$min_ictal_gain_db, linetype = "dashed", color = "red3") +
    labs(title = sprintf("%s | %s | ictal gain (screening vs baseline, max of fast / broadband)", subject_code, condition),
         subtitle = sprintf("dashed = seizure gate (%.0f dB); max non-artifact gain %.1f dB -> %s", scores$min_ictal_gain_db,
                            scores$max_ictal_gain_db, if (isTRUE(scores$passed)) "localized" else "NO_ICTAL_CHANGE"),
         x = "ICA component", y = "Gain (dB)") + thm
  p2 <- ggplot(f, aes(x = component_f, y = weight, fill = class)) +
    geom_col(color = "black", linewidth = 0.2) + fill_scale +
    labs(title = "Share of the ictal excess power (weight in the map)", x = "ICA component", y = "Weight") + thm +
    theme(legend.position = "none")
  fname_tag <- sanitize_filename(if (!is.null(tag) && nzchar(tag)) tag else condition)
  ggsave(file.path(out_dir, paste0(subject_code, "_", fname_tag, "_ICA_component_scores.png")),
         arrangeGrob(p1, p2, ncol = 1), width = 12, height = 9, dpi = 200, bg = "white")
  invisible(f)
}

save_ica_loading_panels <- function(scores, electrode_table, subject_code, condition, out_dir,
                                    tag = NULL, retained_only = FALSE, ncol = 3) {
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  M <- as.matrix(scores$ica_result$M)
  keep <- as.logical(scores$keep)
  comp_idx <- seq_len(ncol(M))
  if (retained_only) comp_idx <- which(keep)
  if (length(comp_idx) == 0) { message("No loading components to plot for ", subject_code, " ", condition); return(invisible(NULL)) }
  elec_labels <- if (!is.null(electrode_table$Label)) electrode_table$Label else seq_len(nrow(M))
  df <- as.data.frame(M[, comp_idx, drop = FALSE])
  colnames(df) <- paste0("IC", comp_idx)
  df$electrode <- factor(elec_labels, levels = elec_labels)
  df_long <- tidyr::pivot_longer(df, cols = -electrode, names_to = "component", values_to = "loading")
  df_long$component <- factor(df_long$component, levels = paste0("IC", comp_idx))
  p <- ggplot(df_long, aes(x = electrode, y = loading)) +
    geom_col(fill = "gray50", color = "black", linewidth = 0.15) +
    facet_wrap(~ component, scales = "free_y", ncol = ncol) +
    labs(title = paste0(subject_code, " | ", condition, " | ",
                        ifelse(retained_only, "Retained component loadings", "All component loadings")),
         x = "Electrode", y = "Loading") +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6),
          strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", hjust = 0.5))
  fname_tag <- sanitize_filename(if (!is.null(tag) && nzchar(tag)) tag else condition)
  suffix <- ifelse(retained_only, "retained", "all")
  ggsave(file.path(out_dir, paste0(subject_code, "_", fname_tag, "_ICA_loadings_", suffix, ".png")),
         p, width = 14, height = max(6, ceiling(length(comp_idx) / ncol) * 2.6), dpi = 150, bg = "white",
         limitsize = FALSE)
  invisible(p)
}

save_ica_timecourse_strips <- function(scores, time, subject_code, condition, out_dir, tag = NULL,
                                       retained_only = FALSE, scale_method = c("sd", "maxabs"), spacing_mult = 3) {
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  scale_method <- match.arg(scale_method)
  S <- as.matrix(scores$ica_result$S)
  keep <- as.logical(scores$keep)
  comp_idx <- seq_len(ncol(S))
  if (retained_only) comp_idx <- which(keep)
  if (length(comp_idx) == 0) { message("No components to plot for ", subject_code, " ", condition); return(invisible(NULL)) }
  S_sub <- S[, comp_idx, drop = FALSE]
  for (j in seq_len(ncol(S_sub))) {
    x <- S_sub[, j]
    sc <- if (scale_method == "sd") stats::sd(x, na.rm = TRUE) else max(abs(x), na.rm = TRUE)
    if (!is.finite(sc) || sc <= 0) sc <- 1
    S_sub[, j] <- x / sc
  }
  n_comp <- ncol(S_sub)
  offsets <- rev(seq_len(n_comp)) * spacing_mult
  df_long <- dplyr::bind_rows(lapply(seq_len(n_comp), function(j) {
    data.frame(time = time, value = S_sub[, j] + offsets[j], component = paste0("IC", comp_idx[j]), y_center = offsets[j])
  }))
  y_lab_df <- data.frame(component = paste0("IC", comp_idx), y_center = offsets)
  p <- ggplot(df_long, aes(x = time, y = value, group = component)) +
    geom_line(linewidth = 0.3, color = "black") +
    geom_hline(data = y_lab_df, aes(yintercept = y_center), linewidth = 0.15, color = "gray75") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red3", linewidth = 0.3) +
    scale_y_continuous(breaks = y_lab_df$y_center, labels = y_lab_df$component) +
    labs(title = paste0(subject_code, " | ", condition, " | ",
                        ifelse(retained_only, "Retained ICA components", "All ICA components")),
         subtitle = "ICA traces (dashed = t0)", x = "Time (s)", y = "Component") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), axis.text.y = element_text(face = "bold"))
  fname_tag <- sanitize_filename(if (!is.null(tag) && nzchar(tag)) tag else condition)
  suffix <- ifelse(retained_only, "retained", "all")
  ggsave(file.path(out_dir, paste0(subject_code, "_", fname_tag, "_ICA_timecourses_", suffix, "_strip.png")),
         p, width = 12, height = max(6, 0.45 * n_comp + 2), dpi = 150, bg = "white", limitsize = FALSE)
  invisible(p)
}

# ------------------------------------------------------------------------------
# 5. Python bridge helpers
# ------------------------------------------------------------------------------

check_python_bridge <- function() {
  needed <- c("run_seeg_forward_sloreta", "save_source_volume_nifti", "ensure_bem_surfaces",
              "configure_freesurfer", "read_source_grid", "tkr_to_scanner_matrix")
  missing <- needed[!vapply(needed, exists, logical(1))]
  if (length(missing) > 0) {
    stop("Python functions not found in R session: ", paste(missing, collapse = ", "),
         "\nDid you run reticulate::source_python('mne_seeg_pipeline_volume.py')?")
  }
  invisible(TRUE)
}

make_ch_pos_list <- function(electrode_table) {
  setNames(
    lapply(seq_len(nrow(electrode_table)), function(i) {
      as.numeric(c(electrode_table$Coord_x[i], electrode_table$Coord_y[i], electrode_table$Coord_z[i]))
    }),
    as.character(electrode_table$Label)
  )
}

# 4x4 (mm) matrix mapping FreeSurfer surface RAS (tkr) -> scanner RAS of T1.mgz
get_tkr2scanner <- function(t1_path) {
  if (is.null(t1_path) || is.na(t1_path) || !file.exists(t1_path)) return(NULL)
  m <- tryCatch(tkr_to_scanner_matrix(t1_path), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  matrix(as.numeric(m), nrow = 4, byrow = FALSE)
}

# ------------------------------------------------------------------------------
# 6. sLORETA volume source map for the retained ICs (ONE python call)
# ------------------------------------------------------------------------------

sloreta_volume_source_map <- function(
    subject_code,
    condition,
    electrode_table,
    ica_result,
    cis,
    w,
    fs_subject,
    subjects_dir,
    sfreq,
    cache_dir,
    forward_kind = "infinite",
    vol_pos_mm = 2.0,
    mindist_mm = 0.0,
    conductivity = c(0.3, 0.006, 0.3),
    sigma_infinite = 0.33,
    openmeeg_ico = 3,
    openmeeg_chunk = 4000,
    openmeeg_layers = "auto",
    openmeeg_fallback = "infinite",
    snr = 3.0,
    method = "sLORETA",
    # Inverse estimator. NULL uses MNE's own `method`.
    #   "sLORETA_block"    Pascual-Marqui 2002, the 3x3 resolution block inverted.
    #                      Exact for a noise-free point source.
    #   "sLORETA_trace"    what MNE's method="sLORETA" computes.
    #   "sLORETA_compwise" each orientation component standardized separately.
    #   "dipole_scan"      goodness of fit of the best single dipole per grid point.
    #   "MNE"              weighted minimum norm, vector magnitude.
    inverse_method = NULL,
    also_estimators = character(0),   # extra estimators on the same gain/cov/lambda2
    depth = NULL,                     # make_inverse_operator depth weighting; NULL = none
    noise_cov_kind = "identity",
    baseline_data = NULL,             # electrodes x time, same electrodes/units as the topographies
    lambda_data = NULL,               # electrodes x time of the localized window (lambda_method = "data_discrepancy")
    cov_method = "ledoit_wolf",
    lambda_method = "fixed",
    topo_scale = NULL,                # per-column factor: sqrt(ictal excess power) of each IC
    coverage_mode = c("distance", "sensitivity"),
    coverage_mm = 25,                 # "distance": covered if within this distance of any contact
    coverage_min = 0.05,              # "sensitivity": covered if lead-field norm >= this fraction of the max
    restrict_to_coverage = TRUE,
    p_source_top = 0.01,
    major_frac = 0.05,                # per-IC maps are kept (rds) for ICs with at least this weight
    cache_forward = TRUE,
    cache_inverse = FALSE,
    overwrite_cache = FALSE,
    n_jobs = 1
) {
  check_python_bridge()
  t_sl <- Sys.time()
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

  ch_names <- as.character(electrode_table$Label)
  ch_pos <- make_ch_pos_list(electrode_table)

  topo_mat <- as.matrix(ica_result$M[, cis, drop = FALSE])       # n_channels x n_cis
  if (!is.null(topo_scale)) topo_mat <- sweep(topo_mat, 2, as.numeric(topo_scale)[seq_along(cis)], "*")
  rownames(topo_mat) <- ch_names
  if (identical(noise_cov_kind, "baseline") && is.null(baseline_data)) {
    logp("[SLORETA-VOL] no baseline data available: falling back to the identity noise covariance")
    noise_cov_kind <- "identity"
  }
  if (lambda_method %in% c("discrepancy", "data_discrepancy") && !identical(noise_cov_kind, "baseline")) lambda_method <- "fixed"
  if (identical(lambda_method, "data_discrepancy") && is.null(lambda_data)) {
    logp("[SLORETA-VOL] lambda_method = data_discrepancy but no onset data passed: using fixed lambda2 = 1/snr^2")
    lambda_method <- "fixed"
  }

  logp("[SLORETA-VOL] %s | %s | forward=%s | grid=%.1f mm | %d channels | %d ICs (cis=%s) | weights=%s",
       subject_code, condition, forward_kind, vol_pos_mm, length(ch_names), length(cis),
       paste(cis, collapse = ","), paste(sprintf("%.3f", w), collapse = ","))

  res <- run_seeg_forward_sloreta(
    subject = fs_subject,
    subjects_dir = subjects_dir,
    work_dir = cache_dir,
    sfreq = as.numeric(sfreq),
    ch_names = ch_names,
    ch_pos = ch_pos,
    data = topo_mat,
    out_prefix = NULL,
    cache_tag = subject_code,
    src_kind = "volume",
    vol_pos_mm = as.numeric(vol_pos_mm),
    mindist_mm = as.numeric(mindist_mm),
    forward_kind = forward_kind,
    conductivity = as.numeric(conductivity),
    sigma_infinite = as.numeric(sigma_infinite),
    openmeeg_ico = as.integer(openmeeg_ico),
    openmeeg_chunk = as.integer(openmeeg_chunk),
    openmeeg_layers = if (is.numeric(openmeeg_layers)) as.integer(openmeeg_layers) else as.character(openmeeg_layers),
    openmeeg_fallback = if (is.null(openmeeg_fallback) || identical(openmeeg_fallback, "none")) NULL else as.character(openmeeg_fallback),
    do_inverse = TRUE,
    cache_forward = isTRUE(cache_forward),
    cache_inverse = isTRUE(cache_inverse) && !identical(noise_cov_kind, "baseline"),
    method = method,
    inverse_method = if (is.null(inverse_method)) NULL else as.character(inverse_method),
    also_estimators = as.character(also_estimators),
    snr = as.numeric(snr),
    noise_cov_kind = noise_cov_kind,
    baseline_data = if (is.null(baseline_data)) NULL else as.matrix(baseline_data),
    cov_method = cov_method,
    lambda_method = lambda_method,
    depth = depth,
    lambda_data = if (is.null(lambda_data)) NULL else as.matrix(lambda_data),
    overwrite = isTRUE(overwrite_cache),
    verbose = "ERROR",
    n_jobs = as.integer(n_jobs)
  )

  mag_mat <- as.matrix(res$mag_cols)                 # n_sources x n_cis
  if (ncol(mag_mat) != length(cis)) stop("Python returned ", ncol(mag_mat), " columns for ", length(cis), " ICs")
  rr_mm <- as.matrix(res$rr_m) * 1000
  vertices <- as.integer(res$vertices)
  colnames(mag_mat) <- paste0("IC", cis)

  # ---- combine ICs: root-sum-square = sLORETA source power of the weighted components ----
  # (each topography was scaled by the square root of its weight, and independent components' powers add)
  combine_ics <- function(M, method_name = "") {
    M <- as.matrix(M)
    # A dipole-scan map is a goodness-of-fit fraction, not an amplitude, so
    # powers do not add: take the largest fit across the leaders instead.
    if (identical(method_name, "dipole_scan")) apply(M, 1, max) else sqrt(rowSums(M^2))
  }
  mag <- combine_ics(mag_mat)
  mag_norm <- norm01(mag)

  # Every estimator computed in the same python call, combined by the same rule,
  # so the maps differ only by estimator.
  mag_by_method <- NULL
  if (!is.null(res$mag_cols_by_method) && length(res$mag_cols_by_method)) {
    nm <- names(res$mag_cols_by_method)
    mag_by_method <- lapply(nm, function(k) {
      g <- combine_ics(res$mag_cols_by_method[[k]], k)
      list(mag = g, mag_norm = norm01(g))
    })
    names(mag_by_method) <- nm
  }
  ic_major <- which(w >= major_frac)

  # Implant coverage. Lead-field norms fall off as ~1/r^2, so a fraction of the
  # maximum only flags the few sources next to a contact; "distance" uses the
  # distance to the nearest contact instead. The sensitivity map is saved either way.
  coverage_mode <- match.arg(coverage_mode)
  sensitivity <- as.numeric(res$sensitivity)
  elec_xyz <- as.matrix(electrode_table[, c("Coord_x", "Coord_y", "Coord_z")])
  dist_contact <- if (requireNamespace("FNN", quietly = TRUE)) as.numeric(FNN::get.knnx(elec_xyz, rr_mm, k = 1)$nn.dist) else nn_dist_mm(rr_mm, elec_xyz)
  covered <- if (coverage_mode == "distance") dist_contact <= coverage_mm else (is.finite(sensitivity) & sensitivity >= coverage_min)
  if (!any(covered)) { covered[] <- TRUE; logp("[SLORETA-VOL] coverage criterion excluded every source; ignoring it") }
  mag_sel <- mag
  if (isTRUE(restrict_to_coverage)) mag_sel[!covered] <- -Inf

  if (!is.null(p_source_top) && is.finite(p_source_top) && p_source_top > 0 && p_source_top < 1) {
    thr_source <- as.numeric(stats::quantile(mag_sel[is.finite(mag_sel)], 1 - p_source_top, na.rm = TRUE))
    top_source <- is.finite(mag_sel) & mag_sel >= thr_source
  } else {
    thr_source <- NA_real_
    top_source <- rep(FALSE, length(mag))
  }

  peak_idx <- which.max(mag_sel)
  top_centroid <- if (any(top_source)) centroid3(rr_mm[top_source, , drop = FALSE]) else rep(NA_real_, 3)

  logp("[SLORETA-VOL] %s | %s | forward used=%s%s | n_sources=%d (covered %.0f%%) | cov=%s (%s) | lambda2=%s (%s%s) | top sources=%d (p=%.3f) | peak tkr=(%.1f, %.1f, %.1f) | %.1f s",
       subject_code, condition, res$forward_kind,
       if (!is.null(res$openmeeg_layers)) paste0(" [", res$openmeeg_layers, " shells]") else "",
       length(mag), 100 * mean(covered), res$noise_cov_kind, if (is.null(res$cov_method)) "-" else res$cov_method,
       paste(sprintf("%.3g", as.numeric(res$lambda2_cols)), collapse = "/"),
       res$lambda_method,
       if (!is.null(res$gcv) && !is.null(res$gcv$whitened_snr) && identical(res$lambda_method, "data_discrepancy"))
         sprintf(", onset whitened SNR %.2f%s", as.numeric(res$gcv$whitened_snr),
                 if (isTRUE(as.logical(res$gcv$fell_back))) ", SNR < 1 -> fixed 1/snr^2" else "") else "",
       sum(top_source), p_source_top, rr_mm[peak_idx, 1], rr_mm[peak_idx, 2], rr_mm[peak_idx, 3],
       as.numeric(difftime(Sys.time(), t_sl, units = "secs")))

  list(
    mag = mag,
    mag_norm = mag_norm,
    mag_by_method = mag_by_method,
    inverse_method = if (is.null(res$inverse_method)) as.character(method) else as.character(res$inverse_method),
    estimators = if (is.null(res$estimators)) NULL else as.character(res$estimators),
    lambda2_rank = if (is.null(res$lambda2_info)) NA_integer_ else as.integer(res$lambda2_info$rank),
    mag_ic = apply(mag_mat[, ic_major, drop = FALSE], 2, norm01),   # 0..1 maps of the major ICs only
    ic_major = cis[ic_major],
    rr_mm = rr_mm,                       # tkr / surface RAS, mm
    vertices = vertices,
    n_sources = length(mag),
    top_source = top_source,
    source_threshold = thr_source,
    p_source_top = p_source_top,
    peak_index = peak_idx,
    peak_xyz_mm = as.numeric(rr_mm[peak_idx, ]),
    top_centroid_mm = as.numeric(top_centroid),
    cis = cis,
    weights = w,
    forward_kind = res$forward_kind,
    forward_kind_requested = res$forward_kind_requested,
    openmeeg_layers = res$openmeeg_layers,
    cov_method_used = res$cov_method,
    src_path = res$src,
    fwd_path = res$fwd,
    inv_path = res$inv,
    lambda2 = res$lambda2,
    lambda2_cols = as.numeric(res$lambda2_cols),
    lambda_method = res$lambda_method,
    lambda_fell_back = if (!is.null(res$gcv) && !is.null(res$gcv$fell_back)) as.logical(res$gcv$fell_back) else NULL,
    whitened_snr = if (!is.null(res$gcv) && !is.null(res$gcv$whitened_snr)) as.numeric(res$gcv$whitened_snr) else NULL,
    noise_cov_kind = res$noise_cov_kind,
    sensitivity = sensitivity,
    dist_to_contact_mm = dist_contact,
    covered = covered,
    coverage_mode = coverage_mode,
    coverage_frac = mean(covered),
    top_in_coverage_frac = if (any(top_source)) mean(covered[top_source]) else NA_real_,
    ch_names = ch_names,
    electrode_xyz = as.matrix(electrode_table[, c("Coord_x", "Coord_y", "Coord_z")]),
    electrode_ids = electrode_table$Electrode,
    params = list(forward_kind = forward_kind, vol_pos_mm = vol_pos_mm, mindist_mm = mindist_mm,
                  conductivity = conductivity, sigma_infinite = sigma_infinite,
                  openmeeg_ico = openmeeg_ico, snr = snr, method = method,
                  noise_cov_kind = res$noise_cov_kind, cov_method = cov_method, lambda_method = res$lambda_method,
                  coverage_mode = coverage_mode, coverage_mm = coverage_mm, coverage_min = coverage_min,
                  restrict_to_coverage = restrict_to_coverage,
                  p_source_top = p_source_top, combination = "root_sum_square")
  )
}

# ------------------------------------------------------------------------------
# 7. Volume export (NIfTI) and source table
# ------------------------------------------------------------------------------

save_source_volume <- function(values, src_path, vertices, out_path, fs_subject, subjects_dir,
                               t1_path = NULL, t1_resolution = FALSE, interpolation = "linear") {
  check_python_bridge()
  r <- save_source_volume_nifti(
    values = as.numeric(values),
    src_path = src_path,
    out_path = out_path,
    vertices = as.integer(vertices),
    subject = fs_subject,
    subjects_dir = subjects_dir,
    t1_path = t1_path,
    t1_resolution = isTRUE(t1_resolution),
    interpolation = interpolation,
    dest = "mri"
  )
  invisible(r)
}

build_source_table <- function(source_map, tkr2scanner = NULL) {
  rr <- source_map$rr_mm
  df <- data.frame(
    source_index = seq_len(nrow(rr)),
    vertex = source_map$vertices,
    x_tkr_mm = rr[, 1], y_tkr_mm = rr[, 2], z_tkr_mm = rr[, 3],
    stringsAsFactors = FALSE
  )
  if (!is.null(tkr2scanner)) {
    sc <- apply_affine_mm(rr, tkr2scanner)
    df$x_scanner_mm <- sc[, 1]; df$y_scanner_mm <- sc[, 2]; df$z_scanner_mm <- sc[, 3]
  }
  df$magnitude <- source_map$mag
  df$magnitude_norm <- source_map$mag_norm
  df$top_source <- source_map$top_source
  df
}

# ------------------------------------------------------------------------------
# 8. Headless 3-view projection figure (no rgl / OpenGL needed)
# ------------------------------------------------------------------------------

save_source_map_projection_png <- function(
    rr_mm, mag_norm, top_source, out_png,
    electrode_xyz = NULL, soz_xyz = NULL,
    title = "", max_bg_points = 25000, point_size = 1.6, seed = 1
) {
  rr_mm <- as.matrix(rr_mm)
  df <- data.frame(x = rr_mm[, 1], y = rr_mm[, 2], z = rr_mm[, 3],
                   mag = as.numeric(mag_norm), top = as.logical(top_source))
  bg <- df[!df$top, , drop = FALSE]
  if (nrow(bg) > max_bg_points) { set.seed(seed); bg <- bg[sample.int(nrow(bg), max_bg_points), , drop = FALSE] }
  bg <- bg[order(bg$mag), , drop = FALSE]
  fg <- df[df$top, , drop = FALSE]
  fg <- fg[order(fg$mag), , drop = FALSE]
  edf <- if (!is.null(electrode_xyz) && nrow(electrode_xyz) > 0)
    data.frame(x = electrode_xyz[, 1], y = electrode_xyz[, 2], z = electrode_xyz[, 3]) else NULL
  sdf <- if (!is.null(soz_xyz) && nrow(soz_xyz) > 0)
    data.frame(x = soz_xyz[, 1], y = soz_xyz[, 2], z = soz_xyz[, 3]) else NULL

  views <- list(`axial (x-y)` = c("x", "y"), `coronal (x-z)` = c("x", "z"), `sagittal (y-z)` = c("y", "z"))
  plots <- lapply(names(views), function(vn) {
    ax <- views[[vn]]
    p <- ggplot() +
      geom_point(data = bg, aes(x = .data[[ax[1]]], y = .data[[ax[2]]], color = mag), size = 0.5, alpha = 0.6) +
      geom_point(data = fg, aes(x = .data[[ax[1]]], y = .data[[ax[2]]], fill = mag),
                 shape = 21, color = "black", size = point_size, stroke = 0.25) +
      scale_color_gradient(low = "gray92", high = "gray35", limits = c(0, 1), guide = "none") +
      scale_fill_viridis_c(option = "inferno", limits = c(0, 1), name = "norm.\nmagnitude") +
      coord_equal() + theme_minimal(base_size = 11) +
      labs(title = vn, x = paste0(ax[1], " (mm)"), y = paste0(ax[2], " (mm)"))
    if (!is.null(edf)) p <- p + geom_point(data = edf, aes(x = .data[[ax[1]]], y = .data[[ax[2]]]),
                                            shape = 17, size = 1.3, color = "black", alpha = 0.7)
    if (!is.null(sdf)) p <- p + geom_point(data = sdf, aes(x = .data[[ax[1]]], y = .data[[ax[2]]]),
                                            shape = 1, size = 3.2, color = "red3", stroke = 0.9)
    p
  })
  g <- gridExtra::arrangeGrob(grobs = plots, ncol = 3, top = grid::textGrob(title, gp = grid::gpar(fontface = "bold", fontsize = 13)))
  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  ggsave(out_png, g, width = 16, height = 5.8, dpi = 170, bg = "white")
  invisible(out_png)
}

# Optional interactive rgl view (never called in batch mode)
plot_source_map_rgl <- function(source_map, title = "") {
  if (!requireNamespace("rgl", quietly = TRUE)) stop("rgl not installed")
  rr <- source_map$rr_mm; top <- source_map$top_source
  rgl::open3d(); rgl::bg3d("white")
  rgl::points3d(rr[!top, 1], rr[!top, 2], rr[!top, 3], color = "gray85", size = 2)
  if (any(top)) rgl::points3d(rr[top, 1], rr[top, 2], rr[top, 3], color = "red3", size = 6)
  if (!is.null(source_map$electrode_xyz)) rgl::points3d(source_map$electrode_xyz, color = "black", size = 5)
  rgl::title3d(main = title, xlab = "X mm", ylab = "Y mm", zlab = "Z mm")
  invisible(NULL)
}

# ------------------------------------------------------------------------------
# 9. Optional validation against a resection mask (NIfTI)
# ------------------------------------------------------------------------------

get_nifti_affine <- function(nii) {
  scode <- nii@sform_code
  if (!is.null(scode) && scode > 0) {
    A <- rbind(nii@srow_x, nii@srow_y, nii@srow_z, c(0, 0, 0, 1))
  } else {
    pix <- nii@pixdim[2:4]
    A <- diag(c(pix, 1))
    warning("No sform found; using approximate affine from pixdim.")
  }
  as.matrix(A)
}

mask_world_mm <- function(nii, keep_every = 1L) {
  arr <- as.array(nii)
  A <- get_nifti_affine(nii)
  idx <- which(arr > 0, arr.ind = TRUE)
  if (keep_every > 1 && nrow(idx) > 0) idx <- idx[seq(1, nrow(idx), by = keep_every), , drop = FALSE]
  if (nrow(idx) == 0) return(matrix(numeric(0), ncol = 3))
  apply_affine_mm(idx - 1, A)                    # 0-based voxel -> world
}

mask_to_volume_footprint <- function(mask_path, source_rr_mm, radius_mm = NULL) {
  nii <- oro.nifti::readNIfTI(mask_path, reorient = FALSE)
  arr <- as.array(nii)
  A <- get_nifti_affine(nii)
  source_rr_mm <- as.matrix(source_rr_mm)
  vox0 <- apply_affine_mm(source_rr_mm, solve(A))
  vox_idx <- round(vox0) + 1L
  dim_arr <- dim(arr)
  in_bounds <- vox_idx[, 1] >= 1 & vox_idx[, 1] <= dim_arr[1] &
    vox_idx[, 2] >= 1 & vox_idx[, 2] <= dim_arr[2] &
    vox_idx[, 3] >= 1 & vox_idx[, 3] <= dim_arr[3]
  in_mask <- rep(FALSE, nrow(source_rr_mm))
  if (any(in_bounds)) in_mask[in_bounds] <- arr[vox_idx[in_bounds, , drop = FALSE]] > 0
  world <- mask_world_mm(nii)
  if (!is.null(radius_mm) && is.finite(radius_mm) && radius_mm > 0 && nrow(world) > 0) {
    d <- if (requireNamespace("FNN", quietly = TRUE)) as.numeric(FNN::get.knnx(world, source_rr_mm, k = 1)$nn.dist)
         else nn_dist_mm(source_rr_mm, world)
    in_mask <- in_mask | (d <= radius_mm)
  }
  list(resect_on_volume = in_mask, world_mm = world, pixdim = nii@pixdim[2:4], affine = A)
}

dice_volume <- function(A, B) { inter <- sum(A & B); den <- sum(A) + sum(B); if (den == 0) NA_real_ else 2 * inter / den }
jaccard_volume <- function(A, B) { inter <- sum(A & B); uni <- sum(A | B); if (uni == 0) NA_real_ else inter / uni }

volume_confusion_metrics <- function(pred, truth) {
  pred <- as.logical(pred); truth <- as.logical(truth)
  TP <- sum(pred & truth); FP <- sum(pred & !truth); FN <- sum(!pred & truth); TN <- sum(!pred & !truth)
  N <- TP + FP + FN + TN
  sens <- if ((TP + FN) > 0) TP / (TP + FN) else NA_real_
  spec <- if ((TN + FP) > 0) TN / (TN + FP) else NA_real_
  prec <- if ((TP + FP) > 0) TP / (TP + FP) else NA_real_
  f1 <- if (is.finite(prec) && is.finite(sens) && (prec + sens) > 0) 2 * prec * sens / (prec + sens) else NA_real_
  list(TP = TP, FP = FP, FN = FN, TN = TN, N = N,
       percent_overlap_pred = if ((TP + FP) > 0) 100 * TP / (TP + FP) else NA_real_,
       percent_overlap_truth = if ((TP + FN) > 0) 100 * TP / (TP + FN) else NA_real_,
       accuracy = if (N > 0) (TP + TN) / N else NA_real_,
       sensitivity = sens, specificity = spec, precision = prec, f1 = f1,
       balanced_accuracy = if (is.finite(sens) && is.finite(spec)) 0.5 * (sens + spec) else NA_real_)
}

# Compare the top-source footprint with a resection mask.
#   mask_space = "scanner": mask NIfTI sform is scanner RAS (usual for masks drawn on
#                the T1); sources are moved from tkr to scanner RAS via tkr2scanner.
#   mask_space = "tkr":     compare tkr coordinates directly.
validate_source_map_against_mask <- function(source_map, mask_path, tkr2scanner = NULL,
                                             mask_space = c("scanner", "tkr"), radius_mm = 2.5) {
  mask_space <- match.arg(mask_space)
  if (!requireNamespace("oro.nifti", quietly = TRUE)) stop("oro.nifti is required for mask validation")
  rr <- source_map$rr_mm
  if (mask_space == "scanner") {
    if (is.null(tkr2scanner)) { warning("No tkr2scanner matrix; falling back to mask_space='tkr'"); mask_space <- "tkr" }
    else rr <- apply_affine_mm(rr, tkr2scanner)
  }
  foot <- mask_to_volume_footprint(mask_path, rr, radius_mm = radius_mm)
  resect <- foot$resect_on_volume
  pred <- source_map$top_source
  cm <- volume_confusion_metrics(pred, resect)
  peak_xyz <- rr[source_map$peak_index, , drop = FALSE]
  peak_dist <- if (nrow(foot$world_mm) > 0) nn_dist_mm(peak_xyz, foot$world_mm) else NA_real_
  c_mask <- if (nrow(foot$world_mm) > 0) centroid3(foot$world_mm) else rep(NA_real_, 3)
  c_pred <- if (any(pred)) centroid3(rr[pred, , drop = FALSE]) else rep(NA_real_, 3)
  logp("[VALIDATE] mask=%s | space=%s | resect sources=%d/%d | Dice=%.3f | peak-to-mask=%.1f mm",
       basename(mask_path), mask_space, sum(resect), length(resect), dice_volume(pred, resect), peak_dist)
  if (sum(resect) == 0) warning("No source points intersect the resection mask (coordinate mismatch or radius too small?)")
  list(mask_space = mask_space, resect_on_volume = resect, pred_on_volume = pred,
       dice = dice_volume(pred, resect), jaccard = jaccard_volume(pred, resect),
       peak_dist_mm = as.numeric(peak_dist),
       centroid_dist_mm = sqrt(sum((c_mask - c_pred)^2)),
       confusion = cm, n_mask_voxels = nrow(foot$world_mm), pixdim = foot$pixdim)
}

# ------------------------------------------------------------------------------
# 10. SOZ-contact based metrics (for patients without a resection mask)
# ------------------------------------------------------------------------------

soz_metrics <- function(source_map, electrode_table_full, soz_str, within_mm = 10) {
  soz_ids <- parse_svec_safe(soz_str)
  if (length(soz_ids) == 0) return(NULL)
  et <- electrode_table_full[electrode_table_full$Electrode %in% soz_ids, , drop = FALSE]
  et <- et[is.finite(et$Coord_x) & !(et$Coord_x == 0 & et$Coord_y == 0 & et$Coord_z == 0), , drop = FALSE]
  if (nrow(et) == 0) return(NULL)
  soz_xyz <- as.matrix(et[, c("Coord_x", "Coord_y", "Coord_z")])
  rr <- source_map$rr_mm
  top <- source_map$top_source
  d_top <- nn_dist_mm(rr[top, , drop = FALSE], soz_xyz)
  list(
    soz_electrodes = to_svec(et$Electrode),
    n_soz_contacts = nrow(et),
    soz_xyz = soz_xyz,
    peak_to_soz_mm = as.numeric(nn_dist_mm(rr[source_map$peak_index, , drop = FALSE], soz_xyz)),
    centroid_to_soz_mm = if (any(top)) as.numeric(nn_dist_mm(matrix(source_map$top_centroid_mm, nrow = 1), soz_xyz)) else NA_real_,
    frac_top_within = if (any(top)) mean(d_top <= within_mm) else NA_real_,
    within_mm = within_mm
  )
}

# ------------------------------------------------------------------------------
# 11. Main pipeline: one subject x one condition (seizure)
# ------------------------------------------------------------------------------

run_seeg_ica_sloreta_volume_pipeline <- function(
    project_name,
    subject_code,
    epoch_name,
    condition,
    load_electrodes,
    fs_info,                              # from get_fs_subject_info()
    time_window = c(-2, 2),               # ONSET / analysis window (s, relative to seizure onset): what is localized
    screen_post_sec = 10,                 # screening window = onset window extended by this many s after its end
    screen_window = NULL,                 # explicit screening window (overrides screen_post_sec)
    baseline_window = NULL,               # NULL -> c(time_window[1] - baseline_duration, time_window[1])
    baseline_duration = 10,               # required: the ictal gains and the noise covariance come from it
    ica_window = NULL,                    # NULL -> union of baseline, onset and screening windows
    reference_name = "car",
    out_dir = getwd(),
    cache_dir = NULL,
    out_tag = NULL,
    # forward / inverse
    forward_kind = "openmeeg",
    vol_pos_mm = 3.0,
    mindist_mm = 2.0,
    conductivity = c(0.3, 0.006, 0.3),
    ic_weight = "ictal_power", h2_target_hz = 500, h2_max_lag_ms = 100, h2_nbins = 16,
    h2_leader_k = 8, h2_segment = "ica", h2_leader_alpha = 0.5, h2_report = TRUE,
    sigma_infinite = 0.33,
    openmeeg_ico = 3,
    openmeeg_chunk = 4000,
    openmeeg_layers = "auto",
    openmeeg_fallback = "infinite",
    snr = 3.0,
    noise_cov_kind = "baseline",
    cov_method = "ledoit_wolf",
    lambda_method = "data_discrepancy",
    inverse_method = NULL,              # see sloreta_volume_source_map
    also_estimators = character(0),
    depth = NULL,
    coverage_mode = "distance",
    coverage_mm = 25,
    coverage_min = 0.05,
    restrict_to_coverage = TRUE,
    cache_forward = TRUE,
    cache_inverse = FALSE,
    # thresholding
    p_source_top = 0.01,
    # ICA / ictal weighting
    pca_var = 0.99,
    max_ncomp = NULL,
    ica_highpass_hz = 1,       # 1 Hz high-pass before ICA (0/NULL disables)
    min_ncomp_frac = 0.1,      # component floor as a fraction of the contacts
    min_ncomp = 2,
    fast_band = c(13, 140),
    line_freq = 60,
    min_ictal_gain_db = 3,                # seizure gate: some non-artifact IC must at least double its power
    artifact_topo_conc_max = 0.5,         # single-contact artifact: one contact holds > this share of |loading|
    artifact_line_frac_max = 0.5,         # line-noise artifact: share of 50-70 Hz power at the line frequency
    # outputs
    save_nifti = TRUE,
    t1_resolution = TRUE,
    save_plots = TRUE,
    # optional validation / SOZ
    mask_path = NULL,
    mask_space = "scanner",
    mask_radius_mm = 2.5,
    soz_electrodes = NULL,
    soz_within_mm = 10,
    overwrite_sloreta_cache = FALSE,
    n_jobs = 1
) {
  t_start <- Sys.time()
  tag <- if (!is.null(out_tag) && nzchar(out_tag)) out_tag else condition
  ftag <- sanitize_filename(tag)
  fbase <- function(suffix) file.path(out_dir, paste0(subject_code, "_", ftag, "_", suffix))
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  if (is.null(cache_dir) || !nzchar(cache_dir)) cache_dir <- file.path(out_dir, "cache", subject_code)
  mne_cache_dir <- file.path(cache_dir, "mne")
  dir.create(mne_cache_dir, recursive = TRUE, showWarnings = FALSE)

  logp("[PIPELINE-VOL] %s | %s | start @ %s", subject_code, condition, format(t_start, "%H:%M:%S"))

  # ---- 0. windows ----
  tw <- as.numeric(time_window)
  sw <- if (is.null(screen_window)) c(tw[1], tw[2] + max(0, as.numeric(screen_post_sec))) else as.numeric(screen_window)
  bw <- if (is.null(baseline_window)) c(tw[1] - as.numeric(baseline_duration), tw[1]) else as.numeric(baseline_window)
  iw <- if (is.null(ica_window)) range(c(tw, sw, bw)) else as.numeric(ica_window)
  load_window <- range(c(tw, sw, bw, iw))

  # ---- 1. data (one load, then slices) ----
  d <- load_rave_epoch_matrix(project_name = project_name, subject_code = subject_code, epoch_name = epoch_name,
                              condition = condition, load_electrodes = load_electrodes,
                              time_window = load_window, reference_name = reference_name)
  slice <- function(win) {
    sel <- d$time >= win[1] & d$time <= win[2]
    list(X = d$electrodes_by_time[, sel, drop = FALSE], time = d$time[sel])
  }
  on <- slice(tw); sc <- slice(sw); ic <- slice(iw); ba <- slice(bw)
  if (ncol(sc$X) < ncol(on$X)) { sc <- on; sw <- tw }
  logp("[PIPELINE-VOL] %s | %s | loaded %d electrodes | fs=%.1f Hz | onset %s..%s s (%d) | screening %s..%s s (%d) | ICA %s..%s s (%d) | baseline %s..%s s (%d)",
       subject_code, condition, nrow(d$electrodes_by_time), d$fs, tw[1], tw[2], ncol(on$X), sw[1], sw[2], ncol(sc$X),
       iw[1], iw[2], ncol(ic$X), bw[1], bw[2], ncol(ba$X))
  if (ncol(ba$X) < 2 * d$fs) seizure_excluded("NO_BASELINE", sprintf("baseline %s..%s s has %.1f s of data (< 2 s)", bw[1], bw[2], ncol(ba$X) / d$fs))

  # ---- 2. ICA + ictal weighting ----
  s <- run_ica_and_select(
    X_ica = ic$X, X_onset = on$X, X_base = ba$X, X_screen = sc$X, fs = d$fs, time_screen = sc$time,
    pca_var = pca_var, max_ncomp = max_ncomp, min_ncomp = min_ncomp,
    ica_highpass_hz = ica_highpass_hz, min_ncomp_frac = min_ncomp_frac,
    fast_band = fast_band, line_freq = line_freq, min_ictal_gain_db = min_ictal_gain_db,
    topo_conc_max = artifact_topo_conc_max, line_frac_max = artifact_line_frac_max,
    ic_weight = ic_weight, h2_target_hz = h2_target_hz, h2_max_lag_ms = h2_max_lag_ms,
    h2_nbins = h2_nbins, h2_leader_k = h2_leader_k, h2_segment = h2_segment,
    h2_leader_alpha = h2_leader_alpha, h2_report = h2_report
  )
  files <- list()
  files$ic_features_csv <- fbase("IC_features.csv")
  write.csv(s$features, files$ic_features_csv, row.names = FALSE)
  if (isTRUE(save_plots)) {
    save_ica_component_summary(s, subject_code, condition, out_dir, tag = tag)
    save_ica_timecourse_strips(s, s$time_plot, subject_code, condition, out_dir, tag = tag, retained_only = FALSE)
    save_ica_loading_panels(s, d$electrode_table, subject_code, condition, out_dir, tag = tag, retained_only = FALSE)
    if (any(s$keep)) {
      save_ica_timecourse_strips(s, s$time_plot, subject_code, condition, out_dir, tag = tag, retained_only = TRUE)
      save_ica_loading_panels(s, d$electrode_table, subject_code, condition, out_dir, tag = tag, retained_only = TRUE)
    }
  }
  if (!isTRUE(s$passed)) {
    seizure_excluded("NO_ICTAL_CHANGE", sprintf(
      "no non-artifact IC reaches %.0f dB ictal gain (max %.1f dB): no ictal change between baseline %s..%s s and %s..%s s; check the onset time of this epoch",
      min_ictal_gain_db, s$max_ictal_gain_db, bw[1], bw[2], sw[1], sw[2]))
  }

  # ---- 3. sLORETA volume map ----
  # Topographies are scaled by the square root of each component's WEIGHT, so
  # the root-sum-square of the per-IC maps is the source power implied by that
  # weighting. Under ic_weight = "ictal_power" the weights are E_k / sum(E_k),
  # so sqrt(w_k * sum(E)) == sqrt(E_k).
  w_cis <- s$w
  if (is.null(w_cis) || !length(w_cis)) w_cis <- rep(1 / max(length(s$cis), 1), length(s$cis))
  topo_scale <- sqrt(as.numeric(w_cis) * sum(s$excess_power[s$cis]))
  source_map <- sloreta_volume_source_map(
    subject_code = subject_code, condition = condition,
    electrode_table = d$electrode_table, ica_result = s$ica_result, cis = s$cis, w = s$w,
    fs_subject = fs_info$fs_subject, subjects_dir = fs_info$subjects_dir, sfreq = d$fs,
    cache_dir = mne_cache_dir, forward_kind = forward_kind, vol_pos_mm = vol_pos_mm,
    mindist_mm = mindist_mm, conductivity = conductivity,
    sigma_infinite = sigma_infinite, openmeeg_ico = openmeeg_ico, openmeeg_chunk = openmeeg_chunk,
    openmeeg_layers = openmeeg_layers, openmeeg_fallback = openmeeg_fallback,
    snr = snr, noise_cov_kind = noise_cov_kind,
    baseline_data = ba$X, cov_method = cov_method,
    lambda_method = lambda_method, topo_scale = topo_scale,
    inverse_method = inverse_method, also_estimators = also_estimators,
    depth = depth,
    lambda_data = on$X,                 # measured onset-window data: sets lambda2 for "data_discrepancy"
    coverage_mode = coverage_mode, coverage_mm = coverage_mm, coverage_min = coverage_min,
    restrict_to_coverage = restrict_to_coverage,
    p_source_top = p_source_top,
    cache_forward = cache_forward, cache_inverse = cache_inverse,
    overwrite_cache = overwrite_sloreta_cache, n_jobs = n_jobs
  )

  tkr2scanner <- get_tkr2scanner(fs_info$t1_path)
  source_df <- build_source_table(source_map, tkr2scanner)
  source_df$sensitivity <- source_map$sensitivity
  source_df$dist_to_contact_mm <- source_map$dist_to_contact_mm
  source_df$covered <- source_map$covered

  # ---- 4. tables ----
  files$source_csv <- fbase("source_localization.csv")
  write.csv(source_df, files$source_csv, row.names = FALSE)

  # ---- 5. NIfTI volumes ----
  if (isTRUE(save_nifti)) {
    files$nifti_source_map <- fbase("source_map.nii.gz")
    r <- save_source_volume(source_map$mag_norm, source_map$src_path, source_map$vertices,
                            files$nifti_source_map, fs_info$fs_subject, fs_info$subjects_dir,
                            t1_path = fs_info$t1_path, t1_resolution = t1_resolution)
    if (!is.null(r$out_path_t1)) files$nifti_source_map_T1res <- r$out_path_t1
    files$nifti_top_mask <- fbase("top_sources_mask.nii.gz")
    save_source_volume(as.numeric(source_map$top_source), source_map$src_path, source_map$vertices,
                       files$nifti_top_mask, fs_info$fs_subject, fs_info$subjects_dir,
                       t1_path = fs_info$t1_path, t1_resolution = t1_resolution, interpolation = "nearest")
    files$nifti_sensitivity <- fbase("sensitivity.nii.gz")
    save_source_volume(source_map$sensitivity, source_map$src_path, source_map$vertices,
                       files$nifti_sensitivity, fs_info$fs_subject, fs_info$subjects_dir,
                       t1_path = fs_info$t1_path, t1_resolution = FALSE)
    logp("[PIPELINE-VOL] %s | %s | wrote %s", subject_code, condition, basename(files$nifti_source_map))
  }

  # ---- 6. optional SOZ metrics + mask validation ----
  soz <- NULL
  if (!is.null(soz_electrodes) && nzchar(gsub("\\s", "", as.character(soz_electrodes)))) {
    soz <- tryCatch(soz_metrics(source_map, d$subject$get_electrode_table(), soz_electrodes, within_mm = soz_within_mm),
                    error = function(e) { warning("SOZ metrics failed: ", conditionMessage(e)); NULL })
    if (!is.null(soz)) logp("[PIPELINE-VOL] %s | %s | SOZ %s | peak-to-SOZ=%.1f mm | centroid-to-SOZ=%.1f mm | top within %d mm=%.0f%%",
                            subject_code, condition, soz$soz_electrodes, soz$peak_to_soz_mm, soz$centroid_to_soz_mm,
                            soz$within_mm, 100 * soz$frac_top_within)
  }
  validation <- NULL
  if (!is.null(mask_path) && !is.na(mask_path) && file.exists(mask_path)) {
    validation <- tryCatch(validate_source_map_against_mask(source_map, mask_path, tkr2scanner, mask_space, mask_radius_mm),
                           error = function(e) { warning("Mask validation failed: ", conditionMessage(e)); NULL })
  }

  # ---- 7. plots ----
  if (isTRUE(save_plots)) {
    files$projection_png <- fbase("source_projections.png")
    save_source_map_projection_png(
      rr_mm = source_map$rr_mm, mag_norm = source_map$mag_norm, top_source = source_map$top_source,
      out_png = files$projection_png, electrode_xyz = source_map$electrode_xyz,
      soz_xyz = if (!is.null(soz)) soz$soz_xyz else NULL,
      title = sprintf("%s %s | %s forward | %s | top %.1f%% of %d sources | ICs %s",
                      subject_code, condition, forward_kind, s$selection_rule, 100 * p_source_top,
                      source_map$n_sources, paste(s$cis, collapse = ","))
    )
  }

  # ---- 8. bundle + save ----
  run_info <- list(
    subject_code = subject_code, condition = condition, project_name = project_name, epoch_name = epoch_name,
    load_electrodes = load_electrodes, electrodes_used = to_svec(d$electrodes), n_electrodes_used = length(d$electrodes),
    time_window = tw, screen_window = sw, baseline_window = bw, ica_window = iw,
    reference_name = reference_name, fs = d$fs,
    fs_subject = fs_info$fs_subject, subjects_dir = fs_info$subjects_dir, t1_path = fs_info$t1_path,
    ncomp = s$ncomp, cis = s$cis, weights = s$w, selection_rule = s$selection_rule,
    n_ictal = s$n_ictal, max_ictal_gain_db = s$max_ictal_gain_db,
    selection_settings = list(selection_rule = s$selection_rule, min_ictal_gain_db = min_ictal_gain_db,
                              artifact_topo_conc_max = artifact_topo_conc_max,
                              artifact_line_frac_max = artifact_line_frac_max,
                              fast_band = fast_band, line_freq = line_freq, pca_var = pca_var),
    source_params = source_map$params, n_sources = source_map$n_sources,
    lambda2 = source_map$lambda2, lambda2_cols = source_map$lambda2_cols,
    noise_cov_kind = source_map$noise_cov_kind, coverage_frac = source_map$coverage_frac,
    top_in_coverage_frac = source_map$top_in_coverage_frac,
    peak_xyz_tkr_mm = source_map$peak_xyz_mm,
    peak_xyz_scanner_mm = if (!is.null(tkr2scanner)) as.numeric(apply_affine_mm(matrix(source_map$peak_xyz_mm, 1), tkr2scanner)) else NULL,
    files = files, finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    runtime_sec = as.numeric(difftime(Sys.time(), t_start, units = "secs"))
  )
  files$run_info_json <- fbase("run_info.json")
  write_json_simple(run_info, files$run_info_json)

  res <- list(
    inputs = run_info[c("project_name", "subject_code", "epoch_name", "condition", "load_electrodes",
                        "time_window", "screen_window", "baseline_window", "ica_window", "reference_name")],
    electrode_table = d$electrode_table,
    fs = d$fs,
    time = on$time,
    scores = s[c("keep", "cis", "w", "ncomp", "selection_rule", "n_ictal", "max_ictal_gain_db")],
    features = s$features,
    ica_M = s$ica_result$M,
    source = source_map,
    source_df = source_df,
    soz = soz,
    validation = validation,
    tkr2scanner = tkr2scanner,
    files = files,
    run_info = run_info
  )
  files$rds <- fbase("source_localization.rds")
  res$files <- files
  saveRDS(res, files$rds)

  logp("[PIPELINE-VOL] %s | %s | finished in %.1f sec", subject_code, condition, run_info$runtime_sec)
  res
}

# ------------------------------------------------------------------------------
# 12. Subject-level aggregation across seizures
# ------------------------------------------------------------------------------

# Combine the seizures of one subject on the CONTINUOUS magnitude maps rather
# than on thresholded top-source sets.
#
#   consensus_method = "geometric" (function default)
#       weighted geometric mean of the per-seizure normalised magnitudes. A
#       source must be high in EVERY seizure to survive: one seizure with a
#       near-zero value drags the product down.
#   consensus_method = "mean"
#       arithmetic mean. A single very strong seizure can carry a source, so
#       this reads more like "seen in at least one seizure".
#   consensus_method = "min"
#       strictest: the weakest seizure sets the value.
#
# Agreement between seizures is reported on the continuous maps (Pearson and
# Spearman correlation, cosine similarity) as well as the Dice of the
# thresholded sets, which is unstable when the maps are compact blobs.
aggregate_subject_source_maps <- function(
    res_list, subject_code, out_dir, fs_info,
    consensus_method = c("geometric", "mean", "min"),
    consensus_frac = 0.75, p_source_top = NULL, seizure_weights = NULL,
    t1_resolution = TRUE, save_plots = TRUE, save_per_seizure_volumes = FALSE, tag = "ALLSZ"
) {
  consensus_method <- match.arg(consensus_method)
  res_list <- lapply(res_list, function(x) if (is.character(x)) readRDS(x) else x)
  res_list <- Filter(function(x) !is.null(x$source), res_list)
  if (length(res_list) == 0) { warning("No results to aggregate for ", subject_code); return(NULL) }

  ref <- res_list[[1]]$source
  vert_ref <- as.integer(ref$vertices)
  keep <- vapply(res_list, function(x) identical(as.integer(x$source$vertices), vert_ref), logical(1))
  if (!all(keep)) {
    warning(subject_code, ": ", sum(!keep), " seizure(s) have a different source grid and are excluded from aggregation")
    res_list <- res_list[keep]
  }
  conds <- vapply(res_list, function(x) x$inputs$condition, character(1))
  n_sz <- length(res_list)

  M_norm <- do.call(cbind, lapply(res_list, function(x) x$source$mag_norm))   # n_sources x n_sz, each 0..1
  M_top  <- do.call(cbind, lapply(res_list, function(x) as.numeric(x$source$top_source)))
  colnames(M_norm) <- conds; colnames(M_top) <- conds

  w_sz <- if (is.null(seizure_weights)) rep(1 / n_sz, n_sz) else {
    ws <- as.numeric(seizure_weights); ws[!is.finite(ws) | ws < 0] <- 0
    if (sum(ws) <= 0) rep(1 / n_sz, n_sz) else ws / sum(ws)
  }

  # ---- consensus magnitude map ----
  eps <- 1e-6
  consensus_mag <- switch(
    consensus_method,
    geometric = as.numeric(exp(log(pmax(M_norm, eps)) %*% matrix(w_sz, ncol = 1))),
    mean      = as.numeric(M_norm %*% matrix(w_sz, ncol = 1)),
    min       = apply(M_norm, 1, min)
  )
  consensus_mag_norm <- norm01(consensus_mag)
  mean_norm <- as.numeric(M_norm %*% matrix(w_sz, ncol = 1))

  p_top <- if (is.null(p_source_top)) ref$p_source_top else p_source_top
  thr <- as.numeric(stats::quantile(consensus_mag, 1 - p_top, na.rm = TRUE))
  consensus_top <- consensus_mag >= thr
  peak_idx <- which.max(consensus_mag)

  # ---- binary consensus of the thresholded maps (secondary output) ----
  consistency <- rowMeans(M_top)
  consensus_mask <- consistency >= consensus_frac
  k_required <- min(n_sz, max(1L, as.integer(ceiling(consensus_frac * n_sz - 1e-9))))
  n_top_in_all <- sum(consistency >= 1 - 1e-9)

  # ---- agreement between seizures, on the continuous maps ----
  pear <- suppressWarnings(stats::cor(M_norm, method = "pearson"))
  spear <- suppressWarnings(stats::cor(M_norm, method = "spearman"))
  nrm <- sqrt(colSums(M_norm^2)); nrm[nrm <= 0] <- 1
  cosm <- crossprod(sweep(M_norm, 2, nrm, "/"))
  dice_mat <- matrix(NA_real_, n_sz, n_sz, dimnames = list(conds, conds))
  for (i in seq_len(n_sz)) for (j in seq_len(n_sz)) dice_mat[i, j] <- dice_volume(M_top[, i] > 0, M_top[, j] > 0)
  ut <- function(M) if (n_sz > 1) mean(M[upper.tri(M)], na.rm = TRUE) else NA_real_

  fbase <- function(suffix) file.path(out_dir, paste0(subject_code, "_", tag, "_", suffix))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  files <- list()
  tkr2scanner <- res_list[[1]]$tkr2scanner

  # ---- source table ----
  df <- data.frame(source_index = seq_along(consensus_mag), vertex = vert_ref,
                   x_tkr_mm = ref$rr_mm[, 1], y_tkr_mm = ref$rr_mm[, 2], z_tkr_mm = ref$rr_mm[, 3])
  if (!is.null(tkr2scanner)) {
    sc <- apply_affine_mm(ref$rr_mm, tkr2scanner)
    df$x_scanner_mm <- sc[, 1]; df$y_scanner_mm <- sc[, 2]; df$z_scanner_mm <- sc[, 3]
  }
  df$consensus_magnitude <- consensus_mag_norm
  df$consensus_top <- consensus_top
  df$mean_magnitude_norm <- mean_norm
  df$min_magnitude_norm <- apply(M_norm, 1, min)
  df$top_consistency <- consistency
  df$consensus_mask_binary <- consensus_mask
  df <- cbind(df, as.data.frame(M_norm), setNames(as.data.frame(M_top), paste0("top_", conds)))
  files$csv <- fbase("source_localization.csv")
  write.csv(df, files$csv, row.names = FALSE)

  # ---- volumes: the consensus magnitude map is the primary one ----
  wr <- function(values, name, interp = "linear") {
    f <- fbase(name)
    r <- save_source_volume(values, ref$src_path, vert_ref, f, fs_info$fs_subject, fs_info$subjects_dir,
                            t1_path = fs_info$t1_path, t1_resolution = t1_resolution, interpolation = interp)
    list(path = f, t1 = r$out_path_t1)
  }
  r <- wr(consensus_mag_norm, sprintf("consensus_magnitude_%s.nii.gz", consensus_method))
  files$nifti_consensus_magnitude <- r$path
  if (!is.null(r$t1)) files$nifti_consensus_magnitude_T1res <- r$t1
  files$nifti_consensus_top <- wr(as.numeric(consensus_top), "consensus_top_mask.nii.gz", "nearest")$path
  files$nifti_mean <- wr(mean_norm, "mean_source_map.nii.gz")$path
  files$nifti_consistency <- wr(consistency, "top_consistency.nii.gz")$path
  if (isTRUE(save_per_seizure_volumes)) {
    for (j in seq_len(n_sz)) files[[paste0("nifti_", conds[j])]] <- wr(M_norm[, j], sprintf("%s_source_map.nii.gz", sanitize_filename(conds[j])))$path
  }

  if (isTRUE(save_plots)) {
    files$png_consensus <- fbase("consensus_magnitude_projections.png")
    save_source_map_projection_png(
      ref$rr_mm, consensus_mag_norm, consensus_top, files$png_consensus, electrode_xyz = ref$electrode_xyz,
      title = sprintf("%s | %s consensus of %d seizures (%s) | top %.1f%%", subject_code, consensus_method,
                      n_sz, paste(conds, collapse = ","), 100 * p_top))
    files$png_consistency <- fbase("top_consistency_projections.png")
    save_source_map_projection_png(
      ref$rr_mm, consistency, consensus_mask, files$png_consistency, electrode_xyz = ref$electrode_xyz,
      title = sprintf("%s | fraction of seizures with the source in the top set | binary consensus >= %d/%d",
                      subject_code, k_required, n_sz))
  }

  # ---- the same consensus, per inverse estimator -------------------------
  # The per-seizure maps of all estimators share one gain, covariance and lambda2,
  # so these consensus maps differ only by estimator.
  common <- Reduce(intersect, lapply(res_list, function(x) names(x$source$mag_by_method)))
  by_method <- NULL
  if (length(common)) {
    by_method <- lapply(common, function(k) {
      Mk <- do.call(cbind, lapply(res_list, function(x) norm01(x$source$mag_by_method[[k]]$mag)))
      colnames(Mk) <- conds
      cm <- switch(consensus_method,
                   geometric = as.numeric(exp(log(pmax(Mk, eps)) %*% matrix(w_sz, ncol = 1))),
                   mean      = as.numeric(Mk %*% matrix(w_sz, ncol = 1)),
                   min       = apply(Mk, 1, min))
      thr_k <- as.numeric(stats::quantile(cm, 1 - p_top, na.rm = TRUE))
      sp <- suppressWarnings(stats::cor(Mk, method = "spearman"))
      nk <- sqrt(colSums(Mk^2)); nk[nk <= 0] <- 1
      cs <- crossprod(sweep(Mk, 2, nk, "/"))
      list(consensus_magnitude = norm01(cm), consensus_top = cm >= thr_k,
           peak_index = which.max(cm), peak_xyz_mm = as.numeric(ref$rr_mm[which.max(cm), ]),
           mean_pairwise_spearman = ut(sp), mean_pairwise_cosine = ut(cs))
    })
    names(by_method) <- common
    logp("[AGG] %s | per-estimator reproducibility (mean pairwise Spearman): %s", subject_code,
         paste(sprintf("%s=%.3f", common,
                       vapply(by_method, function(z) z$mean_pairwise_spearman, numeric(1))),
               collapse = " | "))
  } else {
    logp(paste0("[AGG] %s | the per-seizure results carry no per-estimator maps, so no ",
                "per-estimator consensus was built. Set cfg$also_estimators and re-run with ",
                "cfg$skip_existing = FALSE to add them."), subject_code)
  }
  out <- list(
    subject_code = subject_code, conditions = conds, n_seizures = n_sz,
    rr_mm = ref$rr_mm, vertices = vert_ref, src_path = ref$src_path,
    consensus_method = consensus_method, seizure_weights = w_sz,
    consensus_magnitude = consensus_mag_norm, consensus_top = consensus_top,
    consensus_threshold = thr, p_source_top = p_top,
    mean_magnitude_norm = mean_norm, top_consistency = consistency,
    consensus_mask = consensus_mask, consensus_frac = consensus_frac,
    k_required = k_required, n_top_in_all = n_top_in_all,
    peak_xyz_tkr_mm = as.numeric(ref$rr_mm[peak_idx, ]),
    peak_xyz_scanner_mm = if (!is.null(tkr2scanner)) as.numeric(apply_affine_mm(matrix(ref$rr_mm[peak_idx, ], 1), tkr2scanner)) else NULL,
    consensus_centroid_tkr_mm = if (any(consensus_top)) centroid3(ref$rr_mm[consensus_top, , drop = FALSE]) else rep(NA_real_, 3),
    pairwise_pearson = pear, pairwise_spearman = spear, pairwise_cosine = cosm, pairwise_top_dice = dice_mat,
    by_method = by_method,
    estimators = if (is.null(by_method)) NULL else names(by_method),
    mean_pairwise_pearson = ut(pear), mean_pairwise_spearman = ut(spear),
    mean_pairwise_cosine = ut(cosm), mean_pairwise_dice = ut(dice_mat),
    per_seizure_norm = M_norm, per_seizure_top = M_top,
    files = files
  )
  files$rds <- fbase("source_localization.rds")
  out$files <- files
  saveRDS(out, files$rds)

  logp(paste0("[AGGREGATE] %s | %d seizures | %s consensus | top %d sources | peak tkr=(%.1f, %.1f, %.1f) | ",
              "agreement: Pearson=%.3f Spearman=%.3f cosine=%.3f (Dice of top sets=%.3f) | wrote %s"),
       subject_code, n_sz, consensus_method, sum(consensus_top),
       out$peak_xyz_tkr_mm[1], out$peak_xyz_tkr_mm[2], out$peak_xyz_tkr_mm[3],
       out$mean_pairwise_pearson, out$mean_pairwise_spearman, out$mean_pairwise_cosine,
       out$mean_pairwise_dice, basename(files$nifti_consensus_magnitude))
  if (n_sz > 1 && is.finite(out$mean_pairwise_spearman) && out$mean_pairwise_spearman < 0.2) {
    logp(paste0("[AGGREGATE] %s | WARNING: the per-seizure magnitude maps barely agree (mean Spearman %.3f), so the ",
                "consensus map is driven by whatever little overlap exists. Check *_ICA_timecourses_retained_strip.png ",
                "for two seizures: if the retained components differ in character, the selection rule is what varies."),
         subject_code, out$mean_pairwise_spearman)
  }
  out
}

# 13. Batch helpers (used by ICA_Patient_Analysis.R)
# ------------------------------------------------------------------------------

# Read the patient sheet and expand it into runs (FULL, and NO_RESECT when Resect is given)
prepare_patient_runs <- function(csv_path, cfg) {
  # fileEncoding = "UTF-8-BOM" handles Excel's "CSV UTF-8" export (byte-order mark)
  patient_df <- read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  names(patient_df) <- trimws(gsub("^\ufeff", "", names(patient_df)))
  required_cols <- c("subject_code", "project_name", "epoch_file_name", "load_electrodes",
                     "reference_name", "time_window", "condition")
  missing <- setdiff(required_cols, names(patient_df))
  if (length(missing) > 0) stop("Missing columns in CSV: ", paste(missing, collapse = ", "))
  for (cc in c("Resect", "SOZ")) if (!cc %in% names(patient_df)) patient_df[[cc]] <- NA_character_
  if (!"baseline_duration" %in% names(patient_df)) patient_df$baseline_duration <- NA_real_

  clean <- function(x) { x <- trimws(as.character(x)); x[is.na(x) | x %in% c("", "NA", "NaN")] <- ""; x }
  for (cc in c(required_cols, "Resect", "SOZ")) patient_df[[cc]] <- clean(patient_df[[cc]])
  ok <- with(patient_df, nzchar(subject_code) & nzchar(project_name) & nzchar(time_window) &
               nzchar(load_electrodes) & nzchar(epoch_file_name) & nzchar(reference_name) & nzchar(condition))
  if (any(!ok)) logp("[BATCH] dropping %d incomplete row(s) from %s", sum(!ok), basename(csv_path))
  patient_df <- patient_df[ok, , drop = FALSE]

  # normalise electrode strings ("1-12, 15-19" -> "1-12,15-19")
  patient_df$load_electrodes <- vapply(patient_df$load_electrodes, function(x) to_svec(parse_svec_safe(x)), character(1))
  patient_df$Resect <- vapply(patient_df$Resect, function(x) to_svec(parse_svec_safe(x)), character(1))
  patient_df$SOZ    <- vapply(patient_df$SOZ,    function(x) to_svec(parse_svec_safe(x)), character(1))

  runs <- patient_df
  runs$run_type <- "FULL"
  runs$load_electrodes_run <- runs$load_electrodes
  if (isTRUE(cfg$run_no_resect) && any(nzchar(patient_df$Resect))) {
    nr <- patient_df[nzchar(patient_df$Resect), , drop = FALSE]
    nr$run_type <- "NO_RESECT"
    nr$load_electrodes_run <- remove_resect_from_load(nr$load_electrodes, nr$Resect)
    runs <- rbind(runs, nr)
  }
  runs$n_load <- vapply(runs$load_electrodes_run, safe_n_svec, integer(1))
  min_el <- if (is.null(cfg$min_electrodes)) 8 else cfg$min_electrodes
  runs$drop_reason <- ifelse(runs$n_load == 0, "No electrodes to load",
                             ifelse(runs$n_load < min_el, sprintf("Too few electrodes (n=%d)", runs$n_load), NA_character_))
  rownames(runs) <- NULL
  runs
}

batch_run_dir <- function(out_base, subj, cond, run_type) file.path(out_base, subj, cond, paste0(run_type, "_VOLUME"))
batch_run_tag <- function(cond, run_type) paste(cond, run_type, "VOLUME", sep = "__")
batch_rds_file <- function(out_base, subj, cond, run_type) {
  file.path(batch_run_dir(out_base, subj, cond, run_type),
            sprintf("%s_%s_source_localization.rds", subj, sanitize_filename(batch_run_tag(cond, run_type))))
}

empty_summary_row <- function(row, status, message, forward_kind = NA_character_) {
  data.frame(subject_code = row$subject_code, condition = row$condition, run_type = row$run_type,
             n_load = row$n_load, n_used = NA_integer_, fs = NA_real_, ncomp = NA_integer_,
             max_ictal_gain_db = NA_real_, n_ictal = NA_integer_,
             n_retained = NA_integer_, cis = NA_character_, weights = NA_character_, selection_rule = NA_character_,
             forward_kind = forward_kind, noise_cov = NA_character_, lambda2 = NA_character_,
             n_sources = NA_integer_, coverage_frac = NA_real_, top_in_coverage = NA_real_, n_top = NA_integer_,
             peak_x_tkr = NA_real_, peak_y_tkr = NA_real_, peak_z_tkr = NA_real_,
             peak_x_scanner = NA_real_, peak_y_scanner = NA_real_, peak_z_scanner = NA_real_,
             top_centroid_x_tkr = NA_real_, top_centroid_y_tkr = NA_real_, top_centroid_z_tkr = NA_real_,
             soz_electrodes = NA_character_, peak_to_soz_mm = NA_real_, centroid_to_soz_mm = NA_real_, frac_top_within_soz = NA_real_,
             mask_dice = NA_real_, mask_jaccard = NA_real_, mask_peak_dist_mm = NA_real_, mask_precision = NA_real_, mask_sensitivity = NA_real_,
             nifti_source_map = NA_character_, runtime_sec = NA_real_, status = status, message = message,
             stringsAsFactors = FALSE)
}

summarize_result <- function(row, res, status = "OK", message = "") {
  sm <- res$source; sc <- res$scores; soz <- res$soz; v <- res$validation; ri <- res$run_info
  pk_sc <- if (!is.null(ri$peak_xyz_scanner_mm)) ri$peak_xyz_scanner_mm else rep(NA_real_, 3)
  g <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
  data.frame(subject_code = row$subject_code, condition = row$condition, run_type = row$run_type,
             n_load = row$n_load, n_used = ri$n_electrodes_used, fs = res$fs, ncomp = sc$ncomp,
             max_ictal_gain_db = g(sc$max_ictal_gain_db), n_ictal = g(sc$n_ictal),
             n_retained = length(sc$cis), cis = paste(sc$cis, collapse = ","),
             weights = paste(sprintf("%.2f", sc$w), collapse = ","), selection_rule = sc$selection_rule,
             forward_kind = sm$forward_kind,
             noise_cov = if (is.null(sm$noise_cov_kind)) NA_character_ else sm$noise_cov_kind,
             lambda2 = if (is.null(sm$lambda2_cols)) NA_character_ else paste(sprintf("%.3g", sm$lambda2_cols), collapse = ","),
             n_sources = sm$n_sources,
             coverage_frac = if (is.null(sm$coverage_frac)) NA_real_ else sm$coverage_frac,
             top_in_coverage = if (is.null(sm$top_in_coverage_frac)) NA_real_ else sm$top_in_coverage_frac,
             n_top = sum(sm$top_source),
             peak_x_tkr = sm$peak_xyz_mm[1], peak_y_tkr = sm$peak_xyz_mm[2], peak_z_tkr = sm$peak_xyz_mm[3],
             peak_x_scanner = pk_sc[1], peak_y_scanner = pk_sc[2], peak_z_scanner = pk_sc[3],
             top_centroid_x_tkr = sm$top_centroid_mm[1], top_centroid_y_tkr = sm$top_centroid_mm[2], top_centroid_z_tkr = sm$top_centroid_mm[3],
             soz_electrodes = if (!is.null(soz)) soz$soz_electrodes else NA_character_,
             peak_to_soz_mm = g(soz$peak_to_soz_mm), centroid_to_soz_mm = g(soz$centroid_to_soz_mm), frac_top_within_soz = g(soz$frac_top_within),
             mask_dice = g(v$dice), mask_jaccard = g(v$jaccard), mask_peak_dist_mm = g(v$peak_dist_mm),
             mask_precision = g(v$confusion$precision), mask_sensitivity = g(v$confusion$sensitivity),
             nifti_source_map = if (!is.null(res$files$nifti_source_map)) res$files$nifti_source_map else NA_character_,
             runtime_sec = ri$runtime_sec, status = status, message = message, stringsAsFactors = FALSE)
}

# Subjects whose BEM surfaces could not be built in this session (bem_dir -> reason),
# so the watershed is attempted once per subject instead of once per seizure.
.bem_failures <- new.env(parent = emptyenv())

# First non-empty line of an R/Python error message (reticulate appends a traceback hint)
first_message_line <- function(msg) {
  lines <- trimws(strsplit(paste(msg, collapse = "\n"), "\n", fixed = TRUE)[[1]])
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0) "unknown error" else lines[1]
}

# Subjects of a run table that still lack BEM surfaces (used by the batch preflight)
subjects_missing_bem <- function(patient_runs, raw_base) {
  subs <- unique(as.character(patient_runs$subject_code))
  miss <- vapply(subs, function(s) {
    fi <- get_fs_subject_info(raw_base, s)
    !is.null(fi) && !isTRUE(fi$bem_ok)
  }, logical(1))
  subs[miss]
}

# Run one row of prepare_patient_runs(); never throws (errors become status = "ERROR")
run_one_row <- function(row, raw_base, out_base, cache_base, cfg) {
  subj <- row$subject_code; cond <- row$condition; run_type <- row$run_type
  if (!is.na(row$drop_reason)) return(empty_summary_row(row, "SKIP", row$drop_reason, cfg$forward_kind))

  fs_info <- get_fs_subject_info(raw_base, subj)
  if (is.null(fs_info)) {
    return(empty_summary_row(row, "ERROR", sprintf("No T1.mgz under %s/%s/rave-imaging/{fs,fs_subjects/%s}/mri", raw_base, subj, subj), cfg$forward_kind))
  }

  # BEM surfaces: required for "bem" / "openmeeg"; used to bound the source grid for every forward kind
  if (!fs_info$bem_ok) {
    bem_msg <- get0(fs_info$bem_dir, envir = .bem_failures, inherits = FALSE)
    if (is.null(bem_msg)) {                                  # first row of this subject: try to build them
      bem <- tryCatch(
        ensure_bem_surfaces(
          fs_info$fs_subject,
          fs_info$subjects_dir,
          auto_watershed = isTRUE(cfg$auto_watershed),
          overwrite = isTRUE(cfg$overwrite_watershed),
          freesurfer_home = cfg$freesurfer_home
        ),
        error = function(e) e
      )
      if (inherits(bem, "error")) {
        bem_msg <- first_message_line(conditionMessage(bem))
      } else if (!isTRUE(bem$ok)) {
        bem_msg <- if (isTRUE(cfg$auto_watershed)) "the watershed ran but did not write all three surfaces"
                   else "auto_watershed = FALSE"
      } else {
        fs_info$bem_ok <- TRUE
        if (isTRUE(bem$built)) logp("[BATCH] %s | watershed BEM surfaces built in %s", subj, fs_info$bem_dir)
      }
      if (!fs_info$bem_ok) {
        assign(fs_info$bem_dir, bem_msg, envir = .bem_failures)
        logp("[BATCH] %s | BEM surfaces not available: %s", subj, bem_msg)
      }
    }
    if (!fs_info$bem_ok) {
      if (cfg$forward_kind %in% c("bem", "openmeeg")) {
        return(empty_summary_row(row, "ERROR", paste0("BEM surfaces missing in ", fs_info$bem_dir, ": ", bem_msg,
                                                      " | or build them from a terminal: ./build_bem_surfaces.sh ", subj),
                                 cfg$forward_kind))
      }
      logp("[BATCH] %s | no BEM surfaces: source grid bounded by a 95 mm sphere instead of the inner skull", subj)
    }
  }

  tw <- parse_time_window(row$time_window)
  if (!is.null(cfg$time_window_override) && length(cfg$time_window_override) == 2) {
    tw <- as.numeric(cfg$time_window_override)
    logp("[BATCH] %s | %s | time_window overridden: %s -> %s", subj, cond, row$time_window, paste(tw, collapse = ","))
  }
  run_dir <- batch_run_dir(out_base, subj, cond, run_type)
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  tag <- batch_run_tag(cond, run_type)
  rds_file <- batch_rds_file(out_base, subj, cond, run_type)
  log_file <- file.path(run_dir, sprintf("%s_%s_log.txt", subj, sanitize_filename(tag)))

  if (isTRUE(cfg$skip_existing) && file.exists(rds_file)) {
    logp("[BATCH] %s | %s | %s | exists, skipping (skip_existing = TRUE)", subj, cond, run_type)
    return(summarize_result(row, readRDS(rds_file), "OK (existing)", ""))
  }

  # Remove this run's previous results first: a seizure that is now excluded (or
  # fails) must not leave an older map behind for the aggregation and the
  # outcome analysis, which find maps by listing the *.rds files.
  stale <- list.files(run_dir, full.names = TRUE, pattern = paste0(
    "(_source_localization\\.(rds|csv)|_source_map(_T1res)?\\.nii\\.gz|_top_sources_mask(_T1res)?\\.nii\\.gz|",
    "_IC[0-9]+_source_map\\.nii\\.gz|_sensitivity\\.nii\\.gz|_source_projections\\.png|_run_info\\.json|",
    "_IC_graph_h2\\.csv|_ICA_component_scores\\.csv|_ICA_(loadings|timecourses)_retained.*\\.png)$"))
  if (length(stale)) unlink(stale)

  logp("=== %s | %s | %s | electrodes=%s (n=%d) | window=%s ===", subj, cond, run_type, row$load_electrodes_run, row$n_load, row$time_window)
  sink_con <- file(log_file, open = "wt")
  sink(sink_con, type = "output", split = TRUE)
  on.exit({ sink(type = "output"); close(sink_con) }, add = TRUE)

  res <- tryCatch({
    g <- function(name, default) if (is.null(cfg[[name]])) default else cfg[[name]]
    bl_dur <- suppressWarnings(as.numeric(row$baseline_duration))
    if (!is.finite(bl_dur)) bl_dur <- g("baseline_duration", 10)
    run_seeg_ica_sloreta_volume_pipeline(
      project_name = row$project_name, subject_code = subj, epoch_name = row$epoch_file_name,
      condition = cond, load_electrodes = row$load_electrodes_run, fs_info = fs_info,
      time_window = tw, screen_post_sec = g("screen_post_sec", 10), screen_window = g("screen_window", NULL),
      baseline_window = g("baseline_window", NULL), baseline_duration = bl_dur,
      ica_window = g("ica_window", NULL),
      reference_name = row$reference_name,
      out_dir = run_dir, cache_dir = file.path(cache_base, subj), out_tag = tag,
      forward_kind = cfg$forward_kind, vol_pos_mm = cfg$vol_pos_mm, mindist_mm = cfg$mindist_mm,
      openmeeg_ico = g("openmeeg_ico", 3), openmeeg_chunk = g("openmeeg_chunk", 4000),
      openmeeg_layers = g("openmeeg_layers", "auto"), openmeeg_fallback = g("openmeeg_fallback", "infinite"),
      cache_forward = !isFALSE(cfg$cache_forward), cache_inverse = isTRUE(cfg$cache_inverse),
      snr = cfg$snr, noise_cov_kind = g("noise_cov_kind", "baseline"), cov_method = g("cov_method", "ledoit_wolf"),
      lambda_method = g("lambda_method", "data_discrepancy"),
      ica_highpass_hz = g("ica_highpass_hz", 1), min_ncomp_frac = g("min_ncomp_frac", 0.1),
      inverse_method = g("inverse_method", NULL),
      also_estimators = g("also_estimators", character(0)),
      coverage_mode = g("coverage_mode", "distance"), coverage_mm = g("coverage_mm", 25),
      coverage_min = g("coverage_min", 0.05), restrict_to_coverage = !isFALSE(cfg$restrict_to_coverage),
      p_source_top = cfg$p_source_top,
      pca_var = cfg$pca_var, max_ncomp = cfg$max_ncomp, min_ncomp = g("min_ncomp", 2),
      fast_band = g("fast_band", c(13, 140)), line_freq = g("line_freq", 60),
      min_ictal_gain_db = g("min_ictal_gain_db", 3),
      artifact_topo_conc_max = g("artifact_topo_conc_max", 0.5), artifact_line_frac_max = g("artifact_line_frac_max", 0.5),
      save_nifti = TRUE, t1_resolution = cfg$t1_resolution, save_plots = cfg$save_plots,
      mask_path = fs_info$mask_path, mask_space = cfg$mask_space,
      depth = g("depth", NULL),
      conductivity = g("conductivity", c(0.3, 0.006, 0.3)),
      ic_weight = g("ic_weight", "ictal_power"), h2_target_hz = g("h2_target_hz", 500),
      h2_max_lag_ms = g("h2_max_lag_ms", 100), h2_nbins = g("h2_nbins", 16),
      h2_leader_k = g("h2_leader_k", 8), h2_segment = g("h2_segment", "ica"),
      h2_leader_alpha = g("h2_leader_alpha", 0.5), h2_report = g("h2_report", TRUE),
      soz_electrodes = row$SOZ, n_jobs = cfg$n_jobs
    )
  }, seizure_excluded = function(e) {
    logp("EXCLUDED (%s): %s", e$status, conditionMessage(e))
    structure(list(status = e$status, message = conditionMessage(e)), class = "batch_error")
  }, error = function(e) {
    logp("ERROR: %s", conditionMessage(e))
    structure(list(status = "ERROR", message = conditionMessage(e)), class = "batch_error")
  })

  if (inherits(res, "batch_error")) return(empty_summary_row(row, res$status, res$message, cfg$forward_kind))
  summarize_result(row, res, "OK", "")
}

# Aggregate the FULL runs of every subject that has at least one successful row
run_subject_aggregation <- function(summary_df, raw_base, out_base, cfg) {
  agg_rows <- list()
  for (subj in unique(summary_df$subject_code)) {
    rows_ok <- summary_df[summary_df$subject_code == subj & summary_df$run_type == "FULL" & grepl("^OK", summary_df$status), , drop = FALSE]
    if (nrow(rows_ok) == 0) {
      agg_dir <- file.path(out_base, subj, "ALL_SEIZURES_VOLUME")
      old <- list.files(agg_dir, full.names = TRUE, pattern = "(\\.rds|\\.nii\\.gz|\\.csv|\\.json|\\.png)$")
      if (length(old)) { unlink(old); logp("[AGGREGATE] %s | no usable seizure: removed %d old subject-level file(s)", subj, length(old)) }
      next
    }
    fs_info <- get_fs_subject_info(raw_base, subj)
    rds_files <- vapply(rows_ok$condition, function(cond) batch_rds_file(out_base, subj, cond, "FULL"), character(1))
    rds_files <- rds_files[file.exists(rds_files)]
    if (length(rds_files) == 0) next
    agg <- tryCatch(
      aggregate_subject_source_maps(rds_files, subj, file.path(out_base, subj, "ALL_SEIZURES_VOLUME"), fs_info,
                                    consensus_method = if (is.null(cfg$consensus_method)) "geometric" else cfg$consensus_method,
                                    consensus_frac = cfg$consensus_frac, p_source_top = cfg$p_source_top,
                                    t1_resolution = cfg$t1_resolution, save_plots = cfg$save_plots,
                                    save_per_seizure_volumes = isTRUE(cfg$save_per_seizure_volumes)),
      error = function(e) { logp("[AGGREGATE] %s | ERROR: %s", subj, conditionMessage(e)); NULL })
    if (is.null(agg)) next
    pk_sc <- if (!is.null(agg$peak_xyz_scanner_mm)) agg$peak_xyz_scanner_mm else rep(NA_real_, 3)
    agg_rows[[subj]] <- data.frame(
      subject_code = subj, n_seizures = agg$n_seizures, conditions = paste(agg$conditions, collapse = ","),
      consensus_method = agg$consensus_method,
      n_consensus_top = sum(agg$consensus_top),
      mean_pairwise_pearson = agg$mean_pairwise_pearson, mean_pairwise_spearman = agg$mean_pairwise_spearman,
      mean_pairwise_cosine = agg$mean_pairwise_cosine, mean_pairwise_top_dice = agg$mean_pairwise_dice,
      n_binary_consensus = sum(agg$consensus_mask), k_required = agg$k_required,
      n_top_in_all_seizures = agg$n_top_in_all,
      peak_x_tkr = agg$peak_xyz_tkr_mm[1], peak_y_tkr = agg$peak_xyz_tkr_mm[2], peak_z_tkr = agg$peak_xyz_tkr_mm[3],
      peak_x_scanner = pk_sc[1], peak_y_scanner = pk_sc[2], peak_z_scanner = pk_sc[3],
      consensus_centroid_x_tkr = agg$consensus_centroid_tkr_mm[1],
      consensus_centroid_y_tkr = agg$consensus_centroid_tkr_mm[2],
      consensus_centroid_z_tkr = agg$consensus_centroid_tkr_mm[3],
      nifti_consensus_magnitude = agg$files$nifti_consensus_magnitude,
      nifti_consensus_top = agg$files$nifti_consensus_top,
      nifti_consistency = agg$files$nifti_consistency, stringsAsFactors = FALSE)
  }
  if (length(agg_rows) == 0) return(NULL)
  do.call(rbind, agg_rows)
}
