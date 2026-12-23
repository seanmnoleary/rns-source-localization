# Component time courses for the example seizures.
# The pipeline saved the ICA mixing matrix but not the time courses, so they are rebuilt here:
# inverse of the saved mixing matrix x the common-average-referenced recording. ICA is NOT refitted
# and nothing in the saved results or on the RAVE drive is written. Each rebuild is checked against the
# saved onset amplitude and ictal gain of every component (data/trace_check.csv); it stops on a mismatch.
suppressPackageStartupMessages(library(raveio))
source(file.path("R", "config.R"))
# only the functions needed, taken from the pipeline itself
for (x in parse(PIPELINE_R)) if (is.call(x) && identical(x[[1]], as.name("<-")) &&
    deparse(x[[2]])[1] %in% c("fft_highpass", "welch_band_power", "ic_features")) eval(x)

block_mean <- function(X, k) {            # rows = signals; average k samples -> plotting rate
  n <- floor(ncol(X) / k)
  t(apply(X[, seq_len(n * k), drop = FALSE], 1, function(v) colMeans(matrix(v, nrow = k))))
}
one <- function(q) {
  p <- q[1]; z <- q[2]
  r <- readRDS(saved_file(p, z, "source_localization\\.rds")); f <- r$features; fs <- r$fs
  el <- r$source$electrode_ids; iw <- r$inputs$ica_window
  ep <- read.csv(file.path(RAVE_DATA, p, "rave/meta", paste0("epoch_", r$inputs$epoch_name, ".csv")))
  ep <- ep[ep$Condition == z, ]; stopifnot(nrow(ep) == 1)
  rt <- read.csv(file.path(RAVE_DATA, p, "rave/meta", paste0("reference_", r$inputs$reference_name, ".csv")))
  rn <- unique(rt$Reference[match(el, rt$Electrode)]); stopifnot(length(rn) == 1)
  idx <- round((ep$Time + iw[1]) * fs) + seq_len(round(diff(iw) * fs) + 1) - 1
  h5 <- function(file, name) as.numeric(load_h5(file, name, ram = FALSE)[idx])
  ref <- h5(file.path(RAVE_DATA, p, "rave/data/reference", paste0(rn, ".h5")), paste0("voltage/", ep$Block))
  X <- t(vapply(el, function(k) h5(file.path(RAVE_DATA, p, "rave/data/voltage", paste0(k, ".h5")),
                                   paste0("raw/voltage/", ep$Block)) - ref, numeric(length(idx))))
  tt <- seq(iw[1], iw[2], length.out = ncol(X))
  W <- MASS::ginv(r$ica_M)
  S <- W %*% X                             # as the pipeline scores them: recording not filtered
  win <- function(w) tt >= w[1] & tt <= w[2]
  g <- ic_features(list(M = r$ica_M), t(S[, win(r$inputs$screen_window)]), t(S[, win(r$inputs$baseline_window)]),
                   t(S[, win(r$inputs$time_window)]), fs)
  chk <- data.frame(patient = p, seizure = z, component = f$component,
                    rms_saved = f$rms_onset, rms_rebuilt = g$rms_onset,
                    gain_saved = f$ictal_gain_db, gain_rebuilt = g$ictal_gain_db)
  rel <- max(abs(chk$rms_rebuilt / chk$rms_saved - 1)); db <- max(abs(chk$gain_rebuilt - chk$gain_saved))
  cat(sprintf("[CHECK] %s %s: largest difference from the saved table, amplitude %.3g%%, gain %.3g dB\n", p, z, 100 * rel, db))
  if (rel > 0.01 || db > 0.05) stop("rebuilt time courses do not match the saved run")
  k <- max(1, round(fs / 250))
  hp <- fft_highpass(X, fs, 1)             # the 1 Hz high-pass that ICA was fitted on
  saveRDS(list(patient = p, seizure = z, time = as.numeric(block_mean(matrix(tt, 1), k)),
               ic = block_mean(S, k), ic_hp = block_mean(W %*% hp, k), ieeg_hp = block_mean(hp, k), ieeg = block_mean(X, k),   # ieeg = original (referenced, unfiltered)
              
               electrode_ids = el, labels = r$source$ch_names, windows = r$inputs[c("baseline_window", "time_window", "screen_window")]),
          file.path(DATA_DIR, paste0("traces_", p, "_", z, ".rds")))
  chk
}
checks <- parallel::mclapply(EXAMPLES, one, mc.cores = 2)      # stops here if a rebuild did not match
if (any(!vapply(checks, is.data.frame, logical(1)))) stop(paste(unlist(checks[!vapply(checks, is.data.frame, logical(1))]), collapse = "\n"))
write.csv(do.call(rbind, checks), file.path(DATA_DIR, "trace_check.csv"), row.names = FALSE)
