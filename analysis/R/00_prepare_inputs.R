# Builds the deidentified inputs in data/ from the workbook and the
# source-localization outputs. Re-run whenever the workbook or the source
# localization changes. Name, MRN and RNS date are never written to data/.

suppressPackageStartupMessages({ library(readxl); library(dplyr) })
source(file.path("R", "config.R"))

## 1. Outcomes, one row per focus-year (identifiers dropped) ------------------
raw <- read_excel(WORKBOOK_PATH, sheet = WORKBOOK_SHEET)
outcomes <- raw %>% select(-any_of(c("Name", "MRN", "RNS Date")))
write.csv(outcomes, file.path(DATA_DIR, "outcomes_long.csv"), row.names = FALSE)

## 2. RNS contact coordinates (tkrRAS) ---------------------------------------
leads <- read.csv(file.path(SOURCE_LOC_DIR, "rns_lead_coordinates_resolved.csv"))
contacts <- leads %>%
  transmute(patient = subject_code, contact, x = x_tkr, y = y_tkr, z = z_tkr,
            side = ifelse(x_tkr < 0, "L", "R"), label = FSLabel)
write.csv(contacts, file.path(DATA_DIR, "rns_contacts.csv"), row.names = FALSE)

## 3. Source-map peaks, one row per focus ------------------------------------
cons <- read.csv(file.path(SOURCE_LOC_DIR, "subject_proximity_outcome.csv"))
# Patients with replacement maps (MAPS$updated, see maps.R): peak, seizures and agreement come from those maps
nearest_mm <- function(p, xyz) { q <- contacts[contacts$patient == p, ]; min(sqrt((q$x - xyz[1])^2 + (q$y - xyz[2])^2 + (q$z - xyz[3])^2)) }
upd <- MAPS$rows("subject_summary_ALL_SEIZURES_VOLUME.csv")
for (p in MAPS$updated) { i <- which(cons$subject_code == p); u <- upd[upd$subject_code == p, ]; stopifnot(length(i) == 1, nrow(u) == 1, u$consensus_method == "min")
  k <- c("n_seizures", "mean_pairwise_spearman", "peak_x_tkr", "peak_y_tkr", "peak_z_tkr"); cons[i, k] <- u[, k]
  cons$peak_to_lead_mm[i] <- nearest_mm(p, unlist(u[, c("peak_x_tkr", "peak_y_tkr", "peak_z_tkr")])) }
if (length(MAPS$updated)) cat("Corrected maps used for:", MAPS$updated, "\n")
# "consensus" rows: one per patient (used by both definitions);
# "per_hemisphere" rows: one per hemisphere for PER_HEMISPHERE_PATIENTS
peaks <- cons %>%
  transmute(definition = "consensus", focus = subject_code, patient = subject_code, side = NA_character_,
            map = "Consensus (all seizures)", seizures = NA_character_,
            peak_x = peak_x_tkr, peak_y = peak_y_tkr, peak_z = peak_z_tkr)

# Per-hemisphere consensus of the bilateral-lead patients, computed from the seizure maps: minimum across the seizures
# that peak in that hemisphere (all seizures if none does), restricted to its sources
hemi <- bind_rows(lapply(PER_HEMISPHERE_PATIENTS, function(s) {
  f <- Sys.glob(file.path(MAPS$dir(s), "sz*", "FULL_VOLUME", "*_source_localization.rds")); sz <- sub(".*/(sz[0-9]+)/.*", "\\1", f)
  R <- lapply(f, readRDS); rr <- R[[1]]$source$rr_mm; M <- sapply(R, function(x) x$source$mag_norm); side <- ifelse(rr[, 1] < 0, "L", "R")
  pk <- side[apply(M, 2, which.max)]
  bind_rows(lapply(c("L", "R"), function(h) { u <- pk == h; none <- !any(u); if (none) u[] <- TRUE
    i <- which(side == h); q <- rr[i[which.max(apply(M[i, u, drop = FALSE], 1, min))], ]
    data.frame(subject = s, map = paste("Hemisphere", h), seizures = paste(sz[u], collapse = "+"), peak_x = q[1], peak_y = q[2], peak_z = q[3],
               seizure_basis = if (none) "All seizures (none peak in this hemisphere)" else "Seizures peaking in this hemisphere") }))
}))
hemi <- hemi %>%
  filter(subject %in% PER_HEMISPHERE_PATIENTS, grepl("^Hemisphere", map)) %>%
  transmute(definition = "per_hemisphere", side = sub("Hemisphere ", "", map), focus = paste0(subject, side),
            patient = subject, map = paste("Per-hemisphere consensus:", seizure_basis),
            seizures, peak_x, peak_y, peak_z)
peaks <- bind_rows(peaks, hemi[, names(peaks)]) %>% arrange(definition, focus)
write.csv(peaks, file.path(DATA_DIR, "source_peaks.csv"), row.names = FALSE)

## 4. Source-map summaries (no identifiers) -----------------------------------
# per patient: seizures in the consensus and agreement between seizure maps
maps <- cons %>% transmute(patient = subject_code, n_seizures, mean_pairwise_spearman, peak_to_lead_mm)
write.csv(maps, file.path(DATA_DIR, "source_map_summary.csv"), row.names = FALSE)
# per seizure: processing summary (Supplementary Table 2); file paths are dropped
batch_path <- file.path(SOURCE_MAPS_DIR, "batch_summary_VOLUME.csv")
if (file.exists(batch_path)) {
  batch <- MAPS$rows("batch_summary_VOLUME.csv")
  batch <- batch[!duplicated(paste(batch$subject_code, batch$condition), fromLast = TRUE), ]
  # seizure peak = maximum of the whole seizure map, like the consensus peak
  for (i in which(batch$status == "OK")) {
    f <- Sys.glob(file.path(MAPS$dir(batch$subject_code[i]), batch$condition[i], "FULL_VOLUME", "*_source_localization.rds")); stopifnot(length(f) == 1)
    s <- readRDS(f)$source; batch[i, c("peak_x_tkr", "peak_y_tkr", "peak_z_tkr")] <- s$rr_mm[which.max(s$mag_norm), ]
  }
  batch %>% transmute(patient = subject_code, seizure = condition, status, n_used, fs, ncomp,
                      max_ictal_gain_db, n_ictal, n_retained, n_sources,
                      peak_x_tkr, peak_y_tkr, peak_z_tkr, runtime_sec) %>%
    arrange(patient, seizure) %>%
    write.csv(file.path(DATA_DIR, "seizure_processing.csv"), row.names = FALSE)
}

cat("Inputs written to", DATA_DIR, ":", nrow(outcomes), "focus-years,",
    nrow(contacts), "contacts,", nrow(peaks), "foci\n")
