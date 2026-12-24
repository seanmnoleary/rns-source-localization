# Peak-to-lead distance for every focus-year, from the focus's source-map peak, by the stimulation pattern of that visit:
# distance to the nearest RNS contact under lead-to-lead, mean of the distances to all active contacts under unipolar or bipolar.
# Writes data/focus_year_distance_<definition>.csv.

suppressPackageStartupMessages(library(dplyr))
source(file.path("R", "config.R"))
if (!exists("FOCUS_DEFINITION")) FOCUS_DEFINITION <- PRIMARY_FOCUS_DEFINITION
stopifnot(FOCUS_DEFINITION %in% FOCUS_DEFINITIONS)

peaks    <- read.csv(file.path(DATA_DIR, "source_peaks.csv"))
contacts <- read.csv(file.path(DATA_DIR, "rns_contacts.csv"))
outcomes <- read.csv(file.path(DATA_DIR, "outcomes_long.csv"), check.names = FALSE)

# mode: "lead-lead", "unipole" or "bipole"; NA where no programming is recorded (years not yet reached)
dist_one <- function(patient, side, px, py, pz, mode) {
  C <- contacts[contacts$patient == patient, ]
  if (!is.na(side)) C <- C[C$side == side, ]
  d <- sqrt((C$x - px)^2 + (C$y - py)^2 + (C$z - pz)^2); stopifnot(length(d) >= 4, is.finite(d))
  if (is.na(mode)) NA_real_ else if (mode == "lead-lead") min(d) else mean(d)
}

fy <- outcomes %>% transmute(focus = as.character(ID), year = as.integer(`Years follow-up`),
                             mode = tolower(trimws(`Stim Pattern`))) %>%
  distinct() %>%
  mutate(patient = sub("[LR]$", "", focus))
cons_pk <- peaks %>% filter(definition == "consensus") %>% select(patient, side, peak_x, peak_y, peak_z)
hemi_pk <- peaks %>% filter(definition == "per_hemisphere") %>% select(focus, side, peak_x, peak_y, peak_z)
use_hemi <- FOCUS_DEFINITION == "per_hemisphere" & fy$patient %in% PER_HEMISPHERE_PATIENTS
fy <- bind_rows(fy[!use_hemi, ] %>% left_join(cons_pk, by = "patient"),
                fy[use_hemi, ]  %>% left_join(hemi_pk, by = "focus")) %>%
  arrange(focus, year) %>% mutate(focus_definition = FOCUS_DEFINITION)
if (any(is.na(fy$peak_x))) stop("No source peak for: ", paste(unique(fy$focus[is.na(fy$peak_x)]), collapse = ", "))
stopifnot(all(is.na(fy$mode) | fy$mode %in% c("lead-lead", "unipole", "bipole")), !anyDuplicated(paste(fy$focus, fy$year)))

fy$distance_mm <- unname(mapply(dist_one, fy$patient, fy$side, fy$peak_x, fy$peak_y, fy$peak_z, fy$mode))
write.csv(fy, file.path(DATA_DIR, paste0("focus_year_distance_", FOCUS_DEFINITION, ".csv")), row.names = FALSE)
print(as.data.frame(distinct(fy, focus, mode, distance_mm)), digits = 3)
