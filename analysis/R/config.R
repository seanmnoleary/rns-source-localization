# Settings shared by every script in this folder.
# Paths are relative to the analysis folder and can be changed with environment variables (see ../README.md).
INPUT_DIR <- Sys.getenv("RNS_INPUT_DIR", file.path("..", "input"))

# Outcome workbook (can contain identifiers; read only by 00_prepare_inputs.R,
# which writes deidentified copies to data/)
WORKBOOK_PATH <- Sys.getenv("RNS_WORKBOOK", file.path(INPUT_DIR, "outcomes.xlsx"))
WORKBOOK_SHEET <- Sys.getenv("RNS_WORKBOOK_SHEET", "Full 4 stats")

# RNS contact coordinates (rns_lead_coordinates_resolved.csv)
SOURCE_LOC_DIR <- Sys.getenv("RNS_SOURCE_LOC_DIR", file.path(INPUT_DIR, "source_localization", "outcome_analysis"))

# Source-localization maps (one folder per patient with the per-seizure and
# ALL_SEIZURES_VOLUME .rds files, and the two summary tables); read by
# 00_prepare_inputs.R (peaks, processing summary) and 05_figures.R (brain maps)
SOURCE_MAPS_DIR <- Sys.getenv("RNS_SOURCE_MAPS_DIR", dirname(SOURCE_LOC_DIR))

# Per-patient map folders (maps.R) and the views for Supplementary Figure 8
VIEWS_DIR <- Sys.getenv("RNS_VIEWS_DIR", file.path(INPUT_DIR, "views_with_source_volume"))
source(file.path("R", "maps.R")); MAPS <- maps_setup(".")

# Patient-specific settings: which patients have bilateral leads, and whose battery was depleted.
# The file is not in the repository; copy input/patient_settings_TEMPLATE.R and fill it in.
source(file.path(INPUT_DIR, "patient_settings.R"))

# Focus definition.
#   "consensus"      PRIMARY analysis: the all-seizure consensus peak for every
#                    patient, measured to the RNS contacts of all leads.
#   "per_hemisphere" SECONDARY analysis: for the patients with bilateral RNS leads
#                    (PER_HEMISPHERE_PATIENTS), one focus per hemisphere from the
#                    per-hemisphere consensus, measured to the lead in the same
#                    hemisphere; all other patients as in the primary analysis.
# Scripts use FOCUS_DEFINITION if it is already set, otherwise the primary one.
PRIMARY_FOCUS_DEFINITION <- "consensus"
FOCUS_DEFINITIONS <- c("consensus", "per_hemisphere")

# Distance (01_distances.R): Euclidean, in mm, by the stimulation pattern recorded at each annual visit ("Stim Pattern"):
#   lead-to-lead          from the source-map peak to the nearest RNS contact on any lead
#   unipolar or bipolar   mean of the distances from the peak to each active RNS contact. All contacts are treated as
#                         active, which was the case at every analyzed unipolar and bipolar visit of the study.

# Output folders
DATA_DIR    <- "data"
OUTPUT_DIR  <- Sys.getenv("RNS_OUTPUT_DIR", "output")   # run_all.R writes to a temporary folder first
TABLE_DIR   <- file.path(OUTPUT_DIR, "tables")
FIGURE_DIR  <- file.path(OUTPUT_DIR, "figures")
PANEL_DIR   <- file.path(FIGURE_DIR, "panels")      # one PDF + PNG per panel
SUPP_DIR    <- file.path(OUTPUT_DIR, "supplement")    # Supporting Information
for (d in c(DATA_DIR, TABLE_DIR, FIGURE_DIR, PANEL_DIR, SUPP_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# Carry-forward rule (02_models.R): every missing year carries the last observation forward except years after death and
# years not yet reached ("Recency"). Visits recorded after the battery was depleted are dropped (132 patient-years) and
# added back in a sensitivity analysis.

# Five-year visit
FIVE_YEAR <- 5
SUPER_RESPONSE_PCT <- 90
