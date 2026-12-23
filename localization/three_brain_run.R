# Interactive threeBrain viewers (HTML) for every subject and seizure in the patient CSV.
# Run after ICA_Patient_Analysis.R, from this folder: Rscript three_brain_run.R
source("threebrain_viewer.R")

input    <- Sys.getenv("RNS_INPUT_DIR", file.path("..", "input"))
csv_path <- Sys.getenv("RNS_PATIENT_CSV", file.path(input, "patient_runs.csv"))
out_base <- Sys.getenv("RNS_SOURCE_MAPS_DIR", file.path(input, "source_localization"))
raw_base <- file.path(Sys.getenv("RNS_RAVE_ROOT", file.path(input, "rave_data")), "raw_dir")

viewer_from_csv(csv_path, out_base, raw_base)
