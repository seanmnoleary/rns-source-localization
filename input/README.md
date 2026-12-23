# Input files

Patient data are not in this repository. Put the files here, or point to them with the environment variables in the
last column. Git ignores everything in this folder except this file and `patient_settings_TEMPLATE.R`.

Patients are identified by study codes: `PTRNS` followed by two digits. A focus code can end in `L` or `R`.

| File or folder | Contents | Variable |
|---|---|---|
| `patient_settings.R` | Patient-specific settings; copy `patient_settings_TEMPLATE.R` | |
| `patient_runs.csv` | One row per seizure to localize | `RNS_PATIENT_CSV` |
| `rave_data/` | RAVE root with `data_dir/` (project `RNS_Study`) and `raw_dir/` | `RNS_RAVE_ROOT` |
| `outcomes.xlsx` | Outcome workbook, sheet `Full 4 stats` | `RNS_WORKBOOK`, `RNS_WORKBOOK_SHEET` |
| `source_localization/` | Output of `localization/ICA_Patient_Analysis.R` | `RNS_SOURCE_MAPS_DIR` |
| `source_localization/outcome_analysis/` | Two tables described below | `RNS_SOURCE_LOC_DIR` |
| `source_maps_update/` | Optional: maps that replace those of the same patient in `source_localization/`, same layout | `RNS_MAPS_UPDATE_DIR` |
| `views_with_source_volume/` | Output of `brain_views/views_with_source_volume.py` | `RNS_VIEWS_DIR` |
| `cache_volume/` | Head-model cache, written by the localization | `RNS_CACHE_DIR` |

`RNS_INPUT_DIR` moves the whole folder. `RNS_PYTHON` sets the Python used by the localization. `RNS_RAVE_DATA` can point directly to the RAVE project folder.

## `patient_runs.csv`

Used columns: `subject_code`, `project_name`, `epoch_file_name`, `load_electrodes` (such as `1-19,21-23`), `reference_name` (`car`),
`time_window` (seconds around onset, `-2,2`), `condition` (`sz1`, `sz2`, ...), `baseline`, `baseline_duration` (10), and the optional
`Resect` and `SOZ` electrode lists.

## `outcomes.xlsx`

One row per focus and follow-up year. Column names must match exactly, including their spelling:

`ID`, `Sex`, `Age`, `Etiology`, `Resective Sx`, `VNS`, `Onset Lobe`, `Lead types`, `means of localization`,
`Unilateral vs bilateral implants/ seizures`, `Pre RNS SZ freq`, `Years follow-up`, `Stim Pattern`,
`Eucledian distance (mean to all for mono/bi. Closest for lead to lead) active contacts`,
`Detections/Stimulations (per day as PDMS reported)`, `Charge Density`, `Burst duration`, `Current`, `Frequency`,
`Cenobamate use? (y/n)`, `mean monthly sz over three months`, `% reduction`, `Response?`, `Super Response?`

- `% reduction` is a fraction (0.5 is a 50% reduction). `Response?` and `Super Response?` are `yes` or `no`.
- `mean monthly sz over three months` holds a number, or text for a missing year: `Recency` for a year not yet reached, or a note
  containing `deceased`, `RNS off` or `battery died`.
- Columns named `Name`, `MRN` and `RNS Date` are dropped when the workbook is read and are never written to `analysis/data/`.

## Tables in `outcome_analysis/`

| File | Columns used |
|---|---|
| `rns_lead_coordinates_resolved.csv` | `subject_code`, `contact` (1-8), `x_tkr`, `y_tkr`, `z_tkr` (FreeSurfer surface RAS, mm), `FSLabel` |
| `subject_proximity_outcome.csv` | `subject_code`, `n_seizures`, `mean_pairwise_spearman`, `peak_x_tkr`, `peak_y_tkr`, `peak_z_tkr`, `peak_to_lead_mm` |

The code that writes these two tables is not included. The first holds the RNS contact coordinates in the
patient's own FreeSurfer space. The second holds the consensus peak, also in `subject_summary_ALL_SEIZURES_VOLUME.csv`, and its distance
to the nearest contact.
