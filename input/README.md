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
| `source_localization/outcome_analysis/` | RNS contact coordinates, described below | `RNS_SOURCE_LOC_DIR` |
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
- `Stim Pattern` is `lead-lead`, `unipole` or `bipole` (the programming at that visit, which sets how distance is measured), and empty
  for a year not yet reached.
- Columns named `Name`, `MRN` and `RNS Date` are dropped when the workbook is read and are never written to `analysis/data/`.

## RNS contact coordinates

`outcome_analysis/rns_lead_coordinates_resolved.csv` has one row per RNS contact: `subject_code`, `contact` (1-8), `x_tkr`, `y_tkr`, `z_tkr`
(the patient's own FreeSurfer surface RAS, mm) and `FSLabel`. The code that writes this table is not included.

The consensus peaks come from `subject_summary_ALL_SEIZURES_VOLUME.csv`, which the localization writes.
