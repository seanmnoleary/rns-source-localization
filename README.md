# Source-localized seizure onset zone and RNS lead distance

Analysis code for a study of 16 patients with drug-resistant epilepsy who had intracranial EEG and then responsive neurostimulation (RNS).
It localizes seizure onset from ictal intracranial EEG, measures the distance from the source-localized seizure onset zone (SOZ) to the
RNS leads, and relates that distance to seizure outcome.

No patient data are included. [`input/README.md`](input/README.md) describes the files the code expects.

## Steps

| Folder | What it does |
|---|---|
| `localization/` | For each seizure: independent component analysis, component weights from ictal excess power (doubled for directed-h² network leaders), three-layer OpenMEEG head model and sLORETA. For each patient: consensus map, the voxel-wise minimum across seizures |
| `analysis/` | Distances, outcome models, figures and tables |
| `brain_views/` | Screenshots of the threeBrain viewers for Supplementary Figure 8 |
| `rave_module/` | The localization as a module of the RAVE dashboard, packaged as a Docker image ([how to run it](rave_module/README.md)) |

### 1. Localize the seizures

```bash
cd localization
bash build_bem_surfaces.sh         # FreeSurfer head-model surfaces, once per patient
Rscript ICA_Patient_Analysis.R     # all seizures in patient_runs.csv, about 3 to 4 hours for 40 seizures
```

The settings are at the top of `ICA_Patient_Analysis.R`: the `cfg` list, then the `CFG` list, which replaces some of its values. `CFG` holds
the values used. Preprocessing in RAVE, including a saved common average reference, has to be finished first.

`checks/check_lead_field.py` compares the lead field with the exact solution for a three-layer sphere. `checks/check_inverse.py` localizes
simulated dipoles through each patient's lead field.

### 2. Distances, models, figures and tables

```bash
cd analysis
Rscript run_all.R
```

About 10 to 15 minutes. Deidentified inputs are written to `analysis/data/` and results to `analysis/output/`. If the recordings are
available, component tables that do not exist yet are rebuilt first, which takes longer.

| Script | Contents |
|---|---|
| `R/config.R` | Settings and paths |
| `R/00_prepare_inputs.R` | Reads the workbook and maps, writes deidentified tables |
| `R/01_distances.R` | Distance from the consensus peak to the RNS leads at each visit: nearest contact for lead-to-lead programming, mean of the distances to all active contacts for unipolar and bipolar programming |
| `R/02_models.R` | Analysis set with the carry-forward rule, covariate models, and the models drawn in Figure 5 |
| `R/03_outcome_models.R` | 5-year visit, all years and time-varying models; the same models in recorded visits only, in visits with the device active, and with per-hemisphere foci |
| `R/04_primary_model.R` | Seizure frequency, response, super-response and the 5-year visit in recorded visits with the device active |
| `R/05_figures.R`, `R/06_tables.R` | Figures 1 to 5, Supplementary Figures 3 and 9, and all tables |
| `R/07_all_maps_figure.R` | Supplementary Figure 8 |
| `method_stages/` | Supplementary Figures 1, 2 and 4 to 7, and the share of low-frequency components and weight |

### 3. Brain views (Supplementary Figure 8)

```bash
cd localization && Rscript three_brain_run.R          # interactive threeBrain viewers
cd ../brain_views && python views_with_source_volume.py
```

Then run `analysis/run_all.R` again.

## Notes

- `R/02_models.R` adapts statistical code by Matt Wierzbicki.
- Software versions are in [`SOFTWARE_VERSIONS.md`](SOFTWARE_VERSIONS.md).
