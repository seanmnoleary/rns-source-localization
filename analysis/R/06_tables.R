# Manuscript and supporting tables, as CSV and as Word tables.
#   Table 1   cohort characteristics (from the workbook)
#   Table 2   5-year visit, all years, time-varying models (03_outcome_models.R)
#   Supplementary Table 1  LOCF logistic model with each covariate added
#   Supplementary Table 2  per-seizure source-localization processing
#   Supplementary Table 3  recorded visits with the device active (04_primary_model.R)
#   Supplementary Table 4  time-varying models: effect of distance at each follow-up year
# Output: output/tables/Table1_cohort.csv, output/supplement/TableS1-S4 CSVs,
#         output/Tables.docx and output/supplement/Supporting_Information.docx (Supplementary Tables 1-4 and Supplementary Figure 9)
# Needs 00, 01, 02, 03 and 04 to have run.

suppressPackageStartupMessages({ library(dplyr) })
source(file.path("R", "config.R"))
f1 <- function(x) sprintf("%.1f", x); f2 <- function(x) sprintf("%.2f", x)
fp <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<.001", sub("^0", "", sprintf("%.3f", p))))
npct <- function(k, n) sprintf("%d (%.1f)", k, 100 * k / n)

## Table 1: cohort -------------------------------------------------------------------
oc <- read.csv(file.path(DATA_DIR, "outcomes_long.csv"), check.names = FALSE)
oc$patient <- sub("[LR]$", "", oc$ID)
pt <- oc[!duplicated(oc$patient), ]; n <- nrow(pt)
txt <- as.character(oc$`mean monthly sz over three months`)
oc$recorded <- !is.na(suppressWarnings(as.numeric(sub("^\\s*([0-9.]+).*", "\\1", txt))))
fu <- oc %>% filter(recorded) %>% group_by(patient) %>% summarise(fu = max(`Years follow-up`), .groups = "drop")
et <- trimws(pt$Etiology)
etio <- ifelse(et %in% c("Idiopathic", "Genetic"), "Idiopathic/genetic",
               ifelse(et %in% c("TBI", "Structural/ Lesional"), "Structural/lesional", "Immune/infection"))
lobe_raw <- tolower(trimws(pt$`Onset Lobe`))
lobe <- ifelse(grepl("temporal", lobe_raw) & !grepl("occipital|parietal|insul", lobe_raw), "Temporal", "Extratemporal")
ub <- tolower(trimws(pt$`Unilateral vs bilateral implants/ seizures`))
# same rule as 02_models.R: bilateral or multifocal implants named as such; all others unilateral
ub <- ifelse(grepl("^bi|hippocamp.*temporal|\\+|/", ub) & !grepl("^uni|^unilteral", ub), "Bilateral/multifocal", "Unilateral")
lt <- tolower(trimws(pt$`Lead types`))
loc <- tolower(trimws(pt$`means of localization`))
dist <- read.csv(file.path(TABLE_DIR, "five_year_data.csv"))
age <- as.numeric(pt$Age); pre <- as.numeric(pt$`Pre RNS SZ freq`)
msr <- function(x, d = 1) sprintf("%s (%s); median %s (range %s-%s)", formatC(mean(x), format = "f", digits = d),
                                  formatC(sd(x), format = "f", digits = d), formatC(median(x), format = "f", digits = d),
                                  formatC(min(x), format = "f", digits = d), formatC(max(x), format = "f", digits = d))
t1 <- rbind(
  c("Patients", as.character(n)),
  c("Male sex, n (%)", npct(sum(pt$Sex == "M"), n)),
  c("Age at RNS placement, y, mean (SD)", msr(age)),
  c("Etiology, n (%)", ""),
  c("  Idiopathic/genetic", npct(sum(etio == "Idiopathic/genetic"), n)),
  c("  Structural/lesional", npct(sum(etio == "Structural/lesional"), n)),
  c("  Immune/infection", npct(sum(etio == "Immune/infection"), n)),
  c("Onset lobe, n (%)", ""),
  c("  Temporal", npct(sum(lobe == "Temporal"), n)),
  c("  Extratemporal", npct(sum(lobe == "Extratemporal"), n)),
  c("Prior resective surgery, n (%)", npct(sum(grepl("^yes", tolower(pt$`Resective Sx`))), n)),
  c("Prior vagus nerve stimulation, n (%)", npct(sum(tolower(pt$VNS) == "yes"), n)),
  c("Intracranial localization, n (%)", ""),
  c("  Stereo-EEG", npct(sum(loc == "seeg"), n)),
  c("  Subdural grid", npct(sum(loc == "grid"), n)),
  c("RNS lead types, n (%)", ""),
  c("  Strips", npct(sum(lt == "strips"), n)),
  c("  Depths", npct(sum(lt == "depths"), n)),
  c("  Combination", npct(sum(lt == "combo"), n)),
  c("Implant configuration, n (%)", ""),
  c("  Unilateral", npct(sum(ub == "Unilateral"), n)),
  c("  Bilateral/multifocal", npct(sum(ub == "Bilateral/multifocal"), n)),
  c("Baseline seizures per month, median (range)", sprintf("%g (%g-%g)", median(pre), min(pre), max(pre))),
  c("Follow-up, y, mean (SD)", msr(fu$fu)),
  c("Source-localized SOZ-to-lead distance at the 5-year visit, mm, mean (SD)", msr(dist$distance_mm)))
t1 <- data.frame(Characteristic = t1[, 1], Value = t1[, 2])
write.csv(t1, file.path(TABLE_DIR, "Table1_cohort.csv"), row.names = FALSE)

## Table 2: 5-year visit, all years, time-varying models ----------------------------------------------
mainm <- read.csv(file.path(TABLE_DIR, "main_models.csv")); yr <- read.csv(file.path(TABLE_DIR, "year_specific.csv"))
v5f <- read.csv(file.path(TABLE_DIR, "five_year.csv"))
sig2 <- function(x) ifelse(x >= 1e4, ">10,000", ifelse(x < 0.001, "<0.001", ifelse(x < 0.01, formatC(signif(x, 1), format = "fg"),
          ifelse(x >= 100, formatC(signif(x, 2), format = "fg", big.mark = ","), f2(x)))))
f2z <- function(x) sub("^-(0\\.00)$", "\\1", f2(x))
est3 <- function(o, e, l, h) { o <- rep_len(o, length(e))
  r <- ifelse(o == "Percent seizure reduction", sprintf("%s (%s to %s)", f2z(e), f2z(l), f2z(h)), sprintf("%s (%s to %s)", sig2(e), sig2(l), sig2(h)))
  # odds ratios without an interval come from models with unstable standard errors (03_outcome_models.R): not reported
  ifelse(is.na(l), ifelse(o == "Percent seizure reduction", f2z(e), "not estimable"), r) }
YRS2 <- c(1, 3, 5, 7, 9)
dif2 <- function(r, d = 1) sprintf("%.*f (%.*f to %.*f)", d, r$estimate, d, r$ci_low, d, r$ci_high)
T2 <- function(term, est = "", p = "") data.frame(Term = term, Estimate = est, P = p)
unit <- function(o) ifelse(o == "Percent seizure reduction", "RN units", "OR")
t2 <- rbind(
  T2("5-year visit (n = 15)"),
  T2("  Response, median difference (mm)", dif2(v5f[1, ]), fp(v5f$p_value[1])),
  T2("  Super-response, median difference (mm)", dif2(v5f[2, ]), fp(v5f$p_value[2])),
  T2("  Percent seizure reduction, Spearman ρ", dif2(v5f[3, ], 2), fp(v5f$p_value[3])),
  T2("All years, distance per 10 mm"),
  T2(sprintf("  %s, %s", mainm$outcome, unit(mainm$outcome)), est3(mainm$outcome, mainm$estimate, mainm$ci_low, mainm$ci_high), fp(mainm$p_value)),
  do.call(rbind, lapply(seq_len(nrow(mainm)), function(i) { m <- mainm[i, ]; y <- yr[yr$outcome == m$outcome & yr$year %in% YRS2, ]
    rbind(T2(sprintf("Time-varying model: %s, %s per 10 mm", tolower(m$outcome), unit(m$outcome))),
          T2("  Change over time (interaction)", sprintf("χ² = %.1f", m$interaction_chisq), fp(m$interaction_p)),
          T2(paste0("  Year ", y$year, " (n = ", y$n_patients, ")"), est3(m$outcome, y$estimate, y$ci_low, y$ci_high), fp(y$p_value))) })))
stopifnot(all(v5f$n == 15))
write.csv(t2, file.path(TABLE_DIR, "Table2_outcomes.csv"), row.names = FALSE)

## Supplementary Table 3: 5-year visit, and the device-on analyses ------------------------
five <- read.csv(file.path(TABLE_DIR, "five_year_results.csv"))
prim <- read.csv(file.path(TABLE_DIR, "primary_results.csv"))
sec  <- read.csv(file.path(TABLE_DIR, "secondary_results.csv"))
pct  <- function(b) sprintf("%+.0f%%", 100 * (10^b - 1))
s <- function(pat) sec[grepl(pat, sec$analysis, fixed = TRUE), ][1, ]
dif <- function(r, d = 1) sprintf("%.*f (%.*f to %.*f)", d, r$estimate, d, r$ci_low, d, r$ci_high)
R <- function(a, n, m, e, p) data.frame(Analysis = a, n = as.character(n), Measure = m, Estimate = e, P = p)
s2res <- rbind(
  R("Recorded 5-year visit with the device active (patients)", "", "", "", ""),
  R("  Super-response, yes vs no", five$n[2], "Median difference in distance, mm", dif(five[2, ]), fp(five$p_value[2])),
  R("  Percent seizure reduction", five$n[1], "Spearman ρ", dif(five[1, ], 2), fp(five$p_value[1])),
  R("All recorded visits with the device active, adjusted for onset lobe (patient-years)", "", "", "", ""),
  R("  Response", s("a. Response")$n_obs, "Odds ratio per 10 mm", dif(s("a. Response"), 2), fp(s("a. Response")$p_value)),
  R("  Super-response", s("a. Super-response")$n_obs, "Odds ratio per 10 mm", dif(s("a. Super-response"), 2), fp(s("a. Super-response")$p_value)),
  R("  Monthly seizure frequency vs baseline", prim$n_obs, "Change per 10 mm", sprintf("%s (%s to %s)", pct(prim$estimate), pct(prim$ci_low), pct(prim$ci_high)), fp(prim$p_value)))
write.csv(s2res, file.path(SUPP_DIR, "TableS3_device_on.csv"), row.names = FALSE)

## Supporting tables -----------------------------------------------------------------
sp <- read.csv(file.path(DATA_DIR, "seizure_processing.csv"))
s1 <- sp %>% transmute(Patient = patient, Seizure = seizure,
  Status = ifelse(status == "OK", "Localized", "Excluded: no IC ≥ 3 dB"),
  `Contacts used` = n_used, `Sampling rate (Hz)` = fs, ICs = ncomp, `Max ictal gain (dB)` = round(max_ictal_gain_db, 1),
  `ICs ≥ 3 dB` = n_ictal, `ICs localized` = n_retained, Sources = n_sources,
  `Peak x/y/z (tkrRAS, mm)` = ifelse(is.na(peak_x_tkr), "", sprintf("%.0f / %.0f / %.0f", peak_x_tkr, peak_y_tkr, peak_z_tkr)))
write.csv(s1, file.path(SUPP_DIR, "TableS2_seizure_processing.csv"), row.names = FALSE)

t3 <- read.csv(file.path(TABLE_DIR, "covariate_models.csv"))
term_label <- c("sexM" = "Male sex", "age10" = "Age, per 10 y", "etiologyStructural/Lesional" = "Etiology: structural/lesional",
  "etiologyImmune/Infection" = "Etiology: immune/infection", "lobeExtratemporal" = "Extratemporal onset",
  "factor(resective)1" = "Prior resective surgery", "factor(vns)1" = "Prior vagus nerve stimulation",
  "lead_typedepths" = "Lead type: depths (vs strips)", "lead_typecombo" = "Lead type: combination (vs strips)",
  "localizationgrid" = "Localization: subdural grid (vs sEEG)", "uni_bilBilateral/multifocal" = "Bilateral/multifocal",
  "pre_sz_log2" = "Baseline seizure frequency, per log2", "stim_patternbipole" = "Bipolar (vs lead-to-lead)",
  "stim_patternunipole" = "Unipolar (vs lead-to-lead)", "det_log2" = "Daily detections, per log2",
  "charge_dens" = "Charge density, per 1 uC/cm2", "burst1000" = "Burst duration, per 1000 ms", "current_ma" = "Current, per 1 mA",
  "freq100" = "Stimulation frequency, per 100 Hz", "cenobamate" = "Cenobamate prescription")
t3$label <- ifelse(grepl("^distance", t3$term), "Distance, per 10 mm (adjusted)",
                   ifelse(t3$term %in% names(term_label), term_label[t3$term], t3$term))
stable <- t3$ci_low > 1e-3 & t3$ci_high < 1e3 & (t3$ci_high - t3$ci_low) > 1e-3
stable <- stable & ave(stable, t3$covariate, FUN = all)   # one unstable term makes the whole model not estimable
s2 <- data.frame(`Covariate added` = t3$covariate, Term = t3$label,
  `OR (95% CI)` = ifelse(stable, sprintf("%.2f (%.2f to %.2f)", t3$OR, t3$ci_low, t3$ci_high), "not estimable"),
  P = ifelse(stable, fp(t3$p_value), ""),
  `Change in distance OR (%)` = ifelse(is.na(t3$dist_or_pct_change), "", sprintf("%+d", as.integer(t3$dist_or_pct_change))),
  check.names = FALSE)
write.csv(s2, file.path(SUPP_DIR, "TableS1_covariate_models.csv"), row.names = FALSE)

# Supplementary Table 4: effect of distance at every follow-up year
g <- function(o) { y <- yr[yr$outcome == o, ]; data.frame(e = est3(o, y$estimate, y$ci_low, y$ci_high), p = fp(y$p_value)) }
s5 <- cbind(data.frame(Year = 1:11, Patients = yr$n_patients[yr$outcome == "Response"]), g("Response"), g("Super-response"), g("Percent seizure reduction"))
names(s5) <- c("Year", "Patients", "Response, OR per 10 mm", "P", "Super-response, OR per 10 mm", "P ", "Percent reduction, rank-normal units per 10 mm", "P  ")
write.csv(s5, file.path(SUPP_DIR, "TableS4_time_varying.csv"), row.names = FALSE)

## Word tables (officer only) -----------------------------------------------------------
if (requireNamespace("officer", quietly = TRUE)) {
  add_tab <- function(doc, title, df) {
    doc <- officer::body_add_par(doc, title, style = "heading 2")
    officer::body_add_table(doc, df, style = "table_template", first_row = TRUE)
  }
  doc <- officer::read_docx()
  doc <- add_tab(doc, "Table 1. Characteristics of the 16 patients", t1)
  doc <- add_tab(doc, "Table 2. Source-localized SOZ-to-lead distance and outcome at 5 years, across all years, and by year", t2)
  print(doc, target = file.path(OUTPUT_DIR, "Tables.docx"))
  sd <- officer::read_docx()
  sd <- add_tab(sd, "Supplementary Table 1. LOCF logistic model of response with each covariate added", s2)
  sd <- add_tab(sd, "Supplementary Table 2. Source localization of each seizure", s1)
  sd <- add_tab(sd, "Supplementary Table 3. Distance and outcome in recorded visits with the device active", s2res)
  sd <- add_tab(sd, "Supplementary Table 4. Time-varying models: effect of distance at each follow-up year", s5)
  sd <- officer::body_add_par(sd, "Supplementary Figure 9. Agreement between seizure maps within each patient", style = "heading 2")
  sd <- officer::body_add_img(sd, file.path(SUPP_DIR, "FigureS9.png"), width = 3.5, height = 3.0)
  print(sd, target = file.path(SUPP_DIR, "Supporting_Information.docx"))
} else cat("officer not installed: Word tables skipped (CSV written)\n")
cat("Tables written.\n"); print(t2, right = FALSE)
