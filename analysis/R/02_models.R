################################################################################
# Mixed-effects outcome models.
#   - builds the analysis set: one row per patient-year, last observation carried forward except after death,
#     after battery depletion or before the follow-up year is reached;
#   - response model with each covariate added one at a time (Supplementary Table 1);
#   - time-varying models used for the predictions in Figure 5.
# The exposure is the distance from 01_distances.R, joined by focus and year. Needs 00 and 01 to have run.
################################################################################

## 0. Packages #################################################################
suppressPackageStartupMessages({
  library(dplyr)
  library(splines)   # ns() natural-spline basis for duration of therapy
  library(lme4)      # glmer / lmer mixed-effects models
})

## 1. Read and parse the deidentified spreadsheet ##############################

source(file.path("R", "config.R"))
raw <- read.csv(file.path(DATA_DIR, "outcomes_long.csv"), check.names = FALSE)
fyd <- read.csv(file.path(DATA_DIR, paste0("focus_year_distance_", PRIMARY_FOCUS_DEFINITION, ".csv")))
raw$distance_mm <- fyd$distance_mm[match(paste(raw$ID, raw$`Years follow-up`), paste(fyd$focus, fyd$year))]
raw$distance_mm[is.na(raw$`Stim Pattern`)] <- NA     # years without a recorded visit are filled by the carry-forward rule below

# Patient / focus identifiers: IDs ending in L/R are the two foci of one patient
raw <- raw %>%
  mutate(
    id_str  = as.character(ID),
    patient = sub("[LR]$", "", id_str),   # PTRNS01L/R -> PTRNS01
    focus   = id_str,
    year    = as.integer(`Years follow-up`)
  )

d <- raw %>%
  mutate(
    # ---- outcomes ("Recency" and free-text death notes parse to NA) ----
    pct_reduction  = suppressWarnings(as.numeric(`% reduction`)),          # -0.96..1.0
    response       = tolower(trimws(as.character(`Response?`))),
    response       = ifelse(response %in% c("yes","no"),
                            as.integer(response == "yes"), NA_integer_),
    super_resp     = tolower(trimws(as.character(`Super Response?`))),
    super_resp     = ifelse(super_resp %in% c("yes","no"),
                            as.integer(super_resp == "yes"), NA_integer_),
    # ---- censoring flags hidden in the monthly-frequency text column ----
    monthly_sz_txt = as.character(`mean monthly sz over three months`),
    death_note     = grepl("deceas|died", monthly_sz_txt, ignore.case = TRUE),   # death, or "battery died": year dropped
    recency_row    = grepl("^recency$", trimws(monthly_sz_txt), ignore.case = TRUE),
    # ---- exposure: contact-to-SOZ distance (mm) ----
    distance       = distance_mm,
    # ---- time-varying programming parameters and cenobamate ----
    det_per_day    = suppressWarnings(as.numeric(`Detections/Stimulations (per day as PDMS reported)`)),
    charge_dens    = suppressWarnings(as.numeric(`Charge Density`)),
    burst_dur      = suppressWarnings(as.numeric(`Burst duration`)),
    current_ma     = suppressWarnings(as.numeric(`Current`)),
    stim_freq      = suppressWarnings(as.numeric(`Frequency`)),
    cenobamate     = as.integer(tolower(trimws(as.character(`Cenobamate use? (y/n)`))) == "yes"),
    # ---- static preoperative covariates ----
    pre_sz_freq    = suppressWarnings(as.numeric(`Pre RNS SZ freq`)),
    sex            = factor(Sex),
    age            = suppressWarnings(as.numeric(Age)),
    etiology_raw   = trimws(as.character(Etiology)),
    resective      = as.integer(grepl("^yes", trimws(as.character(`Resective Sx`)), ignore.case = TRUE)),
    vns            = as.integer(tolower(trimws(as.character(VNS))) == "yes"),
    lobe_raw       = tolower(trimws(as.character(`Onset Lobe`))),
    lead_type_raw  = tolower(trimws(as.character(`Lead types`))),
    localization_raw = tolower(trimws(as.character(`means of localization`))),
    uni_bil_raw    = tolower(trimws(as.character(`Unilateral vs bilateral implants/ seizures`))),
    stim_pattern   = tolower(trimws(as.character(`Stim Pattern`)))
  )

# Harmonized categorical covariates
d <- d %>%
  mutate(
    etiology = case_when(
      etiology_raw %in% c("Idiopathic","Genetic")          ~ "Idiopathic/Genetic",
      etiology_raw %in% c("TBI","Structural/ Lesional")    ~ "Structural/Lesional",
      TRUE                                                 ~ "Immune/Infection"),
    etiology = factor(etiology, levels = c("Idiopathic/Genetic","Structural/Lesional","Immune/Infection")),
    lobe     = ifelse(grepl("temporal", lobe_raw) & !grepl("occipital|parietal|insul", lobe_raw),
                      "Temporal", "Extratemporal"),
    lobe     = factor(lobe, levels = c("Temporal","Extratemporal")),
    uni_bil  = case_when(
      grepl("^uni|^unilteral", uni_bil_raw)                            ~ "Unilateral",
      grepl("^bi|hippocamp.*temporal|\\+|/", uni_bil_raw)              ~ "Bilateral/multifocal",
      TRUE                                                             ~ NA_character_),
    uni_bil       = factor(uni_bil, levels = c("Unilateral","Bilateral/multifocal")),
    lead_type     = factor(lead_type_raw, levels = c("strips","depths","combo")),
    localization  = factor(localization_raw, levels = c("seeg","grid")),
    stim_pattern  = factor(stim_pattern, levels = c("lead-lead","bipole","unipole")),
    distance10    = distance / 10        # exposure scaled per 10 mm
  )

## 2. Censoring and last-observation-carried-forward imputation ################

# LOCF within focus, in year order; leading NAs stay NA; "Recency" (immature
# follow-up) and death-note rows are never imputed.
locf_na <- function(x) {
  nas <- is.na(x)
  if (!any(nas)) return(list(x = x, filled = rep(0L, length(x))))
  r <- x
  for (i in seq_along(x)) if (is.na(r[i]) && i > 1L) r[i] <- r[i - 1L]
  list(x = r, filled = as.integer(nas & !is.na(r)))
}

d <- d %>% arrange(focus, year)
no_fill <- d$death_note | d$recency_row
for (v in c("pct_reduction","response","super_resp","distance","det_per_day",
            "charge_dens","burst_dur","current_ma","stim_freq","cenobamate")) {
  newv <- as.numeric(d[[v]]); newv[no_fill] <- NA_real_
  newf <- rep(0L, nrow(d))
  for (f in unique(d$focus)) {
    idx  <- which(d$focus == f)
    res  <- locf_na(newv[idx])
    newv[idx] <- res$x; newf[idx] <- res$filled
  }
  newv[no_fill] <- NA_real_; newf[no_fill] <- 0L
  d[[paste0(v, "_locf")]] <- newf
  d[[v]] <- newv
}

# Row status: recency and death rows excluded from all modeling
d <- d %>%
  mutate(row_status = case_when(
    death_note  ~ "death",
    recency_row ~ "recency",
    pct_reduction_locf == 1L | response_locf == 1L ~ "locf",
    is.na(pct_reduction) & is.na(response)         ~ "other_missing",
    TRUE ~ "observed"))

## 3. Analysis set: one row per patient-year (132) ##

da <- d %>% filter(!row_status %in% c("recency","death"))

dp <- da %>%                                   # one row per patient-year
  group_by(patient, year) %>%
  summarise(
    response      = first(response),           # outcomes shared across foci
    super_resp    = first(super_resp),
    pct_reduction = first(pct_reduction),
    distance10    = mean(distance10, na.rm = TRUE),
    sex = first(sex), age = first(age), etiology = first(etiology),
    lobe = first(lobe), resective = first(resective), vns = first(vns),
    lead_type = first(lead_type), localization = first(localization),
    uni_bil = first(uni_bil), pre_sz_freq = first(pre_sz_freq),
    stim_pattern = first(stim_pattern), cenobamate = first(cenobamate),
    det_per_day  = mean(det_per_day,  na.rm = TRUE),
    charge_dens  = mean(charge_dens,  na.rm = TRUE),
    burst_dur    = mean(burst_dur,    na.rm = TRUE),
    current_ma   = mean(current_ma,   na.rm = TRUE),
    stim_freq    = mean(stim_freq,    na.rm = TRUE),
    .groups = "drop") %>%
  mutate(
    age10       = age / 10,                    # per 10 years
    pre_sz_log2 = log2(pmax(pre_sz_freq, 1)),  # pre-RNS seizure frequency, log2
    det_log2    = log2(pmax(det_per_day, 1)),  # daily detections, log2
    burst1000   = burst_dur / 1000,            # per 1000 ms
    freq100     = stim_freq / 100,             # per 100 Hz
    # rank-based inverse-normal transform of percent seizure reduction
    pct_rin = qnorm((rank(pct_reduction, na.last = "keep") - 0.5) / sum(!is.na(pct_reduction))))

cat("Analysis set:", nrow(dp), "patient-timepoints;",
    sum(dp$response, na.rm = TRUE), "responses;",
    sum(dp$super_resp, na.rm = TRUE), "super-responses\n")

# Natural-spline basis for duration of therapy (3 df, knots at the 33rd/66th
# percentiles of observed follow-up years)
yb <- ns(dp$year, knots = quantile(dp$year, c(.33, .66)),
         Boundary.knots = range(dp$year))
colnames(yb) <- paste0("yearB", seq_len(ncol(yb)))
dp <- cbind(dp, yb)

## 4. Response model without covariates, and with each covariate added #########
# Duration of therapy (natural spline, 3 df), distance (at that visit, per 10 mm) and a patient random intercept.

stopifnot(!anyNA(dp$distance10), !anyNA(dp$stim_pattern))
m_response <- glmer(response ~ distance10 + yearB1 + yearB2 + yearB3 + (1|patient),
                    family = binomial, data = dp)

# Primary-outcome (response) model with each covariate added individually,
# one at a time, to avoid overfitting. Reported: each covariate's association
# with response AND the distance OR with that covariate in the model.

covs <- list(
  c("Sex", "sex"),
  c("Age at RNS placement (per 10 y)", "age10"),
  c("Etiology", "etiology"),
  c("Lobe of seizure onset", "lobe"),
  c("Prior resective epilepsy surgery", "factor(resective)"),
  c("Prior vagus nerve stimulation", "factor(vns)"),
  c("Lead type", "lead_type"),
  c("Means of seizure localization", "localization"),
  c("Unilateral vs bilateral/multifocal", "uni_bil"),
  c("Pre-RNS seizure frequency (per log2)", "pre_sz_log2"),
  c("Electrographic configuration", "stim_pattern"),
  c("Mean daily detections (per log2)", "det_log2"),
  c("Charge density (per 1 uC/cm2)", "charge_dens"),
  c("Burst duration (per 1000 ms)", "burst1000"),
  c("Current (per 1 mA)", "current_ma"),
  c("Stimulation frequency (per 100 Hz)", "freq100"),
  c("Cenobamate prescription", "cenobamate"))

rows <- list()
for (cv in covs) {
  f <- as.formula(paste("response ~ distance10 +", cv[2],
                        "+ yearB1 + yearB2 + yearB3 + (1|patient)"))
  fit <- try(glmer(f, family = binomial, data = dp), silent = TRUE)
  if (inherits(fit, "try-error")) {
    rows[[length(rows) + 1]] <- data.frame(covariate = cv[1], term = cv[2],
      OR = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_,
      n = NA_integer_, dist_or_pct_change = NA_real_,
      note = "model failed to converge")
    next
  }
  cc <- summary(fit)$coefficients
  spline_terms <- c("distance10", paste0("yearB", 1:3), "(Intercept)")
  other_terms  <- rownames(cc)[!rownames(cc) %in% spline_terms]
  for (t in c("distance10", other_terms)) {
    rows[[length(rows) + 1]] <- data.frame(
      covariate = cv[1],
      term      = if (t == "distance10") "distance (per 10 mm) [adjusted]" else t,
      OR        = exp(cc[t, "Estimate"]),
      ci_low    = exp(cc[t, "Estimate"] - 1.96*cc[t, "Std. Error"]),
      ci_high   = exp(cc[t, "Estimate"] + 1.96*cc[t, "Std. Error"]),
      p_value   = cc[t, "Pr(>|z|)"],
      n         = nobs(fit),
      dist_or_pct_change = if (t == "distance10") NA_real_ else NA_real_,
      note = "")
  }
}
table3 <- do.call(rbind, rows)

main_or <- exp(summary(m_response)$coefficients["distance10", "Estimate"])
adj <- table3$term == "distance (per 10 mm) [adjusted]"
table3$dist_or_pct_change[adj] <- round(100*(table3$OR[adj]/main_or - 1))
table3$note <- ifelse(!is.na(table3$OR) & table3$ci_high/table3$ci_low > 1000,
  "extremely wide CI: sparse data/quasi-separation; interpret cautiously", "")

write.csv(table3, file.path(TABLE_DIR, "covariate_models.csv"), row.names = FALSE)
cat("\n--- One-at-a-time covariate models (response) ---\n")
print(table3[, c("covariate","term","OR","ci_low","ci_high","p_value","n")], digits = 2)



## 5. Time-varying models: distance-by-duration interaction, all three outcomes #
# The tests and yearly effects are in 03_outcome_models.R; these fits give the predicted curves of Figure 5.

m_response_int <- glmer(response   ~ distance10*(yearB1 + yearB2 + yearB3) + (1|patient),
                        family = binomial, data = dp,
                        control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000)))
m_super_int    <- glmer(super_resp  ~ distance10*(yearB1 + yearB2 + yearB3) + (1|patient),
                        family = binomial, data = dp,
                        control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000)))
m_pctred_int   <- lmer(pct_rin      ~ distance10*(yearB1 + yearB2 + yearB3) + (1|patient), data = dp)

kq <- quantile(dp$year, c(.33, .66)); bk <- range(dp$year)

saveRDS(list(dp = dp, kq = kq, bk = bk, m_response_int = m_response_int, m_super_int = m_super_int, m_pctred_int = m_pctred_int),
        file.path(TABLE_DIR, "models_consensus.rds"))
