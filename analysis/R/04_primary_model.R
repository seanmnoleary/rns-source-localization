# Analyses in recorded visits with the device active (Supplementary Table 3):
#   log10 seizure-frequency ratio ~ distance (per 10 mm) + ns(year, 2) + onset lobe + (1 | patient), with a patient bootstrap;
#   the same model with per-hemisphere foci; logistic models of response and super-response;
#   distance against percent seizure reduction and super-response at a recorded 5-year visit.
# Needs 00_prepare_inputs.R and 01_distances.R (both focus definitions) to have run.
# Writes output/tables/primary_results.csv, secondary_results.csv, five_year_results.csv and five_year_data.csv.

suppressPackageStartupMessages({ library(dplyr); library(lme4); library(lmerTest); library(splines) })
source(file.path("R", "config.R"))
set.seed(20261210)
OFFSET <- 0.5          # seizures/month added to numerator and denominator
N_BOOT <- 2000

## 1. Outcome dataset: observed patient-years only ---------------------------
oc <- read.csv(file.path(DATA_DIR, "outcomes_long.csv"), check.names = FALSE)
oc$patient <- sub("[LR]$", "", oc$ID)
py <- oc[!duplicated(paste(oc$patient, oc$`Years follow-up`)), ]   # outcomes are shared across foci
txt <- as.character(py$`mean monthly sz over three months`)
d <- data.frame(
  patient  = py$patient,
  year     = as.integer(py$`Years follow-up`),
  monthly  = suppressWarnings(as.numeric(sub("^\\s*([0-9.]+).*", "\\1", txt))),  # NA for death/move/recency text
  baseline = as.numeric(py$`Pre RNS SZ freq`),
  note     = txt,
  lobe_raw = tolower(trimws(py$`Onset Lobe`)))
# Device status: visits with the RNS off or a depleted battery are "off", unless the note says to count the year as active.
d$device_off <- grepl("rns off|rns turned off|battery died", d$note, ignore.case = TRUE) &
                !grepl("count as active", d$note, ignore.case = TRUE)
d$lobe <- factor(ifelse(grepl("temporal", d$lobe_raw) & !grepl("occipital|parietal|insul", d$lobe_raw),
                        "Temporal", "Extratemporal"), levels = c("Temporal", "Extratemporal"))
d$logratio  <- log10((d$monthly + OFFSET) / (d$baseline + OFFSET))
d$response  <- as.integer(1 - d$monthly / d$baseline >= 0.5)
d$super     <- as.integer(1 - d$monthly / d$baseline >= 0.9)

# distance at each visit, averaged over a patient's foci (01_distances.R)
dist_for <- function(def) {
  read.csv(file.path(DATA_DIR, paste0("focus_year_distance_", def, ".csv"))) %>%
    group_by(patient, year) %>% summarise(distance_mm = mean(distance_mm), .groups = "drop")
}
add_dist <- function(dd, dist) { dd$distance_mm <- dist$distance_mm[match(paste(dd$patient, dd$year), paste(dist$patient, dist$year))]; dd$dist10 <- dd$distance_mm / 10; dd }
dist_primary <- dist_for("consensus")
# Recorded visits with the device active
obs <- add_dist(d[!is.na(d$monthly) & !d$device_off, ], dist_primary)
cat("Primary data (therapy on):", nrow(obs), "patient-years from", length(unique(obs$patient)), "patients;",
    sum(obs$monthly == 0), "seizure-free years; device-off years excluded:", sum(!is.na(d$monthly) & d$device_off), "\n")
print(d[!is.na(d$monthly) & d$device_off, c("patient", "year", "monthly", "note")])

## 2. Seizure-frequency model ------------------------------------------------
YB <- ns(obs$year, df = 2)                        # basis kept for prediction
yb <- function(y) { b <- predict(YB, y); colnames(b) <- c("yB1", "yB2"); b }
fit_lmm <- function(dd) { dd <- cbind(dd, yb(dd$year)); lmerTest::lmer(logratio ~ dist10 + yB1 + yB2 + lobe + (1 | patient), data = dd, REML = TRUE) }
m1 <- fit_lmm(obs)
co <- summary(m1)$coefficients["dist10", ]
ci_wald <- co["Estimate"] + c(-1, 1) * qt(0.975, co["df"]) * co["Std. Error"]

boot <- replicate(N_BOOT, {
  ids <- sample(unique(obs$patient), replace = TRUE)
  bd <- do.call(rbind, lapply(seq_along(ids), function(i) transform(obs[obs$patient == ids[i], ], patient = paste0(ids[i], "_", i))))
  tryCatch(suppressMessages(suppressWarnings(fixef(fit_lmm(bd))["dist10"])), error = function(e) NA_real_)
})
ci_boot <- quantile(boot, c(0.025, 0.975), na.rm = TRUE)

primary <- data.frame(
  analysis = "Primary: log10 seizure ratio, LMM, therapy-on visits, consensus distance",
  term = "distance per 10 mm", estimate = co["Estimate"], ci_low = ci_wald[1], ci_high = ci_wald[2],
  df = co["df"], p_value = co["Pr(>|t|)"], boot_ci_low = ci_boot[1], boot_ci_high = ci_boot[2],
  boot_ok = sum(!is.na(boot)), n_obs = nobs(m1), n_patients = length(unique(obs$patient)),
  pct_change_per_10mm = 100 * (10^co["Estimate"] - 1), row.names = NULL)
write.csv(primary, file.path(TABLE_DIR, "primary_results.csv"), row.names = FALSE)
cat("\nPrimary model:\n"); print(summary(m1)$coefficients, digits = 3)
cat("Singular fit:", isSingular(m1), "\n")

## 3. Response, super-response and per-hemisphere foci -------------------------------------
sec <- list()
row <- function(analysis, term, est, lo, hi, p, n, scale) data.frame(analysis, term, estimate = est, ci_low = lo, ci_high = hi, p_value = p, n_obs = n, scale)
lmm_row <- function(m, label, term = "dist10", tlabel = "distance per 10 mm") {
  c2 <- summary(m)$coefficients[term, ]
  ci <- c2["Estimate"] + c(-1, 1) * qt(0.975, c2["df"]) * c2["Std. Error"]
  row(label, tlabel, c2["Estimate"], ci[1], ci[2], c2["Pr(>|t|)"], nobs(m), "log10 ratio (beta)")
}
glmm_row <- function(dd, y, label) {
  dd <- cbind(dd, yb(dd$year))
  m <- glmer(as.formula(paste(y, "~ dist10 + yB1 + yB2 + lobe + (1 | patient)")), family = binomial, data = dd,
             control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
  c2 <- summary(m)$coefficients["dist10", ]
  row(label, "distance per 10 mm", exp(c2["Estimate"]), exp(c2["Estimate"] - 1.96 * c2["Std. Error"]),
      exp(c2["Estimate"] + 1.96 * c2["Std. Error"]), c2["Pr(>|z|)"], nobs(m), "odds ratio")
}
sec[[length(sec) + 1]] <- glmm_row(obs, "response", "a. Response (>=50%), logistic GMM, therapy-on visits")
sec[[length(sec) + 1]] <- glmm_row(obs, "super", "a. Super-response (>=90%), logistic GMM, therapy-on visits")
obs_h <- add_dist(d[!is.na(d$monthly) & !d$device_off, ], dist_for("per_hemisphere"))
sec[[length(sec) + 1]] <- lmm_row(fit_lmm(obs_h), "b. Primary model, per-hemisphere foci")
secondary <- do.call(rbind, sec); rownames(secondary) <- NULL
write.csv(secondary, file.path(TABLE_DIR, "secondary_results.csv"), row.names = FALSE)
cat("\nSecondary analyses:\n"); print(secondary, digits = 3)

## 4. Five-year endpoint ------------------------
# Spearman correlation between distance and percent seizure reduction at 5 years, and
# super-responders (>= 90%) against others. Only visits recorded at year 5 with the device active.
d$pct <- 100 * (1 - d$monthly / d$baseline)
obs$pct <- 100 * (1 - obs$monthly / obs$baseline)
fisher_ci <- function(r, n) tanh(atanh(r) + c(-1, 1) * qnorm(0.975) / sqrt(n - 3))
spear <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); n <- sum(ok)
  t <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  ci <- if (n > 3) fisher_ci(unname(t$estimate), n) else c(NA, NA)
  data.frame(n = n, rho = unname(t$estimate), ci_low = ci[1], ci_high = ci[2], p_value = t$p.value)
}

# every patient listed, with the year-5 status of those without a therapy-on year-5 visit
y5 <- data.frame(patient = sort(unique(d$patient)))
# distance at year 5; for a patient who died earlier, at the last visit
last5 <- sapply(y5$patient, function(p) max(d$year[d$patient == p & d$year <= FIVE_YEAR & !grepl("deceas", d$note, ignore.case = TRUE)]))
y5$distance_year <- last5
y5$distance_mm <- dist_primary$distance_mm[match(paste(y5$patient, last5), paste(dist_primary$patient, dist_primary$year))]; stopifnot(!anyNA(y5$distance_mm))
v5 <- d[d$year == FIVE_YEAR, ]
y5$pct_reduction_5y <- obs$pct[obs$year == FIVE_YEAR][match(y5$patient, obs$patient[obs$year == FIVE_YEAR])]
y5$status_5y <- ifelse(!is.na(y5$pct_reduction_5y), "therapy on",
                ifelse(y5$patient %in% v5$patient[v5$device_off], "device off",
                       paste("no visit:", tolower(trimws(v5$note[match(y5$patient, v5$patient)])))))
y5$group_5y <- ifelse(is.na(y5$pct_reduction_5y), NA,
                      ifelse(y5$pct_reduction_5y >= SUPER_RESPONSE_PCT, "Super responder", "Other"))
y5$lobe <- d$lobe[match(y5$patient, d$patient)]
write.csv(y5, file.path(TABLE_DIR, "five_year_data.csv"), row.names = FALSE)
f5 <- y5[!is.na(y5$pct_reduction_5y), ]
s5 <- spear(f5$distance_mm, f5$pct_reduction_5y)
sr <- f5$distance_mm[f5$group_5y == "Super responder"]; ot <- f5$distance_mm[f5$group_5y == "Other"]
w5 <- suppressWarnings(wilcox.test(sr, ot, conf.int = TRUE, exact = !any(duplicated(c(sr, ot)))))
five <- rbind(
  data.frame(analysis = "5-year Spearman, distance vs % reduction (therapy-on year-5 visits)", s5[, c("n", "rho", "ci_low", "ci_high", "p_value")]),
  data.frame(analysis = "5-year super responders vs others, distance (Wilcoxon; Hodges-Lehmann difference, mm)",
             n = nrow(f5), rho = unname(w5$estimate), ci_low = w5$conf.int[1], ci_high = w5$conf.int[2], p_value = w5$p.value))
names(five)[3] <- "estimate"
five$detail <- c("", sprintf("median SR %.1f mm (n=%d), other %.1f mm (n=%d)", median(sr), length(sr), median(ot), length(ot)))
write.csv(five, file.path(TABLE_DIR, "five_year_results.csv"), row.names = FALSE)
cat("\nFive-year endpoint:\n"); print(five, digits = 3)
cat("Year-5 status:\n"); print(table(y5$status_5y))
