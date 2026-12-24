# Main outcome analysis:
#   - outcome order: response (>=50%) primary, super-response (>=90%) secondary, percent reduction third;
#   - last observation carried forward for every missing year except after death or before the
#     follow-up year is reached ("Recency");
#   - time-varying model: the effect of source-localized distance may change with duration of therapy.
# The models are those of 02_models.R (logistic / rank-normal linear mixed models, 3-df natural spline
# of duration, patient random intercept); this script adds the checks around them:
#   1. overall distance effect, interaction test and year-specific effects, all three outcomes
#   2. the same outcomes at the 5-year visit under the same carry-forward rule
#   3. recorded visits only, recorded visits with the device active, per-hemisphere foci, and visits after battery
#      depletion added back
# Needs 00, 01 (both definitions) and 02 to have run.
# Writes main_models, year_specific, five_year, five_year_data_carried, rates_by_year and sensitivity .csv to output/tables/

suppressPackageStartupMessages({ library(dplyr); library(lme4); library(splines) })
source(file.path("R", "config.R"))
CTRL <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

## Data: the 02_models.R analysis set, plus flags read from the workbook notes --------------------
mods <- readRDS(file.path(TABLE_DIR, "models_consensus.rds"))
dp <- mods$dp; kq <- mods$kq; bk <- mods$bk
oc <- read.csv(file.path(DATA_DIR, "outcomes_long.csv"), check.names = FALSE)
oc$patient <- sub("[LR]$", "", oc$ID)
note <- as.character(oc$`mean monthly sz over three months`)
k <- match(paste(dp$patient, dp$year), paste(oc$patient, oc$`Years follow-up`))
dp$note <- note[k]
dp$monthly <- suppressWarnings(as.numeric(sub("^\\s*([0-9.]+).*", "\\1", dp$note)))
dp$carried <- is.na(dp$monthly)                                   # no visit recorded: value carried forward
dp$device_off <- grepl("rns off|rns turned off|battery died", dp$note, ignore.case = TRUE) &
                 !grepl("count as active", dp$note, ignore.case = TRUE)
stopifnot(!any(grepl("deceas|^recency$", dp$note, ignore.case = TRUE)))   # never carried past these
cat("Analysis set:", nrow(dp), "patient-years,", length(unique(dp$patient)), "patients;",
    sum(dp$carried), "carried forward,", sum(dp$device_off), "with the device off\n")
print(dp[dp$carried, c("patient", "year", "response", "super_resp", "pct_reduction")])

OUT <- list(Response = "response", `Super-response` = "super_resp", `Percent seizure reduction` = "pct")
rin <- function(x) qnorm((rank(x, na.last = "keep") - 0.5) / sum(!is.na(x)))
f_of <- function(y, int) as.formula(paste(y, if (int) "~ distance10*(yearB1 + yearB2 + yearB3)" else
                                             "~ distance10 + yearB1 + yearB2 + yearB3", "+ (1 | patient)"))
# standard errors from the Hessian agree in size with those that do not use it
se_ok <- function(m) { a <- suppressWarnings(sqrt(diag(as.matrix(vcov(m))))); b <- suppressWarnings(sqrt(diag(as.matrix(vcov(m, use.hessian = FALSE)))))
  all(is.finite(a)) && all(a / b > 0.2 & a / b < 5) }
fit <- function(d, o, int) {
  if (o == "pct") { d$pct <- rin(d$pct_reduction); suppressMessages(lmer(f_of("pct", int), data = d, REML = FALSE)) }
  else {
    m <- suppressWarnings(suppressMessages(glmer(f_of(o, int), family = binomial, data = d, control = CTRL)))
    # a few fits stop where the Hessian is unusable (implausibly small standard errors): restart them from the
    # solution with the other optimizer and keep the better likelihood
    if (!se_ok(m)) {
      m2 <- suppressWarnings(suppressMessages(try(update(m, start = getME(m, c("theta", "fixef")), control = glmerControl(optimizer = "Nelder_Mead", optCtrl = list(maxfun = 2e5))), silent = TRUE)))
      if (!inherits(m2, "try-error") && se_ok(m2) && as.numeric(logLik(m2)) >= as.numeric(logLik(m)) - 0.01) m <- m2
    }
    m
  }
}
year_eff <- function(m, yr) {
  b <- fixef(m); cc <- setNames(numeric(length(b)), names(b)); cc["distance10"] <- 1
  if (any(grepl(":", names(b)))) cc[paste0("distance10:yearB", 1:3)] <- as.numeric(ns(yr, knots = kq, Boundary.knots = bk))
  e <- sum(cc * b); s <- sqrt(as.numeric(t(cc) %*% as.matrix(vcov(m)) %*% cc)); c(e, s)
}
eff_row <- function(m, yr, o) {
  e <- year_eff(m, yr); tr <- if (o == "pct") identity else exp
  data.frame(estimate = tr(e[1]), ci_low = tr(e[1] - 1.96 * e[2]), ci_high = tr(e[1] + 1.96 * e[2]),
             p_value = 2 * pnorm(-abs(e[1] / e[2])))
}
lr <- function(m0, m1) as.numeric(2 * (logLik(m1) - logLik(m0)))

## 1. Main models -------------------------------------------------------------------------------
main <- list(); yearly <- list()
for (nm in names(OUT)) {
  o <- OUT[[nm]]; m0 <- fit(dp, o, FALSE); m1 <- fit(dp, o, TRUE); x <- lr(m0, m1)
  main[[nm]] <- cbind(outcome = nm, scale = if (o == "pct") "rank-normal units per 10 mm" else "odds ratio per 10 mm",
                      eff_row(m0, 1, o), interaction_chisq = x, interaction_p = pchisq(x, 3, lower.tail = FALSE),
                      n_obs = nobs(m0), n_patients = length(unique(dp$patient)), random_sd = sqrt(as.numeric(VarCorr(m1)$patient)))
  yearly[[nm]] <- do.call(rbind, lapply(1:11, function(y) cbind(outcome = nm, year = y,
                      n_patients = length(unique(dp$patient[dp$year == y])), eff_row(m1, y, o))))
  # same rule as in the sensitivity analyses: no yearly intervals or P values where the standard errors are unstable
  if (o != "pct" && !se_ok(m1)) { cat("Unstable standard errors in the main time-varying model:", nm, "\n"); yearly[[nm]][, c("ci_low", "ci_high", "p_value")] <- NA }
}
main <- do.call(rbind, main); yearly <- do.call(rbind, yearly)

write.csv(main, file.path(TABLE_DIR, "main_models.csv"), row.names = FALSE)
write.csv(yearly, file.path(TABLE_DIR, "year_specific.csv"), row.names = FALSE)
cat("\nMain models:\n"); print(main, digits = 3, row.names = FALSE)
cat("\nYear-specific effects:\n"); print(yearly, digits = 3, row.names = FALSE)

## 2. Five-year visit, same carry-forward rule ---------------------------------------------------
y5 <- dp[dp$year == FIVE_YEAR, ]; y5$mm <- 10 * y5$distance10
grp <- function(v, lab) {
  a <- y5$mm[y5[[v]] == 1]; b <- y5$mm[y5[[v]] == 0]; w <- suppressWarnings(wilcox.test(a, b, conf.int = TRUE))
  data.frame(outcome = lab, n = nrow(y5), n_yes = length(a), n_no = length(b), measure = "median distance, yes vs no (mm)",
             yes = median(a), no = median(b), estimate = unname(w$estimate), ci_low = w$conf.int[1], ci_high = w$conf.int[2], p_value = w$p.value)
}
ct <- suppressWarnings(cor.test(y5$mm, y5$pct_reduction, method = "spearman", exact = FALSE)); r <- unname(ct$estimate)
ci <- tanh(atanh(r) + c(-1, 1) * qnorm(.975) / sqrt(nrow(y5) - 3))
five <- rbind(grp("response", "Response"), grp("super_resp", "Super-response"),
  data.frame(outcome = "Percent seizure reduction", n = nrow(y5), n_yes = NA, n_no = NA, measure = "Spearman rho", yes = NA, no = NA,
             estimate = r, ci_low = ci[1], ci_high = ci[2], p_value = ct$p.value))
loo <- sapply(y5$patient, function(q) { z <- y5[y5$patient != q, ]; cor(z$mm, z$pct_reduction, method = "spearman") })
five$leave_one_out_min <- c(NA, NA, min(loo)); five$leave_one_out_max <- c(NA, NA, max(loo))
write.csv(five, file.path(TABLE_DIR, "five_year.csv"), row.names = FALSE)
write.csv(y5[, c("patient", "mm", "response", "super_resp", "pct_reduction", "carried", "device_off")],
          file.path(TABLE_DIR, "five_year_data_carried.csv"), row.names = FALSE)
cat("\nFive-year visit:\n"); print(five, digits = 3, row.names = FALSE)

## Observed rates by year -------------------------------------------------------------------------
rates <- dp %>% group_by(year) %>% summarise(n = n(), response = sum(response), super = sum(super_resp),
                                             mean_reduction = 100 * mean(pct_reduction), .groups = "drop")
write.csv(rates, file.path(TABLE_DIR, "rates_by_year.csv"), row.names = FALSE); print(as.data.frame(rates), digits = 3)

## 3. Sensitivity and per-hemisphere analyses --------------------------------------------------------------------------
# per-hemisphere foci: each focus measured to the lead in its hemisphere by the same rule, averaged over a patient's foci at each visit
hemi <- read.csv(file.path(DATA_DIR, "focus_year_distance_per_hemisphere.csv")) %>% group_by(patient, year) %>%
  summarise(d = mean(distance_mm) / 10, .groups = "drop")
hemi10 <- hemi$d[match(paste(dp$patient, dp$year), paste(hemi$patient, hemi$year))]; stopifnot(!anyNA(hemi10))
# recorded visits after battery depletion, added back (same spline basis as the main model)
b15 <- oc[oc$patient == BATTERY_PATIENT & grepl("battery died", note, ignore.case = TRUE), ]
yes <- function(x) as.integer(tolower(trimws(x)) == "yes")
stopifnot(nrow(b15) > 0, !any(paste(BATTERY_PATIENT, b15$`Years follow-up`) %in% paste(dp$patient, dp$year)))
add <- dp[rep(which(dp$patient == BATTERY_PATIENT)[1], nrow(b15)), ]
add$year <- b15$`Years follow-up`; add$response <- yes(b15$`Response?`); add$super_resp <- yes(b15$`Super Response?`)
add$pct_reduction <- as.numeric(b15$`% reduction`)
add[, paste0("yearB", 1:3)] <- unclass(ns(add$year, knots = kq, Boundary.knots = bk))[, 1:3]
with15 <- rbind(dp, add); stopifnot(!anyNA(with15[, c("response", "super_resp", "pct_reduction", "distance10")]))
sets <- list(
  "Main analysis" = dp,
  "Recorded visits only (nothing carried forward)" = dp[!dp$carried, ],
  "Recorded visits with the device active" = dp[!dp$carried & !dp$device_off, ],
  "Per-hemisphere foci in the three bilateral-lead patients" = transform(dp, distance10 = hemi10),
  "Years after battery depletion included" = with15)
sens <- do.call(rbind, lapply(names(sets), function(s) do.call(rbind, lapply(names(OUT), function(nm) {
  o <- OUT[[nm]]; d <- sets[[s]]; m0 <- fit(d, o, FALSE); m1 <- fit(d, o, TRUE); x <- max(lr(m0, m1), 0); a <- eff_row(m0, 1, o); b <- eff_row(m1, FIVE_YEAR, o)
  if (o != "pct" && !se_ok(m1)) { cat("Unstable standard errors:", s, nm, "\n"); b[, c("ci_low", "ci_high", "p_value")] <- NA }
  data.frame(analysis = s, outcome = nm, n_obs = nobs(m0), overall = a$estimate, ci_low = a$ci_low, ci_high = a$ci_high, p_value = a$p_value,
             interaction_chisq = x, interaction_p = pchisq(x, 3, lower.tail = FALSE), year5 = b$estimate, year5_ci_low = b$ci_low, year5_ci_high = b$ci_high, year5_p = b$p_value)
}))))
write.csv(sens, file.path(TABLE_DIR, "sensitivity.csv"), row.names = FALSE)
cat("\nSensitivity analyses:\n"); print(sens, digits = 3, row.names = FALSE)
saveRDS(dp, file.path(TABLE_DIR, "analysis_set.rds"))
