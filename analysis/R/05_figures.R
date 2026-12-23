# Manuscript and supporting figures.
#
#   Figure 1   workflow schematic
#   Figure 2   example patients PTRNS04 and PTRNS15: ictal topography, seizure maps, consensus
#   Figure 3   consensus map for every patient, ordered by SOZ-to-lead distance
#   Figure 5   outcome over follow-up by distance tertile, in outcome order (response, super-response,
#              percent reduction): A-C rates in the analysis set; D-F time-varying models
#   Figure 4   5-year visit: A distance by response; B by super-response; C vs percent reduction
#   Figure S9  agreement between seizure maps
#   Figure S3  distance by measurement mode, and this study's distance
#
# Output: output/figures/Figure<N>.pdf / .png / .tiff   assembled figures, 7.2 in wide
#         output/figures/panels/Fig<N>_<letter>_<name>.pdf / .png   every panel on its own
#         output/figures/panel_index.csv
# PDFs keep text and points editable in Illustrator. Needs 00, 01, 02, 03 and 04 to have run.

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork); library(splines) })
source(file.path("R", "config.R"))

EXAMPLE_GOOD <- "PTRNS04"     # Figure 2, top
EXAMPLE_POOR <- "PTRNS15"     # Figure 2, bottom
FONT <- "Helvetica"
COL_GROUP <- c("Super responder" = "#1C9C9C", "Other" = "#E07A6F", "No year-5 visit" = "grey65")
COL_RNS   <- "#00C8E6"
COL_SEEG  <- "grey35"
HEAT      <- c("#2b0a52", "#7d1e6a", "#c3423f", "#f08215", "#ffe14d")
FLOOR     <- 0.2
PDF_DEV   <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

theme_ms <- function(base = 7) {
  theme_classic(base_size = base, base_family = FONT) +
    theme(plot.title = element_text(size = base, face = "bold"),
          plot.subtitle = element_text(size = base - 0.5, colour = "grey25"),
          axis.text = element_text(colour = "black", size = base - 0.5),
          legend.text = element_text(size = base - 0.5), legend.title = element_text(size = base - 0.5),
          legend.position = "bottom", strip.background = element_blank(),
          strip.text = element_text(size = base - 0.5), plot.tag = element_text(size = base + 3, face = "bold"))
}
theme_brain <- function() theme_ms() + theme(axis.text = element_blank(), axis.ticks = element_blank(),
                                             axis.line = element_blank(), legend.position = "none",
                                             panel.spacing = unit(1, "pt"), plot.margin = margin(2, 2, 2, 2))
panel_log <- list()
save_panel <- function(p, name, width, height, desc = "") {
  base <- file.path(PANEL_DIR, name)
  ggsave(paste0(base, ".pdf"), p, width = width, height = height, units = "in", device = PDF_DEV, bg = "white")
  ggsave(paste0(base, ".png"), p, width = width, height = height, units = "in", dpi = 300, bg = "white")
  panel_log[[length(panel_log) + 1]] <<- data.frame(file = name, width_in = width, height_in = height, description = desc)
  invisible(p)
}
save_figure <- function(p, name, width, height) {
  base <- file.path(FIGURE_DIR, name)
  ggsave(paste0(base, ".pdf"), p, width = width, height = height, units = "in", device = PDF_DEV, bg = "white")
  ggsave(paste0(base, ".png"), p, width = width, height = height, units = "in", dpi = 300, bg = "white")
  ggsave(paste0(base, ".tiff"), p, width = width, height = height, units = "in", dpi = 300, bg = "white",
         compression = "lzw")
  cat("[FIG]", name, sprintf("%.1f x %.1f in\n", width, height))
}
fmt_p <- function(p) ifelse(p < 0.001, "P < .001", sprintf("P = %s", sub("^0", "", sprintf("%.3f", p))))

## 1. Data --------------------------------------------------------------------
peaks <- read.csv(file.path(DATA_DIR, "source_peaks.csv")) %>% filter(definition == "consensus")
leads <- read.csv(file.path(DATA_DIR, "rns_contacts.csv"))
maps  <- read.csv(file.path(DATA_DIR, "source_map_summary.csv"))
y5    <- read.csv(file.path(TABLE_DIR, "five_year_data.csv"))
y5$group <- factor(ifelse(is.na(y5$group_5y), "No year-5 visit", y5$group_5y), levels = names(COL_GROUP))
lab5 <- function(s) { r <- y5[y5$patient == s, ]
  if (is.na(r$pct_reduction_5y)) return(ifelse(grepl("deceas", r$status_5y), "5 y: no visit (died)",
                                         ifelse(grepl("move", r$status_5y), "5 y: no visit (moved)", "5 y: device off")))
  else if (r$pct_reduction_5y < 0) sprintf("5 y: %d%% increase", round(-r$pct_reduction_5y))
  else sprintf("5 y: %d%% reduction", round(r$pct_reduction_5y)) }
dist_of <- function(s) y5$distance_mm[y5$patient == s]
subjects <- y5$patient[order(y5$distance_mm)]

rds_consensus <- function(s) {
  f <- list.files(file.path(MAPS$dir(s), "ALL_SEIZURES_VOLUME"), pattern = "_source_localization\\.rds$", full.names = TRUE)
  if (length(f)) readRDS(f[1]) else NULL
}
rds_seizures <- function(s) {
  f <- list.files(MAPS$dir(s), pattern = "_source_localization\\.rds$", full.names = TRUE, recursive = TRUE)
  f <- f[!grepl("ALL_SEIZURES", f)]
  setNames(lapply(f, readRDS), sub(".*/(sz[0-9]+)/.*", "\\1", f))
}
seeg_xyz <- function(r) {
  et <- r$electrode_table
  ok <- is.finite(et$Coord_x) & !(et$Coord_x == 0 & et$Coord_y == 0 & et$Coord_z == 0)
  data.frame(x = et$Coord_x[ok], y = et$Coord_y[ok], z = et$Coord_z[ok], Electrode = et$Electrode[ok])
}
peak_xyz <- function(s) { r <- peaks[peaks$patient == s, ]; data.frame(x = r$peak_x, y = r$peak_y, z = r$peak_z) }
rns_xyz  <- function(s) { l <- leads[leads$patient == s, ]; data.frame(x = l$x, y = l$y, z = l$z) }

## 2. Glass-brain projections (maximum intensity, tkrRAS, 3 mm grid) ----------
VIEWS <- list(Axial = c("x", "y"), Coronal = c("x", "z"), Sagittal = c("y", "z"))
glass_df <- function(rr, val, view, grid = 3) {
  ax <- VIEWS[[view]]; idx <- match(ax, c("x", "y", "z"))
  u <- round(rr[, idx[1]] / grid) * grid; v <- round(rr[, idx[2]] / grid) * grid
  m <- tapply(val, paste(u, v), max, na.rm = TRUE)
  uv <- do.call(rbind, strsplit(names(m), " "))
  data.frame(u = as.numeric(uv[, 1]), v = as.numeric(uv[, 2]), val = as.numeric(m), view = view)
}
pts <- function(xyz) {
  if (is.null(xyz) || !nrow(xyz)) return(NULL)
  do.call(rbind, lapply(names(VIEWS), function(v) { ax <- VIEWS[[v]]
    data.frame(u = xyz[[ax[1]]], v = xyz[[ax[2]]], view = factor(v, levels = names(VIEWS))) }))
}
glass_plot <- function(rr, val, title, seeg = NULL, rns = NULL, peak = NULL, sizes = c(0.25, 1.0)) {
  val <- as.numeric(val); val <- val / max(val, na.rm = TRUE)
  d <- do.call(rbind, lapply(names(VIEWS), function(v) glass_df(rr, val, v)))
  d$view <- factor(d$view, levels = names(VIEWS))
  p <- ggplot() +
    geom_tile(data = d, aes(u, v), fill = "grey90", width = 3, height = 3) +
    geom_tile(data = d[d$val >= FLOOR, ], aes(u, v, fill = val), width = 3, height = 3) +
    scale_fill_gradientn(colours = HEAT, limits = c(FLOOR, 1), guide = "none") +
    facet_wrap(~ view, nrow = 1) + coord_equal() + labs(title = title, x = NULL, y = NULL) + theme_brain()
  if (!is.null(seeg)) p <- p + geom_point(data = pts(seeg), aes(u, v), colour = COL_SEEG, size = sizes[1], alpha = 0.7)
  if (!is.null(rns))  p <- p + geom_point(data = pts(rns), aes(u, v), shape = 21, fill = COL_RNS, colour = "black", stroke = 0.3, size = sizes[2])
  if (!is.null(peak)) p <- p + geom_point(data = pts(peak), aes(u, v), shape = 8, colour = "black", size = sizes[2] + 1.4, stroke = 0.9) +
                               geom_point(data = pts(peak), aes(u, v), shape = 8, colour = "white", size = sizes[2] + 1.0, stroke = 0.45)
  p
}
# key shared by Figures 2 and 3: colour bar and symbols
key_plot <- function() {
  sym <- data.frame(x = c(4.2, 5.7, 7.2), lab = c("sEEG contact", "RNS contact", "Consensus peak"))
  ggplot() +
    geom_tile(data = data.frame(x = seq(0.6, 2.6, length.out = 60), v = seq(FLOOR, 1, length.out = 60)),
              aes(x, 0, fill = v), height = 0.3, width = 2 / 59) +
    scale_fill_gradientn(colours = HEAT, limits = c(FLOOR, 1), guide = "none") +
    annotate("text", x = c(0.6, 1.6, 2.6), y = -0.38, label = c(FLOOR, 0.6, 1), size = 6.5 / .pt, family = FONT) +
    annotate("text", x = 1.6, y = 0.38, label = "Normalized source amplitude", size = 6.5 / .pt, family = FONT) +
    annotate("point", x = 4.2, y = 0, colour = COL_SEEG, size = 0.8) +
    annotate("point", x = 5.7, y = 0, shape = 21, fill = COL_RNS, colour = "black", stroke = 0.3, size = 1.6) +
    annotate("point", x = 7.2, y = 0, shape = 8, colour = "black", size = 2.2, stroke = 0.8) +
    geom_text(data = sym, aes(x + 0.15, 0, label = lab), hjust = 0, size = 6.5 / .pt, family = FONT) +
    scale_x_continuous(limits = c(0, 10), expand = c(0, 0)) + scale_y_continuous(limits = c(-0.55, 0.55)) + theme_void()
}

## 3. Figure 1: workflow ------------------------------------------------------
wf <- data.frame(
  col = rep(c("Inputs", "Processing", "Source imaging", "Outputs and analysis"), each = 4), row = rep(1:4, 4),
  text = c("Seizure epochs\npreprocessed in RAVE\n(artifact channels removed, CAR)",
           "Contact coordinates\n(RAVE YAEL, FreeSurfer tkrRAS)",
           "Pre-implant T1 MRI\nFreeSurfer reconstruction",
           "RNS lead contacts\nlocalized on post-implant imaging",
           "Infomax ICA on\nbaseline + ictal window\n(1 Hz high-pass; 99% variance)",
           "Ictal gain per component\n(fast / broadband vs baseline),\nartifact rules",
           "Weight = ictal excess power,\n×2 for directed-h² network leaders;\nseizure excluded if no IC ≥ 3 dB",
           "Topographies scaled by\n√(component weight)",
           "Three-layer BEM lead field\nat the contacts\n(OpenMEEG, 3-mm volume grid)",
           "Baseline noise covariance\n(Ledoit–Wolf); λ² = 1/9",
           "sLORETA per component;\nroot-sum-square across\ncomponents = ictal power",
           "Consensus across seizures\n(voxel-wise minimum)",
           "Source volumes\nper seizure and per patient",
           "Source-localized SOZ:\nmaximum of the patient-level\nconsensus map",
           "Source-localized SOZ-to-lead\ndistance: peak to nearest\nRNS contact",
           "Response, super-response and\n% seizure reduction: 5 years,\nall years and time-varying"))
wf$x <- match(wf$col, unique(wf$col)); wf$y <- 5 - wf$row
fills <- c("Inputs" = "#BFD7EA", "Processing" = "#CFE8C9", "Source imaging" = "#F3CFE0", "Outputs and analysis" = "#F9D9B5")
p1 <- ggplot(wf) +
  geom_tile(aes(x, y, fill = col), width = 0.86, height = 0.82, colour = "grey30", linewidth = 0.25) +
  geom_text(aes(x, y, label = text), size = 6.5 / .pt, lineheight = 0.9, family = FONT) +
  geom_text(data = data.frame(x = 1:4, lab = unique(wf$col)), aes(x, 4.62, label = lab), fontface = "bold", size = 7.5 / .pt, family = FONT) +
  geom_segment(data = data.frame(x = 1:3 + 0.435, xend = 1:3 + 0.565, y = 2.5), aes(x = x, xend = xend, y = y, yend = y),
               arrow = arrow(length = unit(0.05, "in"), type = "closed"), linewidth = 0.4) +
  geom_segment(data = subset(expand.grid(x = 2:4, y = 4:2)), aes(x = x, xend = x, y = y - 0.415, yend = y - 0.585),
               arrow = arrow(length = unit(0.04, "in"), type = "closed"), linewidth = 0.3) +
  scale_fill_manual(values = fills, guide = "none") + scale_y_continuous(limits = c(0.5, 4.8)) + theme_void()
save_panel(p1, "Fig1_A_workflow", 7.2, 3.8, "Pipeline workflow schematic")
save_figure(p1, "Figure1", 7.2, 3.8)

## 4. Figure 2: example patients ----------------------------------------------
fig2_patient <- function(s) {
  szs <- rds_seizures(s); a <- rds_consensus(s)
  r1 <- szs[[1]]; e1 <- seeg_xyz(r1); rns <- rns_xyz(s); out <- list()
  # ictal excess-power topography on the contacts of the first seizure
  M <- r1$ica_M; cis <- r1$source$cis; w <- r1$source$weights
  load <- sqrt((as.matrix(M)[, cis, drop = FALSE]^2) %*% matrix(w / sum(w), ncol = 1)); load <- as.numeric(load) / max(load)
  ids <- r1$source$electrode_ids
  e1$load <- if (!is.null(ids) && length(ids) == length(load)) load[match(e1$Electrode, ids)] else if (length(load) == nrow(e1)) load else NA
  dd <- do.call(rbind, lapply(names(VIEWS), function(v) { ax <- VIEWS[[v]]; data.frame(u = e1[[ax[1]]], v = e1[[ax[2]]], load = e1$load, view = v) }))
  dd$view <- factor(dd$view, levels = names(VIEWS))
  bg <- do.call(rbind, lapply(names(VIEWS), function(v) glass_df(r1$source$rr_mm, rep(1, nrow(r1$source$rr_mm)), v)))
  bg$view <- factor(bg$view, levels = names(VIEWS))
  out$topo <- ggplot() + geom_tile(data = bg, aes(u, v), fill = "grey92", width = 3, height = 3) +
    geom_point(data = dd[order(dd$load), ], aes(u, v, colour = load), size = 0.55) +
    geom_point(data = pts(rns), aes(u, v), shape = 21, fill = COL_RNS, colour = "black", size = 1.0, stroke = 0.3) +
    scale_colour_gradientn(colours = c("grey80", HEAT[2:5]), limits = c(0, 1), name = "Ictal loading",
                           guide = guide_colourbar(barheight = unit(0.06, "in"), barwidth = unit(0.8, "in"), title.vjust = 1)) +
    facet_wrap(~ view, nrow = 1) + coord_equal() +
    labs(title = sprintf("%s: ictal topography, %s", s, names(szs)[1]), x = NULL, y = NULL) +
    theme_brain() + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "pt"))
  for (k in seq_along(szs)) out[[names(szs)[k]]] <-
    glass_plot(szs[[k]]$source$rr_mm, szs[[k]]$source$mag_norm, sprintf("%s %s: seizure map", s, names(szs)[k]), seeg = seeg_xyz(szs[[k]]), rns = rns)
  out$consensus <- glass_plot(a$rr_mm, a$consensus_magnitude,
    sprintf("%s consensus (%d seizures)\n%.1f mm to lead; %s", s, a$n_seizures, dist_of(s), lab5(s)),
    seeg = e1[, c("x", "y", "z")], rns = rns, peak = peak_xyz(s))
  out
}
f2 <- list(); tags <- c()
for (s in c(EXAMPLE_GOOD, EXAMPLE_POOR)) {
  pp <- fig2_patient(s)
  L <- if (s == EXAMPLE_GOOD) c("A", "B", "C") else c("D", "E", "F")
  save_panel(pp$topo, sprintf("Fig2_%s_%s_IC_topography", L[1], s), 2.4, 1.35, paste(s, "ictal excess-power topography"))
  sz <- setdiff(names(pp), c("topo", "consensus"))
  for (k in sz) save_panel(pp[[k]], sprintf("Fig2_%s_%s_%s_seizure_map", L[2], s, k), 2.4, 1.15, paste(s, k, "seizure map"))
  save_panel(pp$consensus, sprintf("Fig2_%s_%s_consensus", L[3], s), 2.4, 1.15, paste(s, "consensus map"))
  pp$topo <- pp$topo + labs(tag = L[1]); pp[[sz[1]]] <- pp[[sz[1]]] + labs(tag = L[2]); pp$consensus <- pp$consensus + labs(tag = L[3])
  # topography, seizure maps, then consensus; rows of three, padded
  cells <- c(list(pp$topo), pp[sz], list(pp$consensus))
  while (length(cells) %% 3) cells <- append(cells, list(plot_spacer()), after = length(cells) - 1)
  f2 <- c(f2, cells)
}
n_rows2 <- length(f2) / 3
fig2 <- wrap_plots(f2, ncol = 3) / key_plot() + plot_layout(heights = c(1.3 * n_rows2, 0.3))
save_figure(fig2, "Figure2", 7.2, 1.3 * n_rows2 + 0.4)

## 5. Figure 3: cohort consensus maps ---------------------------------------------
f3 <- list()
for (i in seq_along(subjects)) {
  s <- subjects[i]; a <- rds_consensus(s); if (is.null(a)) next
  szs <- rds_seizures(s); e <- if (length(szs)) seeg_xyz(szs[[1]]) else NULL
  p <- glass_plot(a$rr_mm, a$consensus_magnitude,
                  sprintf("%s | %.1f mm\n%d seizure%s | %s", s, dist_of(s), a$n_seizures, ifelse(a$n_seizures > 1, "s", ""), lab5(s)),
                  seeg = e, rns = rns_xyz(s), peak = peak_xyz(s), sizes = c(0.15, 0.8)) +
    theme(plot.title = element_text(face = "plain", lineheight = 0.95), strip.text = element_text(size = 6))
  save_panel(p, sprintf("Fig3_%02d_%s_consensus", i, s), 1.8, 1.15, sprintf("Consensus map %s", s))
  f3[[length(f3) + 1]] <- p
}
fig3 <- wrap_plots(f3, ncol = 4) / key_plot() + plot_layout(heights = c(1.2 * ceiling(length(f3) / 4), 0.3))
save_figure(fig3, "Figure3", 7.2, 1.2 * ceiling(length(f3) / 4) + 0.4)

## 6. Figure 5: outcome over follow-up by distance tertile ---------------------------------
# Tertiles of the per-patient SOZ-to-nearest-contact distance. Analysis set of 03_outcome_models.R
# (last observation carried forward except after death or before the year is reached). Top row:
# rates in that set. Bottom row: predictions of the time-varying models (no new model is fitted).
tvm <- readRDS(file.path(TABLE_DIR, "models_consensus.rds")); dp <- readRDS(file.path(TABLE_DIR, "v5_analysis_set.rds"))
main5 <- read.csv(file.path(TABLE_DIR, "v5_main_models.csv"))
pdist <- dp %>% distinct(patient, distance10) %>% transmute(patient, distance_mm = 10 * distance10)
cuts <- quantile(pdist$distance_mm, c(1/3, 2/3))
TERT <- c("Lower tertile (closest)", "Middle tertile", "Upper tertile (farthest)")
tert <- function(d) factor(TERT[findInterval(d, cuts, rightmost.closed = FALSE) + 1], levels = TERT)
pdist$tertile <- tert(pdist$distance_mm)
tmed <- pdist %>% group_by(tertile) %>% summarise(med = median(distance_mm), lo = min(distance_mm), hi = max(distance_mm), n = n(), .groups = "drop")
write.csv(tmed, file.path(TABLE_DIR, "distance_tertiles.csv"), row.names = FALSE)
COL_T <- FILL_T <- setNames(c("#1F2A5A", "#5BB8E6", "#E8A65D"), TERT)
theme_mw <- function() theme_light(base_size = 7, base_family = FONT) +
  theme(plot.title = element_text(size = 7.5, hjust = 0), panel.grid.minor = element_blank(),
        axis.title = element_text(size = 7), legend.title = element_text(size = 7), legend.text = element_text(size = 6.5),
        plot.tag = element_text(face = "bold", size = 9))
xyr <- scale_x_continuous(breaks = 1:11, limits = c(0.8, 11.2))
ref50 <- geom_hline(yintercept = 50, linetype = "dashed", colour = "#C9A227", linewidth = 0.3)
ref90 <- geom_hline(yintercept = 90, linetype = "dashed", colour = "#1F2A5A", linewidth = 0.3)

oy <- dp %>% left_join(pdist[, c("patient", "tertile")], by = "patient") %>% group_by(tertile, year) %>%
  summarise(resp = 100 * mean(response), sup = 100 * mean(super_resp), pct = 100 * mean(pct_reduction), n = n(), .groups = "drop")
write.csv(oy, file.path(TABLE_DIR, "v5_rates_by_tertile_year.csv"), row.names = FALSE)
YLAB <- c(resp = "% clinical response\n(≥50% seizure reduction)", sup = "% super-response\n(≥90% seizure reduction)",
          pct = "% seizure reduction\nvs pre-implant baseline")
obs_panel <- function(v, ttl) {
  ggplot(oy, aes(year, .data[[v]], colour = tertile)) + ref50 + ref90 + geom_line(linewidth = 0.45) +
    geom_point(shape = 21, fill = "white", size = 1, stroke = 0.4) +
    scale_colour_manual(values = COL_T, name = "Distance tertile", drop = FALSE) + xyr +
    coord_cartesian(ylim = c(0, 100)) + labs(title = ttl, x = "Duration of follow-up (years)", y = YLAB[[v]]) + theme_mw()
}
p4a <- obs_panel("resp", "Response by source-localized\nSOZ-to-lead distance tertile")
p4b <- obs_panel("sup", "Super-response by\ndistance tertile")
p4c <- obs_panel("pct", "Mean seizure reduction by\ndistance tertile")

grid <- expand.grid(year = seq(1, 11, by = 0.1), tertile = TERT) %>% left_join(tmed[, c("tertile", "med")], by = "tertile")
B3 <- ns(grid$year, knots = tvm$kq, Boundary.knots = tvm$bk)
# Gauss-Hermite nodes and weights (Golub-Welsch), no extra package
statmod_free_gh <- function(n) {
  i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE); list(x = e$values, w = sqrt(pi) * e$vectors[1, ]^2)
}
tv_pred <- function(m) {
  d10 <- grid$med / 10
  X <- cbind(1, d10, B3, d10 * B3)
  b <- lme4::fixef(m); V <- as.matrix(vcov(m))
  stopifnot(length(b) == ncol(X), identical(names(b)[1:2], c("(Intercept)", "distance10")))
  eta <- drop(X %*% b); se <- sqrt(rowSums((X %*% V) * X))
  # population-averaged probability: average plogis over the patient random intercept (Gauss-Hermite, 30 nodes)
  sdre <- sqrt(as.numeric(lme4::VarCorr(m)$patient))
  gh <- statmod_free_gh(30)
  marg <- function(e) sapply(e, function(z) sum(gh$w * plogis(z + sqrt(2) * sdre * gh$x)) / sqrt(pi))
  transform(grid, fit = 100 * marg(eta), lo = 100 * marg(eta - 1.96 * se), hi = 100 * marg(eta + 1.96 * se),
            tertile = factor(tertile, levels = TERT))
}
# percent reduction: the model is on the rank-normal scale; predictions are mapped back to percent
# through the quantiles of the observed percent reductions
tv_pred_pct <- function(m) {
  d10 <- grid$med / 10; X <- cbind(1, d10, B3, d10 * B3); b <- lme4::fixef(m); V <- as.matrix(vcov(m))
  stopifnot(length(b) == ncol(X), identical(names(b)[1:2], c("(Intercept)", "distance10")))
  eta <- drop(X %*% b); se <- sqrt(rowSums((X %*% V) * X))
  back <- function(z) 100 * quantile(dp$pct_reduction, pnorm(z), names = FALSE)
  transform(grid, fit = back(eta), lo = back(eta - 1.96 * se), hi = back(eta + 1.96 * se), tertile = factor(tertile, levels = TERT))
}
pred_panel <- function(pg, v, ttl) {
  ggplot(pg, aes(year, fit, colour = tertile, fill = tertile)) + ref50 + ref90 +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA, na.rm = TRUE) + geom_line(linewidth = 0.55) +
    geom_point(data = oy, aes(year, .data[[v]], colour = tertile), inherit.aes = FALSE, shape = 21, fill = "white", size = 0.8, stroke = 0.35) +
    scale_colour_manual(values = COL_T, name = "Distance tertile", drop = FALSE) +
    scale_fill_manual(values = FILL_T, guide = "none") + xyr +
    coord_cartesian(ylim = c(0, 100)) + labs(title = ttl, x = "Duration of follow-up (years)", y = YLAB[[v]]) + theme_mw()
}
# no confidence band where 03_outcome_models.R found the yearly standard errors unstable
yr5 <- read.csv(file.path(TABLE_DIR, "v5_year_specific.csv"))
band <- function(p, o) if (anyNA(yr5$ci_low[yr5$outcome == o])) transform(p, lo = NA_real_, hi = NA_real_) else p
p_int <- function(o) fmt_p(main5$interaction_p[main5$outcome == o])
p4d <- pred_panel(band(tv_pred(tvm$m_response_int), "Response"), "resp", sprintf("Predicted response\n(distance × duration %s)", p_int("Response")))
p4e <- pred_panel(band(tv_pred(tvm$m_super_int), "Super-response"), "sup", sprintf("Predicted super-response\n(distance × duration %s)", p_int("Super-response")))
p4f <- pred_panel(tv_pred_pct(tvm$m_pctred_int), "pct", sprintf("Predicted seizure reduction\n(distance × duration %s)", p_int("Percent seizure reduction")))
for (nm in c("a", "b", "c", "d", "e", "f"))
  save_panel(get(paste0("p4", nm)) + theme(legend.position = "none"), paste0("Fig5_", toupper(nm), "_tertile"), 2.4, 2.2, paste("Figure 5", toupper(nm)))
nl <- guides(colour = "none", fill = "none")
fig4 <- (p4a + labs(tag = "A") + theme(legend.position = "bottom")) + (p4b + labs(tag = "B") + nl) + (p4c + labs(tag = "C") + nl) +
        (p4d + labs(tag = "D") + nl) + (p4e + labs(tag = "E") + nl) + (p4f + labs(tag = "F") + nl) +
        plot_layout(ncol = 3, guides = "collect") & theme(legend.position = "bottom")
save_figure(fig4, "Figure5", 7.2, 5.4)

## 7. Figure 4: the 5-year visit, same carry-forward rule -------------------------------------
v5 <- read.csv(file.path(TABLE_DIR, "v5_five_year.csv")); f5 <- read.csv(file.path(TABLE_DIR, "v5_five_year_data.csv"))
f5$pct <- 100 * f5$pct_reduction
COL_YN <- c(No = "#E07A6F", Yes = "#1C9C9C")
box5 <- function(v, o, ttl) {
  d <- f5; d$g <- factor(ifelse(d[[v]] == 1, "Yes", "No"), levels = c("No", "Yes")); r <- v5[v5$outcome == o, ]
  ggplot(d, aes(g, mm, fill = g)) + geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.5, linewidth = 0.35) +
    geom_point(aes(colour = g), position = position_jitter(width = 0.08, height = 0, seed = 1), size = 1.6) +
    scale_fill_manual(values = COL_YN, guide = "none") + scale_colour_manual(values = COL_YN, guide = "none") +
    labs(title = ttl, subtitle = sprintf("Median %.1f (yes) vs %.1f mm (no)\nWilcoxon %s (n = %d vs %d)", r$yes, r$no, fmt_p(r$p_value), r$n_yes, r$n_no),
         x = paste(o, "at 5 years"), y = "Source-localized SOZ to nearest\nRNS contact (mm)") + theme_ms()
}
p5a <- box5("response", "Response", "Response (≥50% reduction)")
p5b <- box5("super_resp", "Super-response", "Super-response (≥90% reduction)")
r5 <- v5[v5$outcome == "Percent seizure reduction", ]
p5c <- ggplot(f5, aes(mm, pct)) +
  geom_hline(yintercept = c(0, 50, 90), linetype = c("solid", "dashed", "dashed"), colour = c("grey70", "#C9A227", "#1F2A5A"), linewidth = 0.3) +
  geom_point(aes(shape = carried | device_off), size = 1.5, colour = "grey20", fill = "white") +
  ggrepel::geom_text_repel(aes(label = sub("PTRNS", "", patient)), size = 6 / .pt, colour = "grey30", family = FONT,
                           min.segment.length = 0.1, segment.size = 0.2, seed = 1, max.overlaps = Inf, box.padding = 0.3, force = 2) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(title = "Percent seizure reduction", subtitle = sprintf("Spearman ρ = %.2f (95%% CI %.2f to %.2f)\n%s, n = %d patients",
       r5$estimate, r5$ci_low, r5$ci_high, fmt_p(r5$p_value), r5$n),
       x = "Source-localized SOZ to nearest\nRNS contact (mm)", y = "Seizure reduction at 5 years (%)") + theme_ms()
save_panel(p5a, "Fig4_A_distance_by_response", 2.4, 2.7, "5-year distance by response")
save_panel(p5b, "Fig4_B_distance_by_super_response", 2.4, 2.7, "5-year distance by super-response")
save_panel(p5c, "Fig4_C_distance_vs_reduction", 2.4, 2.7, "5-year distance vs percent seizure reduction")
save_figure((p5a + labs(tag = "A")) + (p5b + labs(tag = "B")) + (p5c + labs(tag = "C")) + plot_layout(nrow = 1), "Figure4", 7.2, 2.9)

## 8. Figure S9: agreement between seizure maps -----------------------------------
ma <- maps %>% filter(is.finite(mean_pairwise_spearman)) %>% left_join(y5[, c("patient", "group")], by = "patient") %>%
  arrange(mean_pairwise_spearman) %>% mutate(patient = factor(patient, levels = patient))
ps1 <- ggplot(ma, aes(mean_pairwise_spearman, patient)) +
  geom_vline(xintercept = 0.2, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = mean_pairwise_spearman, yend = patient), colour = "grey70", linewidth = 0.3) +
  geom_point(aes(colour = group), size = 1.8) +
  geom_text(aes(label = paste(n_seizures, "seizures")), hjust = -0.25, size = 6 / .pt, family = FONT, colour = "grey30") +
  scale_colour_manual(values = COL_GROUP, name = "At 5 years", drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.25))) +
  labs(title = "Agreement between seizure maps within each patient",
       x = "Mean pairwise Spearman correlation between seizure maps", y = NULL) + theme_ms()
save_panel(ps1, "FigS1_A_seizure_agreement", 3.5, 3.0, "Seizure-to-seizure map agreement")
ggsave(file.path(SUPP_DIR, "FigureS9.png"), ps1, width = 3.5, height = 3.0, dpi = 300, bg = "white")
ggsave(file.path(SUPP_DIR, "FigureS9.pdf"), ps1, width = 3.5, height = 3.0, device = PDF_DEV, bg = "white")

## 9. Figure S3: distance by measurement mode ------------------------------------------
# Distance recorded in the outcome workbook: mean of all active contacts under unipolar or bipolar
# programming, nearest active contact under lead-to-lead; one point = focus mean within mode.
au <- read.csv(file.path(DATA_DIR, "outcomes_long.csv"), check.names = FALSE) %>%
  transmute(focus = as.character(ID), stim_pattern = `Stim Pattern`, workbook_mm = suppressWarnings(as.numeric(
    `Eucledian distance (mean to all for mono/bi. Closest for lead to lead) active contacts`))) %>%
  filter(!is.na(stim_pattern), is.finite(workbook_mm)) %>%
  mutate(mode = ifelse(tolower(stim_pattern) == "lead-lead", "Lead-to-lead", "Unipolar/bipolar"))
s2 <- bind_rows(
  au %>% group_by(mode, focus) %>% summarise(distance = mean(workbook_mm), .groups = "drop"),
  pdist %>% transmute(mode = "This study", focus = patient, distance = distance_mm))
s2$mode <- factor(s2$mode, levels = c("Unipolar/bipolar", "Lead-to-lead", "This study"))
lab_s2 <- c("Unipolar/bipolar" = "Unipolar/bipolar distance\nmean distance to all active contacts",
            "Lead-to-lead" = "Lead-to-lead distance\ndistance to nearest active contact",
            "This study" = "This study\nsource-localized SOZ to nearest RNS contact")
med_s2 <- s2 %>% group_by(mode) %>% summarise(m = median(distance), n = n(), .groups = "drop")
ps2 <- ggplot(s2, aes(x = 0, y = distance)) +
  geom_hline(data = med_s2, aes(yintercept = m), linetype = "dashed", colour = "#3B4A7A", linewidth = 0.35) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, colour = "grey45", linewidth = 0.3) +
  geom_point(shape = 21, fill = "#E8B26A", colour = "#1F2A5A", size = 1.8, stroke = 0.5,
             position = position_jitter(width = 0.04, height = 0, seed = 1)) +
  geom_text(data = med_s2, aes(x = 0.3, y = -4, label = paste0("n = ", n)), size = 6 / .pt, family = FONT, colour = "grey30", hjust = 1) +
  facet_wrap(~ mode, nrow = 1, labeller = as_labeller(lab_s2)) +
  scale_x_continuous(breaks = NULL, limits = c(-0.4, 0.4)) +
  scale_y_continuous(breaks = seq(0, 100, 10)) +
  labs(x = NULL, y = "Contact to source-localized SOZ distance (mm)\n(focus mean within measurement mode; dashed lines: group medians)") +
  theme_gray(base_size = 7, base_family = FONT) +
  theme(strip.text = element_text(size = 7, face = "bold", lineheight = 1.1), panel.grid.minor = element_blank())
save_panel(ps2, "FigS2_A_distance_by_mode", 7.2, 3.6, "Distance by measurement mode vs nearest-contact distance")
# Methods: FigureS3
# 1. Unipolar/bipolar and lead-to-lead: distances recorded in the outcome workbook (mean of all active contacts under unipolar or
#    bipolar programming, nearest active contact under lead-to-lead), averaged within each focus and measurement mode over its annual visits.
# 2. This study: one distance per patient, consensus SOZ peak to the nearest RNS contact (all contacts).
# 3. Box = median and quartiles; dashed line = group median.
ggsave(file.path(SUPP_DIR, "FigureS3.png"), ps2, width = 7.2, height = 3.6, dpi = 300, bg = "white")
ggsave(file.path(SUPP_DIR, "FigureS3.pdf"), ps2, width = 7.2, height = 3.6, device = PDF_DEV, bg = "white")

write.csv(do.call(rbind, panel_log), file.path(FIGURE_DIR, "panel_index.csv"), row.names = FALSE)
graphics.off()
cat("[FIG] done:", length(panel_log), "panels in", PANEL_DIR, "\n")
