# Supplemental figures: stages between the recording and the seizure map.
#   MethodStages_1_PTRNS04_components   example seizure: recording, components, gain, network graph, weights
#   MethodStages_2_PTRNS15_components   the same for the second example patient
#   MethodStages_3a/3b_component_maps    topography and source map of each component with weight >= 5%, and the combined map
#   MethodStages_4_cohort_components    component selection in all 40 seizures
#   MethodStages_5/6_<patient>_decomposition   original iEEG -> all components -> selected components -> seizure map
# Everything is read from the saved runs (IC_features.csv, source_localization.rds) and data/traces_*.rds.
# Fonts, colours and brain views follow ../R/05_figures.R.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
source(file.path("R", "config.R"))
FONT <- "Helvetica"
HEAT <- c("#2b0a52", "#7d1e6a", "#c3423f", "#f08215", "#ffe14d"); FLOOR <- 0.2
COL_SEEG <- "grey35"
PDF_DEV <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
CLASS <- c("Weight \u2265 5%" = "#c3423f", "Weight < 5%" = "#E9A08F", "No ictal excess (weight 0)" = "grey72", "Artifact (weight 0)" = "grey25")
theme_ms <- function(base = 7) theme_classic(base_size = base, base_family = FONT) +
  theme(plot.title = element_text(size = base, face = "bold"), axis.text = element_text(colour = "black", size = base - 0.5),
        legend.text = element_text(size = base - 0.5), legend.title = element_text(size = base - 0.5), legend.position = "bottom",
        legend.key.size = unit(7, "pt"), legend.margin = margin(0, 0, 0, 0),
        strip.background = element_blank(), strip.text = element_text(size = base - 0.5),
        plot.tag = element_text(size = base + 3, face = "bold"))
save_figure <- function(p, name, width, height) {
  for (e in c("pdf", "png", "tiff")) {
    a <- list(filename = file.path(OUT_DIR, paste0(name, ".", e)), plot = p, width = width, height = height, units = "in", bg = "white")
    a <- c(a, switch(e, pdf = list(device = PDF_DEV), png = list(dpi = 300), tiff = list(dpi = 300, compression = "lzw")))
    do.call(ggsave, a)
  }
  cat("[FIG]", name, sprintf("%.1f x %.1f in\n", width, height))
}
classify <- function(f) factor(ifelse(f$artifact, names(CLASS)[4], ifelse(f$weight >= 0.05, names(CLASS)[1],
                               ifelse(f$weight > 0, names(CLASS)[2], names(CLASS)[3]))), levels = names(CLASS))
fill_class <- function(...) scale_fill_manual(values = CLASS, name = NULL, limits = names(CLASS), drop = FALSE, ...)

## 1. All saved component tables --------------------------------------------------
files <- unlist(lapply(MAPS$patients, function(p) list.files(MAPS$dir(p), pattern = "_FULL__VOLUME_IC_features\\.csv$", recursive = TRUE, full.names = TRUE)))
ics <- bind_rows(lapply(files, function(x) {
  f <- read.csv(x); f$patient <- sub(".*/(PTRNS[0-9]+)/.*", "\\1", x); f$seizure <- sub(".*/(sz[0-9]+)/.*", "\\1", x); f }))
ics$h2_leader <- ics$h2_leader %in% TRUE; ics$h2_candidate <- ics$h2_candidate %in% TRUE
ics$class <- classify(ics)
# the saved weights must equal excess power, doubled for network leaders, scaled to sum to 1
chk <- ics %>% group_by(patient, seizure) %>% mutate(w = excess_power * (1 + h2_leader), w = w / sum(w)) %>% ungroup()
stopifnot(max(abs(chk$w - chk$weight)) < 1e-9)
sz <- ics %>% group_by(patient, seizure) %>%
  summarise(n_ic = n(), n_weighted = sum(weight > 0), n_ge5 = sum(weight >= 0.05), n_artifact = sum(artifact),
            n_ge3db = sum(!artifact & ictal_gain_db >= 3), max_gain_db = max(ictal_gain_db[!artifact]), n_leaders = sum(h2_leader),
            leader_weight = sum(weight[h2_leader]), top_weight = max(weight), .groups = "drop") %>%
  mutate(localized = max_gain_db >= 3, label = paste(patient, seizure))
# against the pipeline's own batch summary
bs <- MAPS$rows("batch_summary_VOLUME.csv")
bs <- bs[!duplicated(paste(bs$subject_code, bs$condition), fromLast = TRUE), ]
m <- merge(sz, bs, by.x = c("patient", "seizure"), by.y = c("subject_code", "condition"))
stopifnot(nrow(m) == nrow(sz), all(m$localized == grepl("^OK", m$status)))
ok <- m$localized
stopifnot(all(m$n_ic[ok] == m$ncomp[ok]), all(m$n_weighted[ok] == m$n_retained[ok]), all(m$n_ge3db[ok] == m$n_ictal[ok]))
write.csv(sz[, setdiff(names(sz), "label")], file.path(OUT_DIR, "MethodStages_4_source_data.csv"), row.names = FALSE)
cat(sprintf("[CHECK] %d seizures: component counts, weights and exclusions match the saved batch summary\n", nrow(sz)))

## 2. Example seizures: recording to weights ----------------------------------------
strip_plot <- function(M, tt, labels, colours, windows, title, spacing = 6, bar = TRUE) {
  n <- nrow(M); M <- M - rowMeans(M); s <- apply(M, 1, sd); M <- pmax(pmin(M / s, spacing), -spacing)
  y <- rev(seq_len(n)) * spacing
  d <- data.frame(t = rep(tt, each = n), v = as.vector(M + y), id = rep(seq_len(n), length(tt)))
  top <- (n + 1.4) * spacing
  w <- data.frame(x0 = c(windows$baseline_window[1], windows$screen_window[1], windows$time_window[1]),
                  x1 = c(windows$baseline_window[2], windows$screen_window[2], windows$time_window[2]),
                  y = c(top, top, top + 1.5 * spacing), lab = c("Baseline", "Screening", "Onset (localized)"),
                  col = c("grey55", "#1C9C9C", "#c3423f"))
  p <- ggplot() + annotate("rect", xmin = windows$time_window[1], xmax = windows$time_window[2], ymin = 0, ymax = top, fill = "#c3423f", alpha = 0.07) +
    geom_line(data = d, aes(t, v, group = id, colour = factor(id)), linewidth = 0.18) +
    scale_colour_manual(values = setNames(colours, seq_len(n)), guide = "none") +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey30") +
    geom_segment(data = w, aes(x = x0 + 0.1, xend = x1 - 0.1, y = y, yend = y), colour = w$col, linewidth = 1.1) +
    geom_text(data = w, aes(x = (x0 + x1) / 2 + c(0, 2, 0), y = y + 0.75 * spacing, label = lab), size = 6 / .pt, family = FONT) +
    scale_y_continuous(breaks = y, labels = labels, limits = c(0, top + 3 * spacing), expand = c(0, 0)) +
    scale_x_continuous(breaks = seq(-12, 12, 4), expand = c(0.01, 0)) +
    labs(title = title, x = "Time from seizure onset (s)", y = NULL) + theme_ms() + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
  p
}
example_figure <- function(p, z) {
  tr <- readRDS(file.path(DATA_DIR, paste0("traces_", p, "_", z, ".rds")))
  r <- readRDS(saved_file(p, z, "source_localization\\.rds")); f <- ics %>% filter(patient == p, seizure == z)
  stopifnot(isTRUE(all.equal(f$weight, r$features$weight)), identical(as.integer(r$source$electrode_ids), as.integer(tr$electrode_ids)))
  # contacts: the 12 with the largest weighted loading (the topography of Figure 2)
  cis <- r$source$cis; load <- sqrt(as.numeric((r$ica_M[, cis]^2) %*% (r$source$weights)))
  ch <- head(order(-load), 12)
  A <- strip_plot(tr$ieeg_hp[ch, ], tr$time, tr$labels[ch], rep("grey15", 12), tr$windows, "Intracranial EEG (1 Hz high-pass):\n12 contacts with the largest ictal loading")
  # components: 8 largest weights, then the 4 largest-amplitude components with weight 0
  top <- head(f$component[order(-f$weight)], 8)
  zero <- f %>% filter(weight == 0) %>% arrange(desc(rms_onset)) %>% pull(component) %>% head(4)
  k <- c(top, zero); cl <- as.character(f$class[match(k, f$component)])
  lab <- sprintf("IC%d%s  %s", k, ifelse(f$h2_leader[match(k, f$component)], "*", ""), ifelse(f$weight[match(k, f$component)] > 0, sprintf("%.1f%%", 100 * f$weight[match(k, f$component)]), "0"))
  Bp <- strip_plot(tr$ic[k, ], tr$time, lab, unname(CLASS[cl]), tr$windows, "Independent components (as scored, no high-pass):\n8 largest weights, then 4 with weight 0")
  fc <- scale_fill_manual(values = CLASS, name = NULL, breaks = names(CLASS)[names(CLASS) %in% f$class])   # classes present in this seizure
  xs <- scale_x_continuous(breaks = c(1, seq(10, nrow(f), 10)), expand = expansion(add = 0.8))
  C <- ggplot(f, aes(component, ictal_gain_db, fill = class)) + geom_col(width = 0.75, show.legend = c(fill = TRUE, shape = FALSE)) + geom_hline(yintercept = 0, linewidth = 0.25) +
    geom_hline(yintercept = 3, linetype = "dashed", linewidth = 0.3) +
    scale_y_continuous(sec.axis = dup_axis(breaks = 3, labels = "3 dB", name = NULL)) + fc + xs +
    labs(title = sprintf("Ictal gain of all %d components (screening window vs baseline)", nrow(f)), x = NULL, y = "Gain (dB)") + theme_ms() + theme(axis.line.y.right = element_blank(), axis.ticks.y.right = element_blank())
  D <- ggplot(f, aes(component, 100 * weight, fill = class)) + geom_col(width = 0.75, show.legend = c(fill = TRUE, shape = FALSE)) + geom_hline(yintercept = 0, linewidth = 0.25) +
    geom_point(data = f[f$h2_candidate, ], show.legend = c(shape = TRUE, fill = FALSE), aes(y = 100 * weight + 0.05 * max(100 * f$weight), shape = h2_leader), fill = "black", size = 1.1, stroke = 0.35) +
    scale_shape_manual(values = c("TRUE" = 24, "FALSE" = 2), labels = c("TRUE" = "Network leader (weight doubled)", "FALSE" = "Other network candidate"),
                       breaks = c("TRUE", "FALSE"), name = NULL) +
    fc + xs + scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(title = "Weight of each component in the seizure map", x = "Component", y = "Weight (%)") + theme_ms() +
    guides(fill = guide_legend(order = 1, override.aes = list(shape = NA)), shape = guide_legend(order = 2, override.aes = list(size = 1.5))) +
    theme(legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(1, "pt"))
  g <- f[f$h2_candidate, ]
  E <- ggplot(g, aes(h2_net_strength, h2_out_strength)) + geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = median(g$h2_out_strength), linetype = "dashed", linewidth = 0.3) +
    geom_point(aes(shape = h2_leader), fill = "black", size = 1.5, stroke = 0.4) + scale_shape_manual(values = c("TRUE" = 24, "FALSE" = 2), guide = "none") +
    ggrepel::geom_text_repel(aes(label = paste0("IC", component)), size = 6 / .pt, family = FONT, seed = 1, segment.size = 0.2, box.padding = 0.18) +
    labs(title = "Network leaders among the\n8 largest-excess components", x = "Net strength (out \u2212 in)", y = "Out-strength") + theme_ms()
  (A + labs(tag = "A") | Bp + labs(tag = "B")) / (((C + labs(tag = "C") + theme(legend.position = "none")) / (D + labs(tag = "D"))) | (E + labs(tag = "E"))) +
    plot_layout(heights = c(3.6, 3.0)) & theme(plot.margin = margin(3, 4, 3, 3))
}

## 3. Component topographies and source maps -------------------------------------------
VIEWS <- list(Axial = c(1, 2), Coronal = c(1, 3), Sagittal = c(2, 3))
glass <- function(rr, val, grid = 3) bind_rows(lapply(names(VIEWS), function(v) {
  i <- VIEWS[[v]]; data.frame(u = round(rr[, i[1]] / grid) * grid, v = round(rr[, i[2]] / grid) * grid, val = val) %>%
    group_by(u, v) %>% summarise(val = max(val), .groups = "drop") %>% mutate(view = factor(v, levels = names(VIEWS)), view = factor(!!v, levels = names(VIEWS))) }))
proj <- function(xyz, val = NA) bind_rows(lapply(names(VIEWS), function(v) { i <- VIEWS[[v]]
  data.frame(u = xyz[, i[1]], v = xyz[, i[2]], val = val, view = factor(v, levels = names(VIEWS))) }))
theme_brain <- function() theme_ms() + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
  legend.position = "none", panel.spacing = unit(1, "pt"), plot.margin = margin(1, 2, 1, 2))
topo_plot <- function(r, load, title, signed = TRUE) {
  e <- proj(r$source$electrode_xyz, load); e <- e[order(abs(e$val)), ]
  p <- ggplot() + geom_tile(data = glass(r$source$rr_mm, 1), aes(u, v), fill = "grey92", width = 3, height = 3) +
    geom_point(data = e, aes(u, v, colour = val), size = 0.6) + facet_wrap(~ view, nrow = 1) + coord_equal() + labs(title = title, x = NULL, y = NULL) + theme_brain()
  p + if (signed) scale_colour_gradient2(low = "#2166AC", mid = "grey80", high = "#B2182B", limits = c(-1, 1)) else
    scale_colour_gradientn(colours = c("grey80", HEAT[2:5]), limits = c(0, 1))
}
map_plot <- function(r, val, title) {
  d <- glass(r$source$rr_mm, val)
  ggplot() + geom_tile(data = d, aes(u, v), fill = "grey90", width = 3, height = 3) +
    geom_tile(data = d[d$val >= FLOOR, ], aes(u, v, fill = val), width = 3, height = 3) + scale_fill_gradientn(colours = HEAT, limits = c(FLOOR, 1)) +
    geom_point(data = proj(r$source$electrode_xyz), aes(u, v), colour = COL_SEEG, size = 0.15, alpha = 0.6) +
    facet_wrap(~ view, nrow = 1) + coord_equal() + labs(title = title, x = NULL, y = NULL) + theme_brain()
}
bar <- function(cols, lims, brks, title) ggplot(data.frame(x = seq(lims[1], lims[2], length.out = 80)), aes(x, 0, fill = x)) + geom_tile(height = 1, width = diff(lims) / 79) +
  scale_fill_gradientn(colours = cols, limits = lims, guide = "none") + scale_x_continuous(breaks = brks, expand = c(0, 0)) + labs(title = title, x = NULL, y = NULL) +
  theme_ms() + theme(axis.line = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), plot.title = element_text(face = "plain", hjust = 0.5, size = 6.5),
                     plot.margin = margin(2, 60, 2, 60))
maps_figure <- function(examples) {
  cells <- list(); k <- 0
  for (q in examples) {
    p <- q[1]; r <- readRDS(saved_file(p, q[2], "source_localization\\.rds")); s <- r$source; f <- r$features
    mj <- s$ic_major[order(-f$weight[s$ic_major])]
    stopifnot(setequal(mj, f$component[f$weight >= 0.05]), identical(colnames(s$mag_ic), paste0("IC", s$ic_major)))
    for (j in mj) {
      m <- r$ica_M[, j]; m <- m / m[which.max(abs(m))]      # sign of a component is arbitrary: largest loading set to +1
      lab <- sprintf("%s %s IC%d%s: weight %.1f%%, gain %.1f dB", p, q[2], j, if (f$h2_leader[j]) "*" else "", 100 * f$weight[j], f$ictal_gain_db[j])
      cells <- c(cells, list(topo_plot(r, m, lab), map_plot(r, s$mag_ic[, paste0("IC", j)], sprintf("IC%d: source map", j))))
    }
    load <- sqrt(as.numeric((r$ica_M[, s$cis]^2) %*% s$weights)); load <- load / max(load)
    cells <- c(cells, list(topo_plot(r, load, sprintf("%s %s: all %d weighted components", p, q[2], length(s$cis)), signed = FALSE),
                           map_plot(r, s$mag_norm, sprintf("%s %s: seizure map (all %d components)", p, q[2], length(s$cis)))))
    n0 <- length(cells) - 2 * (length(mj) + 1)              # view names above the first row only
    for (i in (n0 + 3):length(cells)) cells[[i]] <- cells[[i]] + theme(strip.text = element_blank())
    k <- k + 1; first <- length(cells) - 2 * (length(mj) + 1) + 1
    cells[[first]] <- cells[[first]] + labs(tag = LETTERS[2 * k - 1]); cells[[first + 1]] <- cells[[first + 1]] + labs(tag = LETTERS[2 * k])
  }
  n <- length(cells) / 2
  key <- bar(c("#2166AC", "grey80", "#B2182B"), c(-1, 1), c(-1, 0, 1), "Component loading (relative to largest)") |
    bar(c("grey80", HEAT[2:5]), c(0, 1), c(0, 0.5, 1), "Combined loading") | bar(HEAT, c(FLOOR, 1), c(0.2, 0.6, 1), "Normalized source amplitude")
  list(plot = wrap_plots(cells, ncol = 2) / key + plot_layout(heights = c(1.12 * n, 0.14)), height = 1.12 * n + 0.5)
}

## 4. All seizures ----------------------------------------------------------------------
cohort_figure <- function() {
  lev <- rev(sz$label); ics$label <- factor(paste(ics$patient, ics$seizure), levels = lev); sz$label <- factor(sz$label, levels = lev)
  yl <- function(x) ifelse(x %in% as.character(sz$label[!sz$localized]), paste0(x, " \u2020"), x)
  cnt <- ics %>% count(label, class)
  A <- ggplot(cnt, aes(n, label, fill = class)) + geom_col(width = 0.72, colour = "white", linewidth = 0.2, position = position_stack(reverse = TRUE), show.legend = TRUE) +
    fill_class(guide = guide_legend(nrow = 2)) + scale_y_discrete(labels = yl) + scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
    labs(title = "Components per seizure", x = "Number of components", y = NULL) + theme_ms()
  Bp <- ggplot(ics[!ics$artifact, ], aes(ictal_gain_db, label)) + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_vline(xintercept = 3, linetype = "dashed", linewidth = 0.3) + geom_point(aes(colour = class), size = 0.45, alpha = 0.7, show.legend = FALSE) +
    scale_colour_manual(values = CLASS) + geom_point(data = sz, aes(max_gain_db, label, shape = localized), size = 1.3, stroke = 0.4, fill = "black") +
    scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 4), labels = c("TRUE" = "Largest gain", "FALSE" = "Largest gain, seizure excluded"), breaks = c("TRUE", "FALSE"), name = NULL,
                       guide = guide_legend(nrow = 2)) +
    labs(title = "Ictal gain of each component", x = "Gain over baseline (dB)", y = NULL) + theme_ms() + theme(axis.text.y = element_blank())
  w <- ics %>% filter(weight > 0) %>% group_by(label) %>% arrange(desc(weight), .by_group = TRUE) %>%
    mutate(rank = row_number(), hi = 100 * cumsum(weight), lo = hi - 100 * weight) %>% ungroup()
  C <- ggplot(w) + geom_rect(aes(xmin = lo, xmax = hi, ymin = as.numeric(label) - 0.36, ymax = as.numeric(label) + 0.36, fill = h2_leader), colour = "white", linewidth = 0.1) +
    scale_fill_manual(values = c("TRUE" = "#1C9C9C", "FALSE" = "grey80"), labels = c("TRUE" = "Network leader", "FALSE" = "Other component"), breaks = c("TRUE", "FALSE"), name = NULL,
                      guide = guide_legend(nrow = 2)) +
    scale_y_continuous(breaks = NULL, limits = c(0.4, nrow(sz) + 0.6), expand = c(0, 0)) + scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(title = "Weight of each component, largest first", x = "Cumulative weight (%)", y = NULL) + theme_ms()
  A <- A + coord_cartesian(ylim = c(0.4, nrow(sz) + 0.6), expand = FALSE, xlim = c(0, max(sz$n_ic) * 1.03)); Bp <- Bp + coord_cartesian(xlim = range(ics$ictal_gain_db[!ics$artifact]) + c(-0.7, 0.9), ylim = c(0.4, nrow(sz) + 0.6), expand = FALSE)
  (A + labs(tag = "A")) + (Bp + labs(tag = "B")) + (C + labs(tag = "C")) + plot_layout(widths = c(1, 1, 1))
}

for (i in seq_along(EXAMPLES)) save_figure(example_figure(EXAMPLES[[i]][1], EXAMPLES[[i]][2]), sprintf("MethodStages_%d_%s_components", i, EXAMPLES[[i]][1]), 7.2, 7.4)
for (i in seq_along(EXAMPLES)) {      # one page per patient
  m3 <- maps_figure(EXAMPLES[i]); save_figure(m3$plot, sprintf("MethodStages_3%s_%s_component_maps", letters[i], EXAMPLES[[i]][1]), 7.2, m3$height)
}
save_figure(cohort_figure(), "MethodStages_4_cohort_components", 7.2, 6.6)

## 5. Decomposition, step by step ----------------------------------------------------------
stack_plot <- function(M, tt, labels, colours, title, lim = 5, size = 4.5) {      # each trace scaled to its own SD
  n <- nrow(M); M <- M - rowMeans(M); M <- pmax(pmin(M / apply(M, 1, sd), lim), -lim) / 4
  y <- n - seq_len(n) + 1
  d <- data.frame(t = rep(tt, each = n), v = as.vector(M + y), id = rep(seq_len(n), length(tt)))
  ggplot(d, aes(t, v, group = id, colour = factor(id))) + annotate("rect", xmin = -2, xmax = 2, ymin = 0, ymax = n + 1.6, fill = "#c3423f", alpha = 0.08) +
    geom_line(linewidth = 0.12) + geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey30") +
    scale_colour_manual(values = setNames(colours, seq_len(n)), guide = "none") + scale_y_continuous(breaks = y, labels = labels, limits = c(0, n + 1.6), expand = c(0, 0), oob = scales::oob_keep) +
    scale_x_continuous(breaks = seq(-12, 12, 6), expand = c(0.01, 0)) + labs(title = title, x = "Time from onset (s)", y = NULL) + theme_ms() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = size), plot.margin = margin(3, 3, 3, 3))
}
decomposition_figure <- function(p, z) {
  tr <- readRDS(file.path(DATA_DIR, paste0("traces_", p, "_", z, ".rds"))); r <- readRDS(saved_file(p, z, "source_localization\\.rds"))
  f <- ics %>% filter(patient == p, seizure == z); s <- r$source
  stopifnot(nrow(tr$ic) == nrow(f), isTRUE(all.equal(f$weight, r$features$weight)))
  nc <- nrow(tr$ieeg); ch <- unique(round(seq(1, nc, length.out = 40)))
  sel <- f$component[order(-f$weight)]; sel <- sel[f$weight[sel] > 0]; stopifnot(setequal(sel, s$cis))
  size <- if (nrow(f) > 70) 3.4 else 4.5
  A <- stack_plot(tr$ieeg[ch, ], tr$time, tr$labels[ch], rep("grey15", length(ch)), sprintf("1. Original iEEG\n(%d of %d contacts)", length(ch), nc))
  Bp <- stack_plot(tr$ic, tr$time, paste0("IC", f$component), unname(CLASS[as.character(f$class)]), sprintf("2. ICA: all %d\nindependent components", nrow(f)), size = size)
  C <- stack_plot(tr$ic[sel, ], tr$time, paste0("IC", sel, ifelse(f$h2_leader[sel], "*", "")), unname(CLASS[as.character(f$class[sel])]),
                  sprintf("3. Selected: %d components\nwith ictal excess power", length(sel)), size = size)
  w <- data.frame(y = length(sel) - seq_along(sel) + 1, w = 100 * f$weight[sel], class = f$class[sel])
  D <- ggplot(w, aes(w, y, fill = class)) + geom_col(orientation = "y", width = 0.75) + scale_fill_manual(values = CLASS, guide = "none") +
    scale_y_continuous(limits = c(0, length(sel) + 1.6), expand = c(0, 0), breaks = NULL, oob = scales::oob_keep) + scale_x_continuous(expand = expansion(mult = c(0, 0.08)), breaks = function(l) setdiff(scales::breaks_extended(3)(l), 0)) +
    labs(title = "Weight\n", x = "%", y = NULL) + theme_ms() + theme(plot.margin = margin(3, 4, 3, 0))
  key <- ggplot(data.frame(x = c(0, 2.1, 4.2), lab = names(CLASS)[1:3])) + geom_tile(aes(x, 0, fill = lab), width = 0.12, height = 0.4) + geom_text(aes(x + 0.12, 0, label = lab), hjust = 0, size = 6.5 / .pt, family = FONT) +
    annotate("text", x = 7, y = 0, label = "* network leader (weight doubled)", hjust = 0, size = 6.5 / .pt, family = FONT) +
    scale_fill_manual(values = CLASS, guide = "none") + scale_x_continuous(limits = c(-0.2, 9.6), expand = c(0, 0)) + theme_void()
  load <- sqrt(as.numeric((r$ica_M[, s$cis]^2) %*% s$weights)); load <- load / max(load)
  E <- topo_plot(r, load, "4. Selected components combined,\nby weight, on the contacts", signed = FALSE); G <- map_plot(r, s$mag_norm, "5. sLORETA source map\nof this seizure")
  bars <- bar(c("grey80", HEAT[2:5]), c(0, 1), c(0, 0.5, 1), "Combined loading") | bar(HEAT, c(FLOOR, 1), c(0.2, 0.6, 1), "Normalized source amplitude")
  (A + Bp + C + D + plot_layout(widths = c(1, 1, 1, 0.28))) / key / (E | G) / bars + plot_layout(heights = c(6.3, 0.17, 1.2, 0.12))
}
for (i in seq_along(EXAMPLES)) save_figure(decomposition_figure(EXAMPLES[[i]][1], EXAMPLES[[i]][2]), sprintf("MethodStages_%d_%s_decomposition", i + 4, EXAMPLES[[i]][1]), 7.2, 9.2)
