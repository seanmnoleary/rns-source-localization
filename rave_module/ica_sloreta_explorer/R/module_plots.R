# ------------------------------------------------------------------------------
# module_plots.R
# Figures and tables for the module UI (not sourced by the pipeline). The glass-
# brain projection is the one used for the manuscript figures (manuscript_figures.R).
# ------------------------------------------------------------------------------

ICA_SL_HEAT <- c("#2b0a52", "#7d1e6a", "#c3423f", "#f08215", "#ffe14d")
ICA_SL_COL_RNS <- "#00C8E6"
ICA_SL_COL_SOZ <- "#d62728"
ICA_SL_VIEWS <- list(Axial = c("x", "y"), Coronal = c("x", "z"), Sagittal = c("y", "z"))

# bg / fg: page background and text colour, so that figures follow the dark theme
ica_sl_theme <- function(base = 12, bg = "white", fg = "black") {
  ggplot2::theme_classic(base_size = base) +
    ggplot2::theme(text = ggplot2::element_text(colour = fg),
                   plot.background = ggplot2::element_rect(fill = bg, colour = NA),
                   panel.background = ggplot2::element_rect(fill = bg, colour = NA),
                   legend.background = ggplot2::element_rect(fill = bg, colour = NA),
                   plot.title = ggplot2::element_text(face = "bold", size = base + 1),
                   plot.subtitle = ggplot2::element_text(size = base - 1, colour = ica_sl_mix(fg, bg, 0.7)),
                   axis.text = ggplot2::element_text(colour = fg),
                   legend.position = "bottom", legend.title = ggplot2::element_text(size = base - 1),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", colour = fg))
}

# Blend two colours: `weight` of `a`, the rest `b`
ica_sl_mix <- function(a, b, weight) {
  m <- grDevices::col2rgb(c(a, b)) / 255
  v <- m[, 1] * weight + m[, 2] * (1 - weight)
  grDevices::rgb(v[1], v[2], v[3])
}

# Maximum-intensity projection of the source values on the 3 mm grid
ica_sl_glass_df <- function(rr, val, view, grid = 3) {
  ax <- ICA_SL_VIEWS[[view]]
  idx <- match(ax, c("x", "y", "z"))
  u <- round(rr[, idx[1]] / grid) * grid
  v <- round(rr[, idx[2]] / grid) * grid
  m <- tapply(val, paste(u, v), max, na.rm = TRUE)
  uv <- do.call(rbind, strsplit(names(m), " "))
  data.frame(u = as.numeric(uv[, 1]), v = as.numeric(uv[, 2]), val = as.numeric(m), view = view)
}

# rr: n x 3 source positions (tkrRAS mm); val: one value per source.
# seeg / rns / soz / peak: data frames with columns x, y, z (tkrRAS mm).
ica_sl_glass_plot <- function(rr, val, title = NULL, subtitle = NULL, seeg = NULL, rns = NULL,
                              soz = NULL, peak = NULL, floor = 0.2, grid = 3,
                              bg = "white", fg = "black") {
  rr <- as.matrix(rr)
  val <- as.numeric(val)
  val[!is.finite(val)] <- 0
  if (max(val) > 0) val <- val / max(val)
  views <- names(ICA_SL_VIEWS)
  d <- do.call(rbind, lapply(views, function(v) ica_sl_glass_df(rr, val, v, grid)))
  d$view <- factor(d$view, levels = views)
  hot <- d[d$val >= floor, , drop = FALSE]
  pts <- function(xyz) {
    if (is.null(xyz) || !nrow(xyz)) return(NULL)
    out <- do.call(rbind, lapply(views, function(v) {
      ax <- ICA_SL_VIEWS[[v]]
      data.frame(u = xyz[[ax[1]]], v = xyz[[ax[2]]], view = v)
    }))
    out$view <- factor(out$view, levels = views)
    out
  }
  pe <- pts(seeg); pr <- pts(rns); ps <- pts(soz); pk <- pts(peak)

  p <- ggplot2::ggplot() +
    ggplot2::geom_tile(data = d, ggplot2::aes(u, v), fill = ica_sl_mix(fg, bg, 0.1), colour = NA, width = grid, height = grid) +
    ggplot2::geom_tile(data = hot, ggplot2::aes(u, v, fill = val), colour = NA, width = grid, height = grid) +
    ggplot2::scale_fill_gradientn(colours = ICA_SL_HEAT, limits = c(floor, 1),
                                  name = "Normalized source amplitude",
                                  breaks = unique(c(floor, if (floor < 0.4) 0.5, 1))) +
    ggplot2::facet_wrap(~ view, nrow = 1) + ggplot2::coord_equal() +
    ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    ica_sl_theme(bg = bg, fg = fg) +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   axis.line = ggplot2::element_blank(),
                   panel.spacing = grid::unit(1, "lines"),
                   legend.key.width = grid::unit(1.2, "cm"),
                   legend.key.height = grid::unit(0.3, "cm"),
                   # Set explicitly: the colour bar's built-in tick and frame defaults
                   # fail when ggplot2 was built with another S7 version than the one
                   # installed ("no applicable method for `@` applied to ... NULL")
                   legend.ticks = ggplot2::element_line(colour = "white", linewidth = 0.4),
                   legend.frame = ggplot2::element_blank())
  if (!is.null(pe)) p <- p + ggplot2::geom_point(data = pe, ggplot2::aes(u, v), colour = ica_sl_mix(fg, bg, 0.65),
                                                 size = 0.6, alpha = 0.7)
  if (!is.null(ps)) p <- p + ggplot2::geom_point(data = ps, ggplot2::aes(u, v), shape = 1, colour = ICA_SL_COL_SOZ,
                                                 size = 2.4, stroke = 0.8)
  if (!is.null(pr)) p <- p + ggplot2::geom_point(data = pr, ggplot2::aes(u, v), shape = 21, fill = ICA_SL_COL_RNS,
                                                 colour = "black", stroke = 0.4, size = 2.2)
  if (!is.null(pk)) {
    p <- p +
      ggplot2::geom_point(data = pk, ggplot2::aes(u, v), shape = 8, colour = "black", size = 4, stroke = 1.1) +
      ggplot2::geom_point(data = pk, ggplot2::aes(u, v), shape = 8, colour = "white", size = 3.6, stroke = 0.6)
  }
  p
}

ica_sl_xyz <- function(tbl) {
  if (is.null(tbl) || !nrow(tbl)) return(NULL)
  data.frame(x = as.numeric(tbl$Coord_x), y = as.numeric(tbl$Coord_y), z = as.numeric(tbl$Coord_z))
}

# Everything needed to draw one map: "Consensus" or a condition name
ica_sl_map_data <- function(results, which = "Consensus") {
  plan <- results$analysis_plan
  s <- results$seizure_results$summary
  et <- ica_sl_electrode_table(results$seizure_results)
  if (identical(which, "Consensus")) {
    rds <- results$subject_consensus$rds
    if (is.null(rds) || is.na(rds) || !file.exists(rds)) return(NULL)
    a <- readRDS(rds)
    list(
      kind = "consensus", label = "Consensus",
      rr = a$rr_mm, values = a$consensus_magnitude, peak = as.numeric(a$peak_xyz_tkr_mm),
      nifti = a$files$nifti_consensus_magnitude, electrode_table = et,
      title = sprintf("%s | %s consensus of %d seizure%s", plan$subject_code,
                      switch(a$consensus_method, min = "minimum", geometric = "geometric mean", a$consensus_method),
                      a$n_seizures, if (a$n_seizures == 1) "" else "s"),
      subtitle = if (a$n_seizures > 1) sprintf("%s | mean pairwise Spearman %.2f",
                                               paste(a$conditions, collapse = ", "), a$mean_pairwise_spearman)
                 else paste(a$conditions, collapse = ", ")
    )
  } else {
    i <- match(which, s$condition)
    if (is.na(i) || is.na(s$rds[i]) || !file.exists(s$rds[i])) return(NULL)
    r <- readRDS(s$rds[i])
    list(
      kind = "seizure", label = which, result = r,
      rr = r$source$rr_mm, values = r$source$mag_norm, peak = as.numeric(r$source$peak_xyz_mm),
      nifti = r$files$nifti_source_map, electrode_table = r$electrode_table,
      title = sprintf("%s | %s | seizure source map", plan$subject_code, which),
      subtitle = sprintf("%d contacts | %d ICs in the map | max ictal gain %.1f dB | %s forward",
                         nrow(r$electrode_table), length(r$scores$cis), as.numeric(r$scores$max_ictal_gain_db),
                         r$source$forward_kind)
    )
  }
}

# Ictal loading of each sEEG contact for one seizure: the component topographies
# combined in proportion to their weights, sqrt(sum_k w_k m_k^2), scaled to 0..1.
ica_sl_ictal_loading <- function(result) {
  M <- result$ica_M
  cis <- result$source$cis
  w <- result$source$weights
  if (is.null(M) || !length(cis)) return(NULL)
  load <- sqrt((as.matrix(M)[, cis, drop = FALSE]^2) %*% matrix(w / sum(w), ncol = 1))
  load <- as.numeric(load) / max(load)
  data.frame(Electrode = as.integer(result$electrode_table$Electrode), IctalLoading = load)
}

# Per-seizure table for display
ica_sl_seizure_display_table <- function(summary) {
  if (is.null(summary) || !nrow(summary)) return(NULL)
  fmt <- function(x, d = 1) ifelse(is.finite(x), formatC(x, format = "f", digits = d), "")
  xyz <- function(a, b, c) ifelse(is.finite(a), sprintf("%.0f / %.0f / %.0f", a, b, c), "")
  data.frame(
    Seizure = summary$condition,
    Status = summary$status,
    Contacts = ifelse(is.finite(summary$n_used), summary$n_used, summary$n_load),
    ICs = ifelse(is.finite(summary$ncomp), summary$ncomp, NA),
    `Max ictal gain (dB)` = fmt(summary$max_ictal_gain_db),
    `ICs >= 3 dB` = as.integer(summary$n_ictal),
    `ICs in map` = as.integer(summary$n_retained),
    Forward = summary$forward_kind,
    `Sources within coverage (%)` = fmt(100 * summary$coverage_frac),
    `Peak x/y/z (tkrRAS)` = xyz(summary$peak_x_tkr, summary$peak_y_tkr, summary$peak_z_tkr),
    `Peak x/y/z (scanner)` = xyz(summary$peak_x_scanner, summary$peak_y_scanner, summary$peak_z_scanner),
    `Runtime (s)` = fmt(summary$runtime_sec, 0),
    Message = ifelse(is.na(summary$message), "", summary$message),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

ica_sl_consensus_display_table <- function(agg) {
  if (is.null(agg) || !nrow(agg)) return(NULL)
  data.frame(
    Seizures = agg$n_seizures,
    Conditions = agg$conditions,
    Method = agg$consensus_method,
    `Mean pairwise Spearman` = ifelse(is.finite(agg$mean_pairwise_spearman),
                                      sprintf("%.2f", agg$mean_pairwise_spearman), ""),
    `Peak x/y/z (tkrRAS)` = sprintf("%.0f / %.0f / %.0f", agg$peak_x_tkr, agg$peak_y_tkr, agg$peak_z_tkr),
    `Peak x/y/z (scanner)` = sprintf("%.0f / %.0f / %.0f", agg$peak_x_scanner, agg$peak_y_scanner, agg$peak_z_scanner),
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

ica_sl_peak_display_table <- function(pk) {
  if (is.null(pk) || !nrow(pk)) return(NULL)
  f1 <- function(x) ifelse(is.finite(x), sprintf("%.1f", x), "")
  out <- data.frame(
    Map = pk$Map,
    `Peak x/y/z (tkrRAS)` = sprintf("%.1f / %.1f / %.1f", pk$Peak_x_tkr, pk$Peak_y_tkr, pk$Peak_z_tkr),
    `Nearest sEEG contact` = ifelse(is.na(pk$Nearest_sEEG_contact), "", pk$Nearest_sEEG_contact),
    `Distance to sEEG (mm)` = f1(pk$Distance_to_sEEG_mm),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  if (any(!is.na(pk$Nearest_RNS_contact))) {
    out$`Nearest RNS contact` <- pk$Nearest_RNS_contact
    out$`Peak-to-lead (mm)` <- f1(pk$Distance_to_RNS_mm)
  }
  out
}
