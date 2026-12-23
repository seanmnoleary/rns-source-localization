# Supplementary Figure 8: every map (16 consensus, 40 seizure maps) in threeBrain, six views each, three rows per page.
# The views are screenshots of the threeBrain viewers with the cerebellum, brainstem and source volume outline
# (made by ../brain_views/views_with_source_volume.py).
suppressPackageStartupMessages({ library(ggplot2); library(png) })
source(file.path("R", "config.R"))
CON <- SZ <- VIEWS_DIR
view <- function(m, v) file.path(CON, paste0(m, "_", v, ".png"))
EXCL <- c("PTRNS03_sz1", "PTRNS19_sz5")            # no component reached 3 dB
HEAT <- c("#2b0a52", "#7d1e6a", "#c3423f", "#f08215", "#ffe14d"); FONT <- "Helvetica"; PT <- 1 / .pt
VIEWS <- matrix(c("right", "left", "anterior", "posterior", "superior", "inferior"), 2)
f <- list.files(SZ, "^PTRNS[0-9]+_sz[0-9]+_right\\.png$"); s <- sub("_right.png", "", f)
pats <- sort(unique(substr(s, 1, 7))); stopifnot(length(s) == 40, length(pats) == 16)
rows <- do.call(c, lapply(pats, function(p) { m <- c(paste0(p, "_consensus"), sort(s[substr(s, 1, 7) == p])); split(m, (seq_along(m) - 1) %/% 4) }))
half <- function(a) { n <- dim(a) %/% 2; i <- 2 * seq_len(n[1]); j <- 2 * seq_len(n[2])
  (a[i, j, 1:3] + a[i - 1, j, 1:3] + a[i, j - 1, 1:3] + a[i - 1, j - 1, 1:3]) / 4 }
W <- 7.2; H <- 9.2; CW <- 1.8; RH <- 2.92; IW <- 0.84; HEADH <- 0.2       # inches
page <- function(k) {
  g <- list(); lab <- list(); rr <- rows[seq(3 * k - 2, min(3 * k, length(rows)))]
  for (r in seq_along(rr)) for (j in seq_along(rr[[r]])) {
    m <- rr[[r]][j]; x0 <- (j - 1) * CW + 0.03; y <- H - 0.04 - (r - 1) * RH
    nm <- sub("consensus", "Consensus", sub("_sz", " - SZ", sub("_consensus", " - Consensus", m)))
    lab[[length(lab) + 1]] <- data.frame(x = x0, y = y, t = nm, e = if (m %in% EXCL) "Excluded from analysis" else "")
    y <- y - HEADH - 0.07
    ims <- apply(VIEWS, c(1, 2), function(v) list(half(readPNG(view(m, v)))))
    ar <- apply(ims, c(1, 2), function(z) { q <- dim(z[[1]][[1]]); q[1] / q[2] }); sc <- min(1, (RH - HEADH - 0.17) / (IW * sum(apply(ar, 2, max)) + 0.06))
    for (c in 1:3) { for (i in 1:2) { w <- IW * sc; h <- w * ar[i, c]; xl <- x0 + (i - 1) * (IW + 0.03) + (IW - w) / 2
        g[[length(g) + 1]] <- annotation_raster(ims[i, c][[1]][[1]], xl, xl + w, y - h, y, interpolate = TRUE) }
      y <- y - IW * sc * max(ar[, c]) - 0.03 }
  }
  lab <- do.call(rbind, lab); bar <- data.frame(x = seq(1.75, 2.95, length.out = 200), v = seq(0, 1, length.out = 200)); ky <- 0.17
  p <- ggplot() + g + geom_text(data = lab, aes(x, y, label = t), hjust = 0, vjust = 1, size = 7 * PT, family = FONT, fontface = "bold") +
    geom_text(data = lab, aes(x, y - 0.125, label = e), hjust = 0, vjust = 1, size = 6 * PT, family = FONT) +
    geom_tile(data = bar, aes(x, ky, fill = v), width = 0.0065, height = 0.09) + scale_fill_gradientn(colours = HEAT, guide = "none") +
    annotate("text", x = 0.5, y = ky, label = "Source amplitude", size = 6.5 * PT, family = FONT) +
    annotate("text", x = c(1.7, 3.0), y = ky, label = c("90th percentile", "Maximum"), hjust = c(1, 0), size = 6.5 * PT, family = FONT) +
    annotate("point", x = c(3.75, 4.7), y = ky, shape = 21, fill = c("#00E5FF", "#BDBDBD"), size = c(1.8, 1.1), stroke = 0.4) +
    annotate("text", x = c(3.83, 4.78), y = ky, label = c("RNS contact", "iEEG contact"), hjust = 0, size = 6.5 * PT, family = FONT) +
    annotate("point", x = 5.65, y = ky, shape = 21, fill = "#EEF2F7", colour = "#5f7fa0", size = 2.6, stroke = 0.5) +
    annotate("text", x = 5.76, y = ky, label = "Outline of source volume", hjust = 0, size = 6.5 * PT, family = FONT) +
    coord_equal(xlim = c(0, W), ylim = c(0, H), expand = FALSE) + theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA))
  b <- file.path(SUPP_DIR, sprintf("FigureS8_page%d", k))
  ggsave(paste0(b, ".png"), p, width = W, height = H, dpi = 400, bg = "white")
  ggsave(paste0(b, ".tiff"), p, width = W, height = H, dpi = 400, bg = "white", compression = "lzw")
  ggsave(paste0(b, ".pdf"), p, width = W, height = H, device = grDevices::cairo_pdf); length(lab$t)
}
stopifnot(sum(lengths(rows)) == 56)
done <- vapply(seq_len(ceiling(length(rows) / 3)), page, numeric(1))      # one page at a time: parallel workers can crash on macOS
stopifnot(sum(done) == 56)
cat("[FIG] Supplementary Figure 8,", length(done), "pages\n")
