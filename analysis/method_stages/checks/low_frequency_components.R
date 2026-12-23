# Percentage of components that were mostly low-frequency: more than half of the component's power in the onset window
# (-2 to 2 s) lies below about 1 Hz (the part removed by the 1 Hz high-pass, constant offset included).
# Also the share of each seizure map's weight that came from power below about 1 Hz (sum of weight x slow share).
# Reads checks/components/ (37 of the 38 localized seizures; the recording of one could not be read).
# Run in method_stages/: Rscript checks/low_frequency_components.R
d <- do.call(rbind, lapply(Sys.glob("checks/components/cmp_*.csv"), function(f) read.csv(f)[c("patient", "seizure", "weight_saved", "slow_share")])); d$k <- paste(d$patient, d$seizure)
s <- d[d$weight_saved > 0, ]; low <- s$slow_share > .5; per <- tapply(low, s$k, mean); w <- tapply(s$weight_saved * low, s$k, sum)
cat(sprintf("%d seizures. Components in the source maps: %d; mostly low-frequency: %d (%.1f%%). All components: %d of %d (%.1f%%).\n",
  length(per), nrow(s), sum(low), 100 * mean(low), sum(d$slow_share > .5), nrow(d), 100 * mean(d$slow_share > .5)))
cat(sprintf("Per seizure: median %.0f%% (range %.0f-%.0f). Weight held by these components: median %.0f%% (range %.0f-%.0f).\n",
  100 * median(per), 100 * min(per), 100 * max(per), 100 * median(w), 100 * min(w), 100 * max(w)))
sw <- tapply(s$weight_saved * s$slow_share, s$k, sum)
cat(sprintf("Share of the weight from power below about 1 Hz: median %.0f%% across seizures (range %.0f-%.0f).\n", 100 * median(sw), 100 * min(sw), 100 * max(sw)))
