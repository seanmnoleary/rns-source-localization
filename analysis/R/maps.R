# Where the source maps are read from: RNS_SOURCE_MAPS_DIR, one folder per patient.
# maps_setup(".") is for scripts run in analysis/, maps_setup("..") for those run in one of its subfolders.
maps_setup <- function(here = ".") {
  input <- Sys.getenv("RNS_INPUT_DIR", file.path(here, "..", "input"))
  base <- Sys.getenv("RNS_SOURCE_MAPS_DIR", file.path(input, "source_localization"))
  pts <- basename(list.dirs(base, recursive = FALSE)); pts <- sort(pts[grepl("^PTRNS[0-9]+$", pts)])
  list(patients = pts, dir = function(p) file.path(base, p), rows = function(file) read.csv(file.path(base, file), stringsAsFactors = FALSE))
}
