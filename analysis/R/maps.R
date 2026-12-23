# Where each patient's source maps are read from.
# Maps in RNS_MAPS_UPDATE_DIR/<patient> replace that patient's maps in the main folder (RNS_SOURCE_MAPS_DIR).
# maps_setup(".") is for scripts run in analysis/, maps_setup("..") for those run in one of its subfolders.
maps_setup <- function(here = ".") {
  input <- Sys.getenv("RNS_INPUT_DIR", file.path(here, "..", "input"))
  base <- Sys.getenv("RNS_SOURCE_MAPS_DIR", file.path(input, "source_localization"))
  upd  <- Sys.getenv("RNS_MAPS_UPDATE_DIR", file.path(input, "source_maps_update"))
  updated <- basename(list.dirs(upd, recursive = FALSE)); updated <- updated[grepl("^PTRNS[0-9]+$", updated)]
  root <- function(p) if (p %in% updated) upd else base
  rows <- function(file, key = "subject_code") {        # a results table with the updated patients' rows replaced
    a <- read.csv(file.path(base, file), stringsAsFactors = FALSE)
    if (!length(updated)) return(a)
    b <- read.csv(file.path(upd, file), stringsAsFactors = FALSE); b <- b[b[[key]] %in% updated, ]
    stopifnot(setequal(b[[key]], updated), setequal(names(a), names(b)))
    rbind(a[!a[[key]] %in% updated, ], b[, names(a)])
  }
  pts <- basename(list.dirs(base, recursive = FALSE)); pts <- sort(pts[grepl("^PTRNS[0-9]+$", pts)])
  list(updated = updated, patients = pts, root = root, dir = function(p) file.path(root(p), p), rows = rows)
}
