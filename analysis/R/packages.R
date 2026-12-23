# Installs missing packages into r_library/ in this folder. ggplot2 4.0.5 needs S7 1.0 or later to draw legends, so a
# separate copy of S7 is kept there.
local({
  lib <- normalizePath("r_library", mustWork = FALSE); dir.create(lib, showWarnings = FALSE)
  .libPaths(c(lib, .libPaths())); Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")), collapse = .Platform$path.sep))
  repos <- "https://cloud.r-project.org"
  pkgs <- c("readxl", "dplyr", "lme4", "lmerTest", "ggplot2", "patchwork", "ggrepel", "officer", "png", "MASS")
  miss <- pkgs[!vapply(pkgs, function(p) nzchar(system.file(package = p)), logical(1))]
  if (length(miss)) { cat("Installing:", miss, "\n"); install.packages(miss, lib = lib, repos = repos) }
  s7 <- function() tryCatch({ loadNamespace("S7", lib.loc = lib); packageVersion("S7", lib.loc = lib) >= "1.0.0" }, error = function(e) FALSE)
  if (!s7()) { cat("Installing S7 into r_library/\n"); install.packages("S7", lib = lib, repos = repos) }
  if (!s7()) stop("S7 1.0 or later could not be loaded from ", lib, ". Check the internet connection and run again.", call. = FALSE)
})
