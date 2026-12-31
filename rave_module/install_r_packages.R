# R packages for the image. CRAN packages come from the dated snapshot set in the
# Dockerfile; the RAVE packages are installed from fixed commits, dependencies first.
options(Ncpus = max(1L, parallel::detectCores() - 1L), timeout = 600)

rave <- c(
  filearray    = "dipterix/filearray@b0ffcc34e811de88668055b53ba5fee5e0ee50ad",
  rpymat       = "dipterix/rpymat@f6d4a7a9e447b01f12a1b25795c1be51a38cd857",
  dipsaus      = "dipterix/dipsaus@400a216297945fe75a582a4ccb463a46e2a36f10",
  rpyANTs      = "dipterix/rpyANTs@f1b078ad0697d44cb17e67a42448afe60ec1e2f5",
  ravepipeline = "dipterix/ravepipeline@81c67c8156a8368cd6a15cc2dcd2e6f08f124414",
  ravetools    = "dipterix/ravetools@14b6083ebf2f43582d250cd16feb2a76627ef681",
  threeBrain   = "dipterix/threeBrain@3428fd91b8dc65220a8f6c7a01661ecf7d17b052",
  ieegio       = "dipterix/ieegio@14a8716b31dfec817f3485be19a6c3372643ef8a",
  shidashi     = "dipterix/shidashi@92e7cfb6609616f4cf9c1630e4bb863fe9ffa13b",
  ravecore     = "rave-ieeg/ravecore@f45c5743f452ef224d4214b677f68298e9e5fc75",
  raveio       = "beauchamplab/raveio@efd87d4ba61e9ff5fbb8ee19f9a3bb8d00591b87",
  ravedash     = "dipterix/ravedash@d9bda054cc8d2baabfd5ab31ca6d553af5bfff5a",
  rave         = "beauchamplab/rave@b05f43e6e341ff47554bc835b29007837b6a6141"
)

module <- c("ica", "ggplot2", "dplyr", "tidyr", "gridExtra", "reticulate", "FNN", "digest", "jsonlite",
            "oro.nifti", "readxl", "callr", "yaml", "httr", "targets", "shiny", "logger", "rmarkdown", "Rvcg")

install.packages("remotes")
urls <- sub("^(.*)@(.*)$", "https://github.com/\\1/archive/\\2.tar.gz", rave)
dirs <- vapply(names(rave), function(p) {
  f <- file.path(tempdir(), paste0(p, ".tar.gz")); d <- file.path(tempdir(), p)
  utils::download.file(urls[[p]], f, mode = "wb", quiet = TRUE)
  utils::untar(f, exdir = d)
  # some configure scripts expect the source folder to carry the package name
  src <- file.path(d, p)
  file.rename(list.dirs(d, recursive = FALSE)[1], src)
  src
}, "")

# CRAN dependencies of everything first (binary packages, installed in parallel)
fields <- unlist(lapply(dirs, function(d) read.dcf(file.path(d, "DESCRIPTION"), c("Depends", "Imports", "LinkingTo"))))
direct <- trimws(sub("\\(.*", "", gsub("\n", " ", unlist(strsplit(fields[!is.na(fields)], ",")))))
base <- rownames(installed.packages(priority = "base"))
cran <- setdiff(unique(c(module, direct)), c("R", "", base, names(rave)))
install.packages(cran)

for (p in names(rave)) install.packages(dirs[[p]], repos = NULL, type = "source")

missing <- setdiff(c(module, cran, names(rave)), rownames(installed.packages()))
if (length(missing)) stop("Not installed: ", paste(missing, collapse = ", "))

# a missing system library shows only when a package is loaded
for (p in rownames(installed.packages(lib.loc = .Library.site[1]))) loadNamespace(p)
