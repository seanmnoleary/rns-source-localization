# RAVE folders inside the container, and a check that everything loads.
raveio::raveio_setopt("data_dir", "/data/rave_data/data_dir")
raveio::raveio_setopt("raw_data_dir", "/data/rave_data/raw_dir")
raveio::raveio_setopt("tensor_temp_path", "/data/rave_data/cache_dir")
stopifnot(
  raveio::raveio_getopt("data_dir") == "/data/rave_data/data_dir",
  raveio::raveio_getopt("raw_data_dir") == "/data/rave_data/raw_dir"
)
for (p in c("ravedash", "shidashi", "threeBrain", "ica", "FNN", "oro.nifti", "Rvcg")) loadNamespace(p)
