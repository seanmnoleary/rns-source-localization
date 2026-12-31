# Starts the dashboard inside the container.
options(crayon.enabled = FALSE, shiny.maxRequestSize = 300 * 1024^2)

for (d in c(raveio::raveio_getopt("data_dir"), raveio::raveio_getopt("raw_data_dir"))) {
  if (!dir.exists(d) || !length(list.files(d))) {
    message("No RAVE data found in ", d, ". Mount your folder there with -v (see the README).")
  }
}
port <- as.integer(Sys.getenv("RAVE_PORT", "3838"))
message("Open http://127.0.0.1:", port, " in a browser (or the port you gave to docker run -p).")
shiny::runApp("/app", host = "0.0.0.0", port = port, launch.browser = FALSE)
