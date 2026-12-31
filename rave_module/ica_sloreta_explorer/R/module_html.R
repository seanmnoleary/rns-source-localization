# Styles for this module only (everything is scoped to .ica-sl). Colours are
# inherited or translucent so that they work in both the light and dark themes.
module_css <- function() {
  "
  .ica-sl .card-header { display: flex; align-items: center; }
  .ica-sl .card-header::after { display: none; }
  .ica-sl .card-title { flex: 1 1 auto; min-width: 0; font-weight: 600; }
  .ica-sl .card-tools { flex: 0 0 auto; white-space: nowrap; }

  .ica-sl .control-label { font-weight: 600; font-size: 0.9rem; line-height: 1.3; margin-bottom: 0.3rem; }
  .ica-sl .form-group { margin-bottom: 0.85rem; }
  .ica-sl .help-block { display: block; font-size: 0.85rem; line-height: 1.45; opacity: 0.75; margin: 0 0 0.85rem; }
  .ica-sl .ica-sl-links { display: flex; gap: 1.25rem; font-size: 0.9rem; margin: -0.4rem 0 0.75rem; }

  .ica-sl .ica-sl-windows { width: 100%; font-size: 0.85rem; }
  .ica-sl .ica-sl-windows td { padding: 0.3rem 0; border-top: 1px solid rgba(128, 128, 128, 0.25); }
  .ica-sl .ica-sl-windows td:last-child { text-align: right; white-space: nowrap; font-variant-numeric: tabular-nums; }

  .ica-sl .ica-sl-toolbar { display: flex; flex-wrap: wrap; gap: 0 1.5rem; padding: 0.9rem 1.25rem 0; }
  .ica-sl .ica-sl-toolbar > * { flex: 1 1 14rem; min-width: 0; }
  .ica-sl .ica-sl-facts { display: flex; flex-wrap: wrap; gap: 0.5rem 2.25rem; padding: 0.6rem 1.25rem;
    border-top: 1px solid rgba(128, 128, 128, 0.25); border-bottom: 1px solid rgba(128, 128, 128, 0.25); }
  .ica-sl .ica-sl-fact-label { font-size: 0.78rem; opacity: 0.7; }
  .ica-sl .ica-sl-fact-value { font-weight: 600; font-variant-numeric: tabular-nums; }
  .ica-sl .ica-sl-map { height: calc(100vh - 380px); min-height: 300px; max-height: 620px; overflow: hidden; }
  .ica-sl .ica-sl-viewer { height: calc(100vh - 250px); min-height: 450px; max-height: 800px; }
  .ica-sl .shiny-output-error-validation { padding: 1.25rem; }

  .ica-sl .nav-pills { gap: 0.35rem; margin-bottom: 0.9rem; }
  .ica-sl .nav-pills > li > a { display: block; padding: 0.35rem 0.8rem; border-radius: 0.25rem; }
  .ica-sl .nav-pills > li > a:hover { background: rgba(128, 128, 128, 0.15); }
  /* the first tab is marked on its <li>, tabs clicked later on their <a> */
  .ica-sl .nav-pills > li > a.active,
  .ica-sl .nav-pills:not(:has(a.active)) > li.active > a { background: #6f9ab9; color: #fff; }

  .ica-sl h5 { font-size: 1rem; font-weight: 600; margin: 1rem 0 0.5rem; }
  .ica-sl .shiny-table { font-size: 0.85rem; white-space: nowrap; }

  /* let the last card scroll clear of the floating bar */
  .ica-sl .ica-sl-column > .os-viewport::after, .ica-sl .ica-sl-column > .col-sm-12 { padding-bottom: 70px; }
  "
}

module_html <- function(){

  advanced_toggle <- function() {
    shiny::p(
      shiny::a(
        href = "#",
        class = "toggle-advance-options",
        "Toggle advanced options"
      )
    )
  }

  # Wide enough for the input labels on a laptop, a quarter of a large screen
  shiny::fluidPage(
    class = "ica-sl",
    shiny::tags$style(shiny::HTML(module_css())),
    shiny::fluidRow(

      shiny::div(
        class = "col-md-4 col-xl-3",
        shiny::div(
          class = "row screen-height overflow-y-scroll ica-sl-column",
          shiny::column(
            width = 12L,

            # ---- Seizures + run ------------------------------------------------
            ravedash::input_card(
              title = "Seizures",

              shiny::selectInput(
                inputId = ns("conditions"),
                label = "Seizures to localize",
                choices = character(),
                multiple = TRUE,
                width = "100%"
              ),
              shiny::div(
                class = "ica-sl-links",
                shiny::actionLink(inputId = ns("conditions_all"), label = "Select all"),
                shiny::actionLink(inputId = ns("conditions_none"), label = "Clear")
              ),
              shiny::helpText(
                "Each seizure is decomposed and localized separately; the localized",
                "seizures are then combined into one consensus map."
              ),

              dipsaus::actionButtonStyled(
                inputId = ns("run_localization"),
                label = "Run source localization",
                type = "primary",
                width = "100%"
              )
            ),

            # ---- Windows -------------------------------------------------------
            ravedash::input_card(
              title = "Analysis Windows",

              ravedash::flex_group_box(
                title = "Onset window",
                shidashi::flex_container(
                  shidashi::flex_item(
                    shiny::numericInput(
                      inputId = ns("onset_start"),
                      label = "Start (s)",
                      value = -2, step = 0.5, width = "100%"
                    )
                  ),
                  shidashi::flex_item(
                    shiny::numericInput(
                      inputId = ns("onset_end"),
                      label = "End (s)",
                      value = 2, step = 0.5, width = "100%"
                    )
                  )
                )
              ),

              shidashi::flex_container(
                shidashi::flex_item(
                  shiny::numericInput(
                    inputId = ns("baseline_duration"),
                    label = "Baseline (s)",
                    value = 10, min = 2, step = 1, width = "100%"
                  )
                ),
                shidashi::flex_item(
                  shiny::numericInput(
                    inputId = ns("screen_post_sec"),
                    label = "Screening (s)",
                    value = 10, min = 0, step = 1, width = "100%"
                  )
                )
              ),
              shiny::helpText(
                "The onset window is localized. The baseline is taken before it and the",
                "screening period after it."
              ),
              shiny::uiOutput(ns("window_summary"))
            ),

            # ---- ICA -----------------------------------------------------------
            ravedash::input_card(
              title = "Independent Components",

              shiny::numericInput(
                inputId = ns("min_ictal_gain_db"),
                label = "Minimum ictal gain (dB)",
                value = 3, min = 0, step = 0.5, width = "100%"
              ),
              shidashi::flex_container(
                shidashi::flex_item(
                  shiny::numericInput(
                    inputId = ns("fast_band_low"),
                    label = "Fast band low (Hz)",
                    value = 13, min = 0.5, step = 1, width = "100%"
                  )
                ),
                shidashi::flex_item(
                  shiny::numericInput(
                    inputId = ns("fast_band_high"),
                    label = "High (Hz)",
                    value = 140, min = 1, step = 1, width = "100%"
                  )
                )
              ),
              shiny::selectInput(
                inputId = ns("ic_weight"),
                label = "Component weights",
                choices = c(
                  "Ictal power, h² leaders x2" = "h2_leader_boost",
                  "Ictal power" = "ictal_power"
                ),
                selected = "h2_leader_boost", width = "100%"
              ),

              advanced_toggle(),
              shiny::div(
                class = "rave-optional soft-hidden",
                ravedash::flex_group_box(
                  title = "Advanced",
                  shiny::numericInput(
                    inputId = ns("pca_var"),
                    label = "Variance kept before ICA (fraction)",
                    value = 0.99, min = 0.5, max = 1, step = 0.01, width = "100%"
                  ),
                  shiny::numericInput(
                    inputId = ns("ica_highpass_hz"),
                    label = "High-pass before ICA (Hz, 0 = off)",
                    value = 1, min = 0, step = 0.5, width = "100%"
                  ),
                  shiny::numericInput(
                    inputId = ns("min_ncomp_frac"),
                    label = "Minimum components (fraction of contacts)",
                    value = 0.1, min = 0, max = 1, step = 0.05, width = "100%"
                  ),
                  shiny::numericInput(
                    inputId = ns("h2_leader_k"),
                    label = "Components entering the h² graph",
                    value = 8, min = 2, step = 1, width = "100%"
                  ),
                  shiny::numericInput(
                    inputId = ns("artifact_topo_conc_max"),
                    label = "Artifact: max share of a topography on one contact",
                    value = 0.5, min = 0.05, max = 1, step = 0.05, width = "100%"
                  ),
                  shiny::numericInput(
                    inputId = ns("artifact_line_frac_max"),
                    label = "Artifact: max share of power at the line frequency",
                    value = 0.5, min = 0.05, max = 1, step = 0.05, width = "100%"
                  ),
                  shiny::numericInput(
                    inputId = ns("line_freq"),
                    label = "Line frequency (Hz)",
                    value = 60, min = 1, step = 10, width = "100%"
                  )
                )
              )
            ),

            # ---- Head model / inverse -------------------------------------------
            ravedash::input_card(
              title = "Head Model and Inverse",

              shiny::selectInput(
                inputId = ns("forward_kind"),
                label = "Forward model",
                choices = c(
                  "3-layer BEM (OpenMEEG)" = "openmeeg",
                  "Infinite homogeneous medium" = "infinite"
                ),
                selected = "openmeeg", width = "100%"
              ),
              shiny::selectInput(
                inputId = ns("inverse_method"),
                label = "Inverse estimator",
                choices = c(
                  "sLORETA (3x3 resolution block)" = "sLORETA_block",
                  "sLORETA (MNE trace normalization)" = "sLORETA_trace",
                  "Weighted minimum norm (MNE)" = "MNE",
                  "Single-dipole scan" = "dipole_scan"
                ),
                selected = "sLORETA_block", width = "100%"
              ),
              shidashi::flex_container(
                shidashi::flex_item(
                  shiny::selectInput(
                    inputId = ns("lambda_method"),
                    label = "Regularization",
                    choices = c("Fixed, 1/SNR²" = "fixed",
                                "Discrepancy principle" = "data_discrepancy"),
                    selected = "fixed", width = "100%"
                  )
                ),
                shidashi::flex_item(
                  shiny::numericInput(
                    inputId = ns("snr"),
                    label = "SNR",
                    value = 3, min = 0.1, step = 0.5, width = "100%"
                  )
                )
              ),
              shiny::selectInput(
                inputId = ns("noise_cov_kind"),
                label = "Noise covariance",
                choices = c("Pre-ictal baseline" = "baseline", "Identity" = "identity"),
                selected = "baseline", width = "100%"
              ),
              shiny::numericInput(
                inputId = ns("coverage_mm"),
                label = "Max. peak distance to sEEG (mm)",
                value = 30, min = 5, step = 5, width = "100%"
              ),
              shiny::selectInput(
                inputId = ns("consensus_method"),
                label = "Consensus across seizures",
                choices = c("Voxel-wise minimum" = "min",
                            "Geometric mean" = "geometric",
                            "Arithmetic mean" = "mean"),
                selected = "min", width = "100%"
              ),

              advanced_toggle(),
              shiny::div(
                class = "rave-optional soft-hidden",
                ravedash::flex_group_box(
                  title = "Advanced",
                  shidashi::flex_container(
                    shidashi::flex_item(
                      shiny::numericInput(
                        inputId = ns("vol_pos_mm"),
                        label = "Grid spacing (mm)",
                        value = 3, min = 1, step = 1, width = "100%"
                      )
                    ),
                    shidashi::flex_item(
                      shiny::numericInput(
                        inputId = ns("mindist_mm"),
                        label = "Min. distance to inner skull (mm)",
                        value = 2, min = 0, step = 0.5, width = "100%"
                      )
                    )
                  ),
                  shiny::selectInput(
                    inputId = ns("openmeeg_ico"),
                    label = "BEM mesh density",
                    choices = c("ico 3 (~1,900 vertices)" = "3", "ico 4" = "4"),
                    selected = "3", width = "100%"
                  ),
                  shidashi::flex_container(
                    shidashi::flex_item(
                      shiny::numericInput(
                        inputId = ns("cond_brain"),
                        label = "Brain (S/m)",
                        value = 0.3, min = 0.001, step = 0.01, width = "100%"
                      )
                    ),
                    shidashi::flex_item(
                      shiny::numericInput(
                        inputId = ns("cond_skull"),
                        label = "Skull (S/m)",
                        value = 0.006, min = 0.0001, step = 0.001, width = "100%"
                      )
                    ),
                    shidashi::flex_item(
                      shiny::numericInput(
                        inputId = ns("cond_scalp"),
                        label = "Scalp (S/m)",
                        value = 0.3, min = 0.001, step = 0.01, width = "100%"
                      )
                    )
                  ),
                  shiny::selectInput(
                    inputId = ns("cov_method"),
                    label = "Covariance estimator",
                    choices = c("Ledoit-Wolf" = "ledoit_wolf", "OAS" = "oas",
                                "Shrunk (scikit-learn)" = "shrunk", "Empirical" = "empirical"),
                    selected = "ledoit_wolf", width = "100%"
                  ),
                  shiny::numericInput(
                    inputId = ns("p_source_top"),
                    label = "Top source set (fraction of the map)",
                    value = 0.01, min = 0.001, max = 0.5, step = 0.005, width = "100%"
                  ),
                  shiny::checkboxInput(
                    inputId = ns("restrict_to_coverage"),
                    label = "Restrict peaks to sources near a contact",
                    value = TRUE
                  ),
                  shiny::selectInput(
                    inputId = ns("also_estimators"),
                    label = "Also compute (same gain and regularization)",
                    choices = c("sLORETA_trace", "MNE", "dipole_scan", "sLORETA_block"),
                    selected = c("sLORETA_trace", "dipole_scan", "MNE"),
                    multiple = TRUE, width = "100%"
                  )
                )
              )
            ),

            # ---- SOZ / RNS ---------------------------------------------------------
            ravedash::input_card(
              title = "SOZ and RNS Leads",

              shiny::textInput(
                inputId = ns("soz_electrodes"),
                label = "Seizure onset zone contacts",
                value = "", placeholder = "optional, e.g. 12-15,20", width = "100%"
              ),
              shiny::fileInput(
                inputId = ns("rns_file"),
                label = "RNS lead contacts",
                accept = c(".csv", ".xlsx", ".xls"),
                width = "100%"
              ),
              shiny::helpText("CSV or Excel file with tkrRAS coordinates."),
              shiny::uiOutput(ns("rns_status")),
              shiny::actionLink(inputId = ns("rns_clear"), label = "Remove RNS contacts")
            ),

            # ---- Environment ----------------------------------------------------------
            ravedash::input_card(
              title = "Environment and Output",

              shiny::textInput(
                inputId = ns("python_path"),
                label = "Python (MNE, OpenMEEG)",
                value = "", placeholder = "e.g. ~/mne-env/bin/python", width = "100%"
              ),
              shiny::textInput(
                inputId = ns("freesurfer_home"),
                label = "FreeSurfer folder",
                value = "", placeholder = "e.g. /Applications/freesurfer", width = "100%"
              ),
              shiny::textInput(
                inputId = ns("output_dir"),
                label = "Output folder",
                value = "", placeholder = "blank = inside the RAVE subject folder", width = "100%"
              ),
              shiny::textInput(
                inputId = ns("cache_dir"),
                label = "Forward-model cache folder",
                value = "", placeholder = "blank = <output folder>/cache_volume", width = "100%"
              ),
              shiny::checkboxInput(
                inputId = ns("auto_watershed"),
                label = "Build missing BEM surfaces with FreeSurfer",
                value = TRUE
              ),
              shiny::checkboxInput(
                inputId = ns("skip_existing"),
                label = "Reuse seizures that already have results",
                value = FALSE
              ),
              shiny::actionButton(
                inputId = ns("check_environment"),
                label = "Check environment",
                width = "100%"
              ),
              shiny::div(
                class = "padding-top-5",
                shiny::verbatimTextOutput(ns("environment_status"), placeholder = FALSE)
              )
            )
          )
        )
      ),

      shiny::div(
        class = "col-md-8 col-xl-9",
        shiny::div(
          class = "row screen-height overflow-y-scroll output-wrapper ica-sl-column",
          shiny::column(
            width = 12L,

            # The controls sit above the map so that the floating "Run Analysis" bar
            # never covers them or the peak
            ravedash::output_card(
              'Source Map',
              class_body = "no-padding fill-width",
              shiny::div(
                class = "ica-sl-toolbar",
                shiny::selectInput(
                  inputId = ns("view_map"),
                  label = "Map",
                  choices = character(),
                  width = "100%"
                ),
                shiny::sliderInput(
                  inputId = ns("projection_floor"),
                  label = "Hide sources below (fraction of max)",
                  min = 0, max = 0.95, value = 0.2, step = 0.05, ticks = FALSE, width = "100%"
                )
              ),
              shiny::uiOutput(ns("map_info")),
              shiny::div(
                class = "position-relative ica-sl-map resize-vertical",
                ravedash::output_gadget_container(
                  shiny::plotOutput(ns("source_map_plot"), width = '100%', height = "100%")
                )
              )
            ),

            ravedash::output_card(
              '3D Viewer',
              class_body = "no-padding fill-width ica-sl-viewer resize-vertical",
              shiny::div(
                class = 'position-relative fill',
                ravedash::output_gadget_container(
                  threeBrain::threejsBrainOutput(ns("source_brain"), width = '100%', height = "100%")
                )
              ),
              footer = shiny::fluidRow(
                shiny::column(
                  width = 6,
                  shiny::sliderInput(
                    inputId = ns("viewer_threshold"),
                    label = "Show voxels above this quantile",
                    min = 0, max = 0.99, value = 0.9, step = 0.01, ticks = FALSE, width = "100%"
                  )
                ),
                shiny::column(
                  width = 6,
                  shiny::div(
                    class = "padding-top-25",
                    shiny::actionButton(
                      inputId = ns("export_viewer"),
                      label = "Save standalone viewer (HTML)",
                      width = "100%"
                    )
                  )
                )
              )
            ),

            ravedash::output_card(
              'Independent Components',
              class_body = "fill-width",
              shiny::fluidRow(
                shiny::column(
                  width = 4,
                  shiny::selectInput(
                    inputId = ns("ica_seizure"),
                    label = "Seizure",
                    choices = character(),
                    width = "100%"
                  )
                )
              ),
              shiny::tabsetPanel(
                type = "pills",
                shiny::tabPanel(
                  "Ictal gain and weights",
                  shiny::imageOutput(ns("ica_scores_image"), height = "auto")
                ),
                shiny::tabPanel(
                  "Component time courses",
                  shiny::imageOutput(ns("ica_timecourses_image"), height = "auto")
                ),
                shiny::tabPanel(
                  "Component topographies",
                  shiny::imageOutput(ns("ica_loadings_image"), height = "auto")
                )
              )
            ),

            ravedash::output_card(
              'Results',
              class_body = "fill-width",
              shiny::h5("Seizures"),
              shiny::div(class = "overflow-x-scroll", shiny::tableOutput(ns("seizure_table"))),
              shiny::h5("Consensus across seizures"),
              shiny::div(class = "overflow-x-scroll", shiny::tableOutput(ns("consensus_table"))),
              shiny::h5("Source peaks, nearest sEEG and RNS contacts"),
              shiny::div(class = "overflow-x-scroll", shiny::tableOutput(ns("peak_table"))),
              shiny::uiOutput(ns("output_location")),
              footer = shiny::tagList(
                shiny::downloadButton(ns("download_seizures"), "Seizure summary (CSV)"),
                shiny::downloadButton(ns("download_peaks"), "Peak table (CSV)")
              )
            )

          )
        )
      )

    )
  )
}
