module_server <- function(input, output, session, ...){

  # Local reactive values, used to store reactive event triggers
  local_reactives <- shiny::reactiveValues(
    update_outputs = NULL,
    rns = NULL,
    environment_report = NULL
  )

  # Local non-reactive values, used to store static variables
  local_data <- dipsaus::fastmap2()

  # get server tools to tweek
  server_tools <- get_default_handlers(session = session)

  # ---- helpers ------------------------------------------------------------------

  num_or <- function(x, default) {
    x <- suppressWarnings(as.numeric(x))
    if (length(x) != 1 || !is.finite(x)) default else x
  }

  current_subject_code <- function() {
    repository <- component_container$data$repository
    if (is.null(repository)) return(NULL)
    repository$subject$subject_code
  }

  # Everything the pipeline needs from the UI, as pipeline settings
  collect_settings <- function() {
    epoch_table <- component_container$data$epoch_table
    conditions <- input$conditions
    if (!length(conditions) && !is.null(epoch_table)) {
      conditions <- unique(as.character(epoch_table$Condition))
    }
    list(
      conditions = as.list(as.character(conditions)),
      onset_window = c(num_or(input$onset_start, -2), num_or(input$onset_end, 2)),
      baseline_duration = num_or(input$baseline_duration, 10),
      screen_post_sec = num_or(input$screen_post_sec, 10),
      soz_electrodes = if (is.null(input$soz_electrodes)) "" else input$soz_electrodes,
      rns_contacts = ica_sl_rns_to_settings(local_reactives$rns),

      min_ictal_gain_db = num_or(input$min_ictal_gain_db, 3),
      fast_band = c(num_or(input$fast_band_low, 13), num_or(input$fast_band_high, 140)),
      ic_weight = input$ic_weight %OF% c("h2_leader_boost", "ictal_power"),
      pca_var = num_or(input$pca_var, 0.99),
      ica_highpass_hz = num_or(input$ica_highpass_hz, 1),
      min_ncomp_frac = num_or(input$min_ncomp_frac, 0.1),
      h2_leader_k = num_or(input$h2_leader_k, 8),
      artifact_topo_conc_max = num_or(input$artifact_topo_conc_max, 0.5),
      artifact_line_frac_max = num_or(input$artifact_line_frac_max, 0.5),
      line_freq = num_or(input$line_freq, 60),

      forward_kind = input$forward_kind %OF% c("openmeeg", "infinite"),
      inverse_method = input$inverse_method %OF% c("sLORETA_block", "sLORETA_trace", "MNE", "dipole_scan"),
      lambda_method = input$lambda_method %OF% c("fixed", "data_discrepancy"),
      snr = num_or(input$snr, 3),
      noise_cov_kind = input$noise_cov_kind %OF% c("baseline", "identity"),
      coverage_mm = num_or(input$coverage_mm, 30),
      consensus_method = input$consensus_method %OF% c("min", "geometric", "mean"),
      vol_pos_mm = num_or(input$vol_pos_mm, 3),
      mindist_mm = num_or(input$mindist_mm, 2),
      openmeeg_ico = num_or(input$openmeeg_ico, 3),
      conductivity = c(num_or(input$cond_brain, 0.3), num_or(input$cond_skull, 0.006),
                       num_or(input$cond_scalp, 0.3)),
      cov_method = input$cov_method %OF% c("ledoit_wolf", "oas", "shrunk", "empirical"),
      p_source_top = num_or(input$p_source_top, 0.01),
      restrict_to_coverage = !isFALSE(input$restrict_to_coverage),
      also_estimators = as.list(as.character(input$also_estimators)),

      python_path = if (is.null(input$python_path)) "" else trimws(input$python_path),
      freesurfer_home = if (is.null(input$freesurfer_home)) "" else trimws(input$freesurfer_home),
      output_dir = if (is.null(input$output_dir)) "" else trimws(input$output_dir),
      cache_dir = if (is.null(input$cache_dir)) "" else trimws(input$cache_dir),
      auto_watershed = !isFALSE(input$auto_watershed),
      skip_existing = isTRUE(input$skip_existing),
      # the subject the SOZ / RNS entries belong to
      annotation_subject = current_subject_code() %||% ""
    )
  }

  # Read the pipeline results; NULL when they do not belong to the loaded subject
  read_results <- function() {
    res <- tryCatch(
      pipeline$read(c("analysis_plan", "seizure_results", "subject_consensus")),
      error = function(e) NULL
    )
    if (!is.list(res) || is.null(res$analysis_plan) || is.null(res$seizure_results)) return(NULL)
    repository <- component_container$data$repository
    if (is.null(repository)) return(NULL)
    if (!identical(res$analysis_plan$subject_code, repository$subject$subject_code) ||
        !identical(res$analysis_plan$project_name, repository$subject$project_name)) {
      return(NULL)
    }
    res
  }

  # Point the output selectors at a new set of results
  show_results <- function(results) {
    local_data$results <- results
    local_data$brain_cache <- NULL
    if (is.null(results)) {
      shiny::updateSelectInput(session = session, inputId = "view_map", choices = character())
      shiny::updateSelectInput(session = session, inputId = "ica_seizure", choices = character())
      local_reactives$update_outputs <- FALSE
      return(invisible())
    }
    s <- results$seizure_results$summary
    ok <- s$condition[grepl("^OK", s$status)]
    has_consensus <- !is.null(results$subject_consensus) && !is.na(results$subject_consensus$rds)
    map_choices <- c(if (has_consensus) "Consensus", ok)
    shiny::updateSelectInput(
      session = session, inputId = "view_map",
      choices = map_choices,
      selected = input$view_map %OF% map_choices
    )
    shiny::updateSelectInput(
      session = session, inputId = "ica_seizure",
      choices = s$condition,
      selected = input$ica_seizure %OF% s$condition
    )
    local_reactives$update_outputs <- Sys.time()
    invisible()
  }

  # ---- main run -----------------------------------------------------------------

  run_localization <- function() {
    repository <- component_container$data$repository
    if (is.null(repository)) {
      stop("Please load a subject first.")
    }
    settings <- collect_settings()
    if (!length(settings$conditions)) stop("Please select at least one seizure.")
    # validate the windows and the SOZ entry before starting the long run
    ica_sl_windows(settings$onset_window, settings$baseline_duration, settings$screen_post_sec)
    ica_sl_parse_electrodes(settings$soz_electrodes, "Seizure onset zone contacts")

    do.call(pipeline$set_settings, settings)

    n_sz <- length(settings$conditions)
    ravedash::logger("Scheduled: ", pipeline$pipeline_name, level = 'debug', reset_timer = TRUE)
    dipsaus::shiny_alert2(
      title = "Source localization in progress",
      text = sprintf(paste(
        "Localizing %d seizure%s: about 2 minutes per seizure. The first run for a",
        "subject also builds its head model, which takes 5-15 minutes more."
      ), n_sz, if (n_sz == 1) "" else "s"),
      icon = "info",
      danger_mode = FALSE,
      auto_close = FALSE,
      buttons = FALSE,
      session = session
    )

    res <- tryCatch({
      pipeline$run(
        as_promise = FALSE,
        scheduler = "none",
        type = "callr",
        callr_function = NULL,
        names = c("analysis_plan", "seizure_results", "subject_consensus", "peak_table")
      )
      TRUE
    }, error = function(e) e)

    Sys.sleep(0.5)
    dipsaus::close_alert2()

    if (inherits(res, "error")) {
      ravedash::logger("Source localization failed: ", conditionMessage(res), level = "error")
      dipsaus::shiny_alert2(
        title = "Source localization failed",
        text = paste(conditionMessage(res), collapse = "\n"),
        icon = "error",
        danger_mode = TRUE,
        auto_close = FALSE,
        session = session
      )
      return(invisible(FALSE))
    }

    ravedash::logger("Fulfilled: ", pipeline$pipeline_name, level = 'debug')
    shidashi::clear_notifications(class = "pipeline-error")

    results <- read_results()
    show_results(results)

    if (!is.null(results)) {
      s <- results$seizure_results$summary
      n_ok <- sum(grepl("^OK", s$status))
      excluded <- s[!grepl("^OK", s$status), , drop = FALSE]
      msg <- sprintf("%d of %d seizure%s localized.", n_ok, nrow(s), if (nrow(s) == 1) "" else "s")
      if (nrow(excluded)) {
        msg <- paste(msg, sprintf("Not localized: %s.", paste(sprintf("%s (%s)", excluded$condition,
                                                                       excluded$status), collapse = ", ")))
      }
      shidashi::show_notification(
        message = msg, title = "Source localization finished",
        type = if (n_ok == nrow(s)) "success" else "warning",
        autohide = n_ok == nrow(s), close = TRUE
      )
    }
    invisible(TRUE)
  }

  shiny::bindEvent(
    ravedash::safe_observe({
      run_localization()
    }, error_wrapper = "alert"),
    input$run_localization,
    ignoreNULL = TRUE, ignoreInit = TRUE
  )

  # RAVE's global "run analysis" shortcut runs the same thing
  if (is.function(server_tools$run_analysis_flag)) {
    shiny::bindEvent(
      ravedash::safe_observe({
        loaded_flag <- ravedash::watch_data_loaded()
        if(!loaded_flag){ return() }
        run_localization()
      }, error_wrapper = "alert"),
      server_tools$run_analysis_flag(),
      ignoreNULL = TRUE, ignoreInit = TRUE
    )
  }

  # ---- data loaded: initialize the UI ---------------------------------------------

  shiny::bindEvent(
    ravedash::safe_observe({
      loaded_flag <- ravedash::watch_data_loaded()
      if(!loaded_flag){ return() }
      new_repository <- pipeline$read("repository")
      if(!inherits(new_repository, "rave_prepare_subject_voltage_with_epoch")){
        ravedash::logger("Repository read from the pipeline, but it is not an instance of `rave_prepare_subject_voltage_with_epoch`. Abort initialization", level = "warning")
        return()
      }
      ravedash::logger("Repository read from the pipeline; initializing the module UI", level = "debug")

      # check if the repository has the same subject as current one
      old_repository <- component_container$data$repository
      if(inherits(old_repository, "rave_prepare_subject_voltage_with_epoch")){
        if( !attr(loaded_flag, "force") &&
            identical(old_repository$signature, new_repository$signature) ){
          ravedash::logger("The repository data remain unchanged ({new_repository$subject$subject_id}), skip initialization", level = "debug", use_glue = TRUE)
          return()
        }
      }

      # Reset preset UI & data
      component_container$reset_data()
      component_container$data$repository <- new_repository
      epoch_table <- new_repository$epoch_table
      component_container$data$epoch_table <- epoch_table
      component_container$initialize_with_new_data()

      # Settings saved with the pipeline; seizures, SOZ and RNS contacts are per
      # subject and are restored only for the subject they were entered for
      s <- pipeline$get_settings()
      same_subject <- identical(as.character(s$annotation_subject), new_repository$subject$subject_code)

      # Seizures: the last selection for this subject, otherwise all of the epoch
      conditions <- unique(as.character(epoch_table$Condition))
      selected <- ica_sl_initial_conditions(conditions, s$conditions, same_subject)
      shiny::updateSelectInput(session = session, inputId = "conditions",
                               choices = conditions, selected = selected)

      # Restore the analysis settings
      upd_num <- function(id, value) {
        if (length(value) == 1 && is.finite(suppressWarnings(as.numeric(value)))) {
          shiny::updateNumericInput(session = session, inputId = id, value = as.numeric(value))
        }
      }
      upd_sel <- function(id, value) {
        if (length(value) == 1 && !is.na(value)) shiny::updateSelectInput(session = session, inputId = id, selected = as.character(value))
      }
      upd_txt <- function(id, value) {
        if (length(value) == 1 && !is.na(value)) shiny::updateTextInput(session = session, inputId = id, value = as.character(value))
      }
      ow <- as.numeric(unlist(s$onset_window))
      if (length(ow) == 2) { upd_num("onset_start", ow[1]); upd_num("onset_end", ow[2]) }
      upd_num("baseline_duration", s$baseline_duration)
      upd_num("screen_post_sec", s$screen_post_sec)
      upd_num("min_ictal_gain_db", s$min_ictal_gain_db)
      fb <- as.numeric(unlist(s$fast_band))
      if (length(fb) == 2) { upd_num("fast_band_low", fb[1]); upd_num("fast_band_high", fb[2]) }
      upd_sel("ic_weight", s$ic_weight)
      for (id in c("pca_var", "ica_highpass_hz", "min_ncomp_frac", "h2_leader_k", "artifact_topo_conc_max",
                   "artifact_line_frac_max", "line_freq", "snr", "coverage_mm", "vol_pos_mm", "mindist_mm",
                   "p_source_top")) {
        upd_num(id, s[[id]])
      }
      for (id in c("forward_kind", "inverse_method", "lambda_method", "noise_cov_kind", "consensus_method",
                   "cov_method", "openmeeg_ico")) {
        upd_sel(id, s[[id]])
      }
      shiny::updateSelectInput(session = session, inputId = "also_estimators",
                               selected = as.character(unlist(s$also_estimators)))
      cond <- as.numeric(unlist(s$conductivity))
      if (length(cond) == 3) { upd_num("cond_brain", cond[1]); upd_num("cond_skull", cond[2]); upd_num("cond_scalp", cond[3]) }
      for (id in c("python_path", "freesurfer_home", "output_dir", "cache_dir")) upd_txt(id, s[[id]])
      shiny::updateCheckboxInput(session = session, inputId = "auto_watershed", value = !isFALSE(s$auto_watershed))
      shiny::updateCheckboxInput(session = session, inputId = "skip_existing", value = isTRUE(s$skip_existing))
      shiny::updateCheckboxInput(session = session, inputId = "restrict_to_coverage", value = !isFALSE(s$restrict_to_coverage))

      # SOZ and RNS contacts: only for the subject they were entered for
      upd_txt("soz_electrodes", if (same_subject && length(s$soz_electrodes)) s$soz_electrodes else "")
      local_reactives$rns <- if (same_subject) ica_sl_rns_table(s$rns_contacts) else NULL

      # Results already computed for this subject (e.g. in an earlier session)
      show_results(read_results())

    }, priority = 1001),
    ravedash::watch_data_loaded(),
    ignoreNULL = FALSE,
    ignoreInit = FALSE
  )

  # ---- input events -----------------------------------------------------------------

  shiny::bindEvent(
    ravedash::safe_observe({
      epoch_table <- component_container$data$epoch_table
      if (is.null(epoch_table)) return()
      shiny::updateSelectInput(session = session, inputId = "conditions",
                               selected = unique(as.character(epoch_table$Condition)))
    }),
    input$conditions_all,
    ignoreNULL = TRUE, ignoreInit = TRUE
  )

  shiny::bindEvent(
    ravedash::safe_observe({
      shiny::updateSelectInput(session = session, inputId = "conditions", selected = character())
    }),
    input$conditions_none,
    ignoreNULL = TRUE, ignoreInit = TRUE
  )

  shiny::bindEvent(
    ravedash::safe_observe({
      f <- input$rns_file
      if (is.null(f) || !nrow(f)) return()
      subject_code <- current_subject_code()
      rns <- tryCatch(ica_sl_read_rns_file(f$datapath[[1]], subject_code), error = function(e) e)
      if (inherits(rns, "error")) {
        shidashi::show_notification(message = conditionMessage(rns), title = "RNS contacts not read",
                                    type = "danger", autohide = FALSE, close = TRUE)
        return()
      }
      local_reactives$rns <- rns
      pipeline$set_settings(rns_contacts = ica_sl_rns_to_settings(rns),
                            annotation_subject = subject_code %||% "")
    }),
    input$rns_file,
    ignoreNULL = TRUE, ignoreInit = TRUE
  )

  shiny::bindEvent(
    ravedash::safe_observe({
      local_reactives$rns <- NULL
      pipeline$set_settings(rns_contacts = list())
    }),
    input$rns_clear,
    ignoreNULL = TRUE, ignoreInit = TRUE
  )

  shiny::bindEvent(
    ravedash::safe_observe({
      report <- tryCatch(
        ica_sl_check_environment(
          python_path = input$python_path,
          freesurfer_home = input$freesurfer_home,
          py_file = ica_sl_python_file(pipeline$pipeline_path)
        ),
        error = function(e) list(ok = FALSE, python = NA, packages = list(), freesurfer = NA,
                                 error = conditionMessage(e))
      )
      local_reactives$environment_report <- report
    }),
    input$check_environment,
    ignoreNULL = TRUE, ignoreInit = TRUE
  )

  shiny::bindEvent(
    ravedash::safe_observe({
      results <- local_data$results
      if (is.null(results)) stop("Run the source localization first.")
      md <- ica_sl_map_data(results, input$view_map)
      if (is.null(md)) stop("No map to export.")
      brain <- build_viewer_brain(results, md)
      plan <- results$analysis_plan
      tag <- if (identical(md$kind, "consensus")) "consensus" else paste(md$label, "FULL", sep = "_")
      out_html <- file.path(plan$out_base, plan$subject_code, "threebrain",
                            sprintf("%s_%s_viewer.html", plan$subject_code, sanitize_filename(tag)))
      save_source_brain_html(brain, out_html, title = md$title, default_volume = md$label)
      shidashi::show_notification(message = out_html, title = "Viewer saved", type = "success",
                                  autohide = FALSE, close = TRUE)
    }, error_wrapper = "alert"),
    input$export_viewer,
    ignoreNULL = TRUE, ignoreInit = TRUE
  )

  # ---- 3D brain -----------------------------------------------------------------------

  # sEEG contacts coloured by ictal loading (per seizure), RNS contacts in cyan,
  # the selected map as a thresholded volume overlay.
  build_viewer_brain <- function(results, md) {
    plan <- results$analysis_plan
    fs_info <- get_fs_subject_info(plan$raw_base, plan$subject_code)
    if (is.null(fs_info)) stop("No FreeSurfer reconstruction found for ", plan$subject_code)
    if (is.null(md$nifti) || !file.exists(md$nifti)) stop("Source volume not found: ", md$nifti)

    threshold <- num_or(input$viewer_threshold, 0.9)
    key <- paste(md$label, md$nifti, threshold, nrow(local_reactives$rns %||% data.frame()), sep = "|")
    cache <- local_data$brain_cache
    if (!is.null(cache) && identical(cache$key, key)) return(cache$brain)

    values <- NULL
    s <- results$seizure_results$summary
    rds <- s$rds[!is.na(s$rds)]
    loads <- lapply(seq_along(rds), function(i) {
      r <- readRDS(rds[[i]])
      v <- ica_sl_ictal_loading(r)
      if (is.null(v)) return(NULL)
      names(v)[2] <- paste0("IctalLoading_", sanitize_filename(r$inputs$condition))
      v
    })
    loads <- Filter(Negate(is.null), loads)
    if (length(loads)) values <- Reduce(function(a, b) merge(a, b, by = "Electrode", all = TRUE), loads)

    brain <- build_source_brain(
      subject_code = plan$subject_code,
      fs_dir = fs_info$fs_dir,
      volumes = stats::setNames(list(md$nifti), md$label),
      electrode_table = md$electrode_table,
      electrode_values = values,
      rns_table = local_reactives$rns,
      threshold = threshold,
      threshold_mode = "quantile",
      work_dir = file.path(tempdir(), "ica_sloreta_viewer", sanitize_filename(plan$subject_code))
    )
    local_data$brain_cache <- list(key = key, brain = brain)
    brain
  }

  # ---- outputs ---------------------------------------------------------------------------

  results_ready <- function() {
    shiny::validate(
      shiny::need(
        length(local_reactives$update_outputs) && !isFALSE(local_reactives$update_outputs) &&
          !is.null(local_data$results),
        message = "Select the seizures and press \"Run source localization\"."
      )
    )
    local_data$results
  }

  output$window_summary <- shiny::renderUI({
    w <- tryCatch(ica_sl_windows(c(num_or(input$onset_start, NA), num_or(input$onset_end, NA)),
                                 input$baseline_duration, input$screen_post_sec),
                  error = function(e) e)
    if (inherits(w, "error")) return(shiny::div(class = "text-danger", conditionMessage(w)))
    row <- function(label, x) {
      shiny::tags$tr(shiny::tags$td(label), shiny::tags$td(sprintf("%g to %g s", x[1], x[2])))
    }
    shiny::tags$table(
      class = "ica-sl-windows",
      row("Baseline (noise model)", w$baseline),
      row("Screening (ictal gain)", w$screening),
      row("ICA fit", w$ica),
      row("Data read per onset", range(unlist(w)))
    )
  })

  output$rns_status <- shiny::renderUI({
    rns <- local_reactives$rns
    if (is.null(rns) || !nrow(rns)) return(shiny::helpText("No RNS contacts loaded."))
    shiny::helpText(sprintf("%d RNS contacts loaded: %s", nrow(rns), paste(rns$Label, collapse = ", ")))
  })

  output$environment_status <- shiny::renderText({
    rep <- local_reactives$environment_report
    shiny::validate(shiny::need(!is.null(rep), message = FALSE))
    format_environment_report(rep)
  })

  # `output_type`/`title` are read by ravedash <= 0.1.3.3x, `download_type`/
  # `description` by newer versions (which re-export shidashi::register_output);
  # each version ignores the other's arguments
  ravedash::register_output(
    outputId = "source_map_plot",
    output_type = "image",
    download_type = "image",
    title = "Download source map projections",
    description = "Maximum-intensity projections of the selected source map with the peak, sEEG, SOZ and RNS contacts.",
    shiny::renderPlot({
      force(local_reactives$update_outputs)
      results <- results_ready()
      shiny::validate(shiny::need(length(input$view_map) && nzchar(input$view_map),
                                  message = "No localized seizure to show."))
      md <- ica_sl_map_data(results, input$view_map)
      shiny::validate(shiny::need(!is.null(md), message = "The result files of this map were not found."))
      theme <- shidashi::get_theme()
      soz <- NULL
      soz_ids <- parse_svec_safe(results$analysis_plan$soz_electrodes)
      if (length(soz_ids) && !is.null(md$electrode_table)) {
        soz <- ica_sl_xyz(md$electrode_table[md$electrode_table$Electrode %in% soz_ids, , drop = FALSE])
      }
      ica_sl_glass_plot(
        rr = md$rr, val = md$values, title = md$title, subtitle = md$subtitle,
        seeg = ica_sl_xyz(md$electrode_table), rns = ica_sl_xyz(local_reactives$rns),
        soz = soz, peak = data.frame(x = md$peak[1], y = md$peak[2], z = md$peak[3]),
        floor = num_or(input$projection_floor, 0.2),
        bg = theme$background, fg = theme$foreground
      )
    }, res = 84, bg = "transparent")
  )

  output$map_info <- shiny::renderUI({
    force(local_reactives$update_outputs)
    results <- local_data$results
    if (is.null(results) || !length(input$view_map) || !nzchar(input$view_map)) return(NULL)
    pk <- ica_sl_peak_table(results$seizure_results, results$subject_consensus, local_reactives$rns)
    if (is.null(pk)) return(NULL)
    row <- pk[pk$Map == input$view_map, , drop = FALSE]
    if (!nrow(row)) return(NULL)
    fact <- function(label, value, note) {
      shiny::div(
        class = "ica-sl-fact",
        shiny::div(class = "ica-sl-fact-label", label),
        shiny::div(class = "ica-sl-fact-value", value),
        shiny::div(class = "ica-sl-fact-label", note)
      )
    }
    shiny::div(
      class = "ica-sl-facts",
      fact("Peak (white star)",
           sprintf("%.1f / %.1f / %.1f", row$Peak_x_tkr, row$Peak_y_tkr, row$Peak_z_tkr),
           "x / y / z, mm tkrRAS"),
      fact("Nearest sEEG contact", row$Nearest_sEEG_contact,
           sprintf("%.1f mm from the peak", row$Distance_to_sEEG_mm)),
      if (!is.na(row$Nearest_RNS_contact)) {
        fact("Nearest RNS contact", row$Nearest_RNS_contact,
             sprintf("%.1f mm from the peak", row$Distance_to_RNS_mm))
      }
    )
  })

  ravedash::register_output(
    outputId = "source_brain",
    output_type = "threeBrain",
    download_type = "threeBrain",
    title = "Share the viewer",
    description = "3D viewer of the selected source map on the subject's brain with sEEG and RNS contacts.",
    threeBrain::renderBrain({
      force(local_reactives$update_outputs)
      results <- local_data$results
      repository <- component_container$data$repository

      if (is.null(results) || !length(input$view_map) || !nzchar(input$view_map)) {
        # nothing localized yet: show the subject's brain and contacts
        if (is.null(repository)) return()
        brain <- raveio::rave_brain(repository$subject)
        if (is.null(brain)) return()
        return(brain$plot(side_display = FALSE))
      }

      md <- ica_sl_map_data(results, input$view_map)
      shiny::validate(shiny::need(!is.null(md), message = "The result files of this map were not found."))
      brain <- build_viewer_brain(results, md)

      has_ct <- isTRUE(attr(brain, "has_contact_type"))
      palettes <- list()
      if (has_ct) palettes$ContactType <- unname(CONTACT_COLORS)
      load_cols <- grDevices::colorRampPalette(ICA_SL_HEAT)(64)
      s <- results$seizure_results$summary
      for (cond in s$condition[!is.na(s$rds)]) {
        palettes[[paste0("IctalLoading_", sanitize_filename(cond))]] <- load_cols
      }
      controllers <- list(
        "Voxel Type" = md$label,
        "Voxel Opacity" = 0.85,
        "Left Opacity" = 0.25,
        "Right Opacity" = 0.25,
        "Overlay Coronal" = TRUE,
        "Overlay Axial" = TRUE,
        "Overlay Sagittal" = TRUE
      )
      if (has_ct) controllers[["Display Data"]] <- "ContactType"
      brain$plot(
        voxel_colormap = source_colormap(),
        palettes = palettes,
        controllers = controllers,
        side_canvas = TRUE,
        side_width = 170,
        start_zoom = 0.6,
        control_panel = TRUE,
        # start with the control panel folded so that it does not cover the brain
        control_display = FALSE
      )
    })
  )

  ica_image <- function(suffix, alt) {
    shiny::renderImage({
      force(local_reactives$update_outputs)
      results <- results_ready()
      cond <- input$ica_seizure
      shiny::validate(shiny::need(length(cond) && nzchar(cond), message = "Select a seizure."))
      f <- ica_sl_run_file(results$analysis_plan, cond, suffix)
      shiny::validate(shiny::need(
        file.exists(f),
        message = "No figure for this seizure (excluded before the components were computed, or plots were not saved)."
      ))
      list(src = f, contentType = "image/png", alt = alt, style = "width:100%; height:auto;")
    }, deleteFile = FALSE)
  }
  output$ica_scores_image <- ica_image("ICA_component_scores.png", "Ictal gain and map weight of each component")
  output$ica_timecourses_image <- ica_image("ICA_timecourses_retained_strip.png", "Time courses of the components in the map")
  output$ica_loadings_image <- ica_image("ICA_loadings_retained.png", "Topographies of the components in the map")

  output$seizure_table <- shiny::renderTable({
    force(local_reactives$update_outputs)
    results <- results_ready()
    ica_sl_seizure_display_table(results$seizure_results$summary)
  }, striped = TRUE, spacing = "xs", na = "")

  output$consensus_table <- shiny::renderTable({
    force(local_reactives$update_outputs)
    results <- results_ready()
    ica_sl_consensus_display_table(results$subject_consensus$summary)
  }, striped = TRUE, spacing = "xs", na = "")

  current_peak_table <- shiny::reactive({
    force(local_reactives$update_outputs)
    results <- results_ready()
    ica_sl_peak_table(results$seizure_results, results$subject_consensus, local_reactives$rns)
  })

  output$peak_table <- shiny::renderTable({
    ica_sl_peak_display_table(current_peak_table())
  }, striped = TRUE, spacing = "xs", na = "")

  output$output_location <- shiny::renderUI({
    force(local_reactives$update_outputs)
    results <- local_data$results
    if (is.null(results)) return(NULL)
    plan <- results$analysis_plan
    shiny::tags$small(
      class = "text-muted",
      "Result files: ", shiny::tags$code(file.path(plan$out_base, plan$subject_code)),
      shiny::tags$br(),
      "Python: ", results$seizure_results$environment$python
    )
  })

  output$download_seizures <- shiny::downloadHandler(
    filename = function() {
      sprintf("%s_seizure_summary.csv", current_subject_code() %||% "subject")
    },
    content = function(file) {
      results <- local_data$results
      utils::write.csv(if (is.null(results)) data.frame() else results$seizure_results$summary,
                       file, row.names = FALSE)
    }
  )

  output$download_peaks <- shiny::downloadHandler(
    filename = function() {
      sprintf("%s_source_peaks.csv", current_subject_code() %||% "subject")
    },
    content = function(file) {
      pk <- tryCatch(current_peak_table(), error = function(e) NULL)
      utils::write.csv(if (is.null(pk)) data.frame() else pk, file, row.names = FALSE)
    }
  )

}
