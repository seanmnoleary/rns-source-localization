library(targets)
library(ravepipeline)
source("common.R", local = TRUE, chdir = TRUE)
._._env_._. <- environment()
._._env_._.$pipeline <- pipeline_from_path(".")
lapply(sort(list.files(
  "R/", ignore.case = TRUE,
  pattern = "^shared-.*\\.R", 
  full.names = TRUE
)), function(f) {
  source(f, local = ._._env_._., chdir = TRUE)
})
targets::tar_option_set(envir = ._._env_._.)
rm(._._env_._.)
...targets <- list(`__Check_settings_file` = targets::tar_target_raw("settings_path", 
    "settings.yaml", format = "file"), `__Load_settings` = targets::tar_target_raw("settings", 
    quote({
        yaml::read_yaml(settings_path)
    }), deps = "settings_path", cue = targets::tar_cue("always")), 
    input_openmeeg_ico = targets::tar_target_raw("openmeeg_ico", 
        quote({
            settings[["openmeeg_ico"]]
        }), deps = "settings"), input_mindist_mm = targets::tar_target_raw("mindist_mm", 
        quote({
            settings[["mindist_mm"]]
        }), deps = "settings"), input_vol_pos_mm = targets::tar_target_raw("vol_pos_mm", 
        quote({
            settings[["vol_pos_mm"]]
        }), deps = "settings"), input_coverage_mm = targets::tar_target_raw("coverage_mm", 
        quote({
            settings[["coverage_mm"]]
        }), deps = "settings"), input_noise_cov_kind = targets::tar_target_raw("noise_cov_kind", 
        quote({
            settings[["noise_cov_kind"]]
        }), deps = "settings"), input_snr = targets::tar_target_raw("snr", 
        quote({
            settings[["snr"]]
        }), deps = "settings"), input_lambda_method = targets::tar_target_raw("lambda_method", 
        quote({
            settings[["lambda_method"]]
        }), deps = "settings"), input_inverse_method = targets::tar_target_raw("inverse_method", 
        quote({
            settings[["inverse_method"]]
        }), deps = "settings"), input_forward_kind = targets::tar_target_raw("forward_kind", 
        quote({
            settings[["forward_kind"]]
        }), deps = "settings"), input_line_freq = targets::tar_target_raw("line_freq", 
        quote({
            settings[["line_freq"]]
        }), deps = "settings"), input_artifact_line_frac_max = targets::tar_target_raw("artifact_line_frac_max", 
        quote({
            settings[["artifact_line_frac_max"]]
        }), deps = "settings"), input_artifact_topo_conc_max = targets::tar_target_raw("artifact_topo_conc_max", 
        quote({
            settings[["artifact_topo_conc_max"]]
        }), deps = "settings"), input_h2_leader_k = targets::tar_target_raw("h2_leader_k", 
        quote({
            settings[["h2_leader_k"]]
        }), deps = "settings"), input_min_ncomp_frac = targets::tar_target_raw("min_ncomp_frac", 
        quote({
            settings[["min_ncomp_frac"]]
        }), deps = "settings"), input_ica_highpass_hz = targets::tar_target_raw("ica_highpass_hz", 
        quote({
            settings[["ica_highpass_hz"]]
        }), deps = "settings"), input_pca_var = targets::tar_target_raw("pca_var", 
        quote({
            settings[["pca_var"]]
        }), deps = "settings"), input_ic_weight = targets::tar_target_raw("ic_weight", 
        quote({
            settings[["ic_weight"]]
        }), deps = "settings"), input_fast_band = targets::tar_target_raw("fast_band", 
        quote({
            settings[["fast_band"]]
        }), deps = "settings"), input_min_ictal_gain_db = targets::tar_target_raw("min_ictal_gain_db", 
        quote({
            settings[["min_ictal_gain_db"]]
        }), deps = "settings"), input_annotation_subject = targets::tar_target_raw("annotation_subject", 
        quote({
            settings[["annotation_subject"]]
        }), deps = "settings"), input_rns_contacts = targets::tar_target_raw("rns_contacts", 
        quote({
            settings[["rns_contacts"]]
        }), deps = "settings"), input_soz_electrodes = targets::tar_target_raw("soz_electrodes", 
        quote({
            settings[["soz_electrodes"]]
        }), deps = "settings"), input_screen_post_sec = targets::tar_target_raw("screen_post_sec", 
        quote({
            settings[["screen_post_sec"]]
        }), deps = "settings"), input_baseline_duration = targets::tar_target_raw("baseline_duration", 
        quote({
            settings[["baseline_duration"]]
        }), deps = "settings"), input_onset_window = targets::tar_target_raw("onset_window", 
        quote({
            settings[["onset_window"]]
        }), deps = "settings"), input_conditions = targets::tar_target_raw("conditions", 
        quote({
            settings[["conditions"]]
        }), deps = "settings"), input_time_window = targets::tar_target_raw("time_window", 
        quote({
            settings[["time_window"]]
        }), deps = "settings"), input_load_electrodes = targets::tar_target_raw("load_electrodes", 
        quote({
            settings[["load_electrodes"]]
        }), deps = "settings"), input_reference_name = targets::tar_target_raw("reference_name", 
        quote({
            settings[["reference_name"]]
        }), deps = "settings"), input_epoch_file_name = targets::tar_target_raw("epoch_file_name", 
        quote({
            settings[["epoch_file_name"]]
        }), deps = "settings"), input_subject_code = targets::tar_target_raw("subject_code", 
        quote({
            settings[["subject_code"]]
        }), deps = "settings"), input_project_name = targets::tar_target_raw("project_name", 
        quote({
            settings[["project_name"]]
        }), deps = "settings"), input_python_path = targets::tar_target_raw("python_path", 
        quote({
            settings[["python_path"]]
        }), deps = "settings"), input_consensus_method = targets::tar_target_raw("consensus_method", 
        quote({
            settings[["consensus_method"]]
        }), deps = "settings"), input_also_estimators = targets::tar_target_raw("also_estimators", 
        quote({
            settings[["also_estimators"]]
        }), deps = "settings"), input_restrict_to_coverage = targets::tar_target_raw("restrict_to_coverage", 
        quote({
            settings[["restrict_to_coverage"]]
        }), deps = "settings"), input_p_source_top = targets::tar_target_raw("p_source_top", 
        quote({
            settings[["p_source_top"]]
        }), deps = "settings"), input_cov_method = targets::tar_target_raw("cov_method", 
        quote({
            settings[["cov_method"]]
        }), deps = "settings"), input_conductivity = targets::tar_target_raw("conductivity", 
        quote({
            settings[["conductivity"]]
        }), deps = "settings"), input_skip_existing = targets::tar_target_raw("skip_existing", 
        quote({
            settings[["skip_existing"]]
        }), deps = "settings"), input_auto_watershed = targets::tar_target_raw("auto_watershed", 
        quote({
            settings[["auto_watershed"]]
        }), deps = "settings"), input_cache_dir = targets::tar_target_raw("cache_dir", 
        quote({
            settings[["cache_dir"]]
        }), deps = "settings"), input_output_dir = targets::tar_target_raw("output_dir", 
        quote({
            settings[["output_dir"]]
        }), deps = "settings"), input_freesurfer_home = targets::tar_target_raw("freesurfer_home", 
        quote({
            settings[["freesurfer_home"]]
        }), deps = "settings"), load_subject = targets::tar_target_raw(name = "subject", 
        command = quote({
            .__target_expr__. <- quote({
                subject <- raveio::RAVESubject$new(project_name = project_name, 
                  subject_code = subject_code)
            })
            tryCatch({
                eval(.__target_expr__.)
                return(subject)
            }, error = function(e) {
                asNamespace("ravepipeline")$resolve_pipeline_error(name = "subject", 
                  condition = e, expr = .__target_expr__.)
            })
        }), format = asNamespace("ravepipeline")$target_format_dynamic(name = "rave-subject", 
            target_export = "subject", target_expr = quote({
                {
                  subject <- raveio::RAVESubject$new(project_name = project_name, 
                    subject_code = subject_code)
                }
                subject
            }), target_depends = c("project_name", "subject_code"
            )), deps = c("project_name", "subject_code"), cue = targets::tar_cue("always"), 
        pattern = NULL, iteration = "list"), load_voltage = targets::tar_target_raw(name = "repository", 
        command = quote({
            .__target_expr__. <- quote({
                repository <- raveio::prepare_subject_voltage_with_epoch(subject = subject, 
                  epoch_name = epoch_file_name, electrodes = load_electrodes, 
                  time_windows = time_window, reference = reference_name)
            })
            tryCatch({
                eval(.__target_expr__.)
                return(repository)
            }, error = function(e) {
                asNamespace("ravepipeline")$resolve_pipeline_error(name = "repository", 
                  condition = e, expr = .__target_expr__.)
            })
        }), format = asNamespace("ravepipeline")$target_format_dynamic(name = "rave_prepare_subject_voltage_with_epoch", 
            target_export = "repository", target_expr = quote({
                {
                  repository <- raveio::prepare_subject_voltage_with_epoch(subject = subject, 
                    epoch_name = epoch_file_name, electrodes = load_electrodes, 
                    time_windows = time_window, reference = reference_name)
                }
                repository
            }), target_depends = c("subject", "epoch_file_name", 
            "load_electrodes", "time_window", "reference_name"
            )), deps = c("subject", "epoch_file_name", "load_electrodes", 
        "time_window", "reference_name"), cue = targets::tar_cue("always"), 
        pattern = NULL, iteration = "list"), build_analysis_plan = targets::tar_target_raw(name = "analysis_plan", 
        command = quote({
            .__target_expr__. <- quote({
                analysis_plan <- ica_sl_build_plan(project_name = project_name, 
                  subject_code = subject_code, epoch_file_name = epoch_file_name, 
                  reference_name = reference_name, load_electrodes = load_electrodes, 
                  conditions = conditions, onset_window = onset_window, 
                  baseline_duration = baseline_duration, screen_post_sec = screen_post_sec, 
                  soz_electrodes = soz_electrodes, output_dir = output_dir, 
                  cache_dir = cache_dir, config = list(forward_kind = forward_kind, 
                    openmeeg_ico = openmeeg_ico, vol_pos_mm = vol_pos_mm, 
                    mindist_mm = mindist_mm, conductivity = conductivity, 
                    coverage_mm = coverage_mm, restrict_to_coverage = restrict_to_coverage, 
                    noise_cov_kind = noise_cov_kind, cov_method = cov_method, 
                    lambda_method = lambda_method, snr = snr, 
                    inverse_method = inverse_method, also_estimators = also_estimators, 
                    min_ictal_gain_db = min_ictal_gain_db, artifact_topo_conc_max = artifact_topo_conc_max, 
                    artifact_line_frac_max = artifact_line_frac_max, 
                    fast_band = fast_band, line_freq = line_freq, 
                    ica_highpass_hz = ica_highpass_hz, min_ncomp_frac = min_ncomp_frac, 
                    pca_var = pca_var, ic_weight = ic_weight, 
                    h2_leader_k = h2_leader_k, p_source_top = p_source_top, 
                    auto_watershed = auto_watershed, skip_existing = skip_existing))
            })
            tryCatch({
                eval(.__target_expr__.)
                return(analysis_plan)
            }, error = function(e) {
                asNamespace("ravepipeline")$resolve_pipeline_error(name = "analysis_plan", 
                  condition = e, expr = .__target_expr__.)
            })
        }), format = asNamespace("ravepipeline")$target_format_dynamic(name = NULL, 
            target_export = "analysis_plan", target_expr = quote({
                {
                  analysis_plan <- ica_sl_build_plan(project_name = project_name, 
                    subject_code = subject_code, epoch_file_name = epoch_file_name, 
                    reference_name = reference_name, load_electrodes = load_electrodes, 
                    conditions = conditions, onset_window = onset_window, 
                    baseline_duration = baseline_duration, screen_post_sec = screen_post_sec, 
                    soz_electrodes = soz_electrodes, output_dir = output_dir, 
                    cache_dir = cache_dir, config = list(forward_kind = forward_kind, 
                      openmeeg_ico = openmeeg_ico, vol_pos_mm = vol_pos_mm, 
                      mindist_mm = mindist_mm, conductivity = conductivity, 
                      coverage_mm = coverage_mm, restrict_to_coverage = restrict_to_coverage, 
                      noise_cov_kind = noise_cov_kind, cov_method = cov_method, 
                      lambda_method = lambda_method, snr = snr, 
                      inverse_method = inverse_method, also_estimators = also_estimators, 
                      min_ictal_gain_db = min_ictal_gain_db, 
                      artifact_topo_conc_max = artifact_topo_conc_max, 
                      artifact_line_frac_max = artifact_line_frac_max, 
                      fast_band = fast_band, line_freq = line_freq, 
                      ica_highpass_hz = ica_highpass_hz, min_ncomp_frac = min_ncomp_frac, 
                      pca_var = pca_var, ic_weight = ic_weight, 
                      h2_leader_k = h2_leader_k, p_source_top = p_source_top, 
                      auto_watershed = auto_watershed, skip_existing = skip_existing))
                }
                analysis_plan
            }), target_depends = c("project_name", "subject_code", 
            "epoch_file_name", "reference_name", "load_electrodes", 
            "conditions", "onset_window", "baseline_duration", 
            "screen_post_sec", "soz_electrodes", "output_dir", 
            "cache_dir", "forward_kind", "openmeeg_ico", "vol_pos_mm", 
            "mindist_mm", "conductivity", "coverage_mm", "restrict_to_coverage", 
            "noise_cov_kind", "cov_method", "lambda_method", 
            "snr", "inverse_method", "also_estimators", "min_ictal_gain_db", 
            "artifact_topo_conc_max", "artifact_line_frac_max", 
            "fast_band", "line_freq", "ica_highpass_hz", "min_ncomp_frac", 
            "pca_var", "ic_weight", "h2_leader_k", "p_source_top", 
            "auto_watershed", "skip_existing")), deps = c("project_name", 
        "subject_code", "epoch_file_name", "reference_name", 
        "load_electrodes", "conditions", "onset_window", "baseline_duration", 
        "screen_post_sec", "soz_electrodes", "output_dir", "cache_dir", 
        "forward_kind", "openmeeg_ico", "vol_pos_mm", "mindist_mm", 
        "conductivity", "coverage_mm", "restrict_to_coverage", 
        "noise_cov_kind", "cov_method", "lambda_method", "snr", 
        "inverse_method", "also_estimators", "min_ictal_gain_db", 
        "artifact_topo_conc_max", "artifact_line_frac_max", "fast_band", 
        "line_freq", "ica_highpass_hz", "min_ncomp_frac", "pca_var", 
        "ic_weight", "h2_leader_k", "p_source_top", "auto_watershed", 
        "skip_existing"), cue = targets::tar_cue("thorough"), 
        pattern = NULL, iteration = "list"), localize_seizures = targets::tar_target_raw(name = "seizure_results", 
        command = quote({
            .__target_expr__. <- quote({
                seizure_results <- ica_sl_run_seizures(analysis_plan, 
                  python_path = python_path, freesurfer_home = freesurfer_home)
            })
            tryCatch({
                eval(.__target_expr__.)
                return(seizure_results)
            }, error = function(e) {
                asNamespace("ravepipeline")$resolve_pipeline_error(name = "seizure_results", 
                  condition = e, expr = .__target_expr__.)
            })
        }), format = asNamespace("ravepipeline")$target_format_dynamic(name = NULL, 
            target_export = "seizure_results", target_expr = quote({
                {
                  seizure_results <- ica_sl_run_seizures(analysis_plan, 
                    python_path = python_path, freesurfer_home = freesurfer_home)
                }
                seizure_results
            }), target_depends = c("analysis_plan", "python_path", 
            "freesurfer_home")), deps = c("analysis_plan", "python_path", 
        "freesurfer_home"), cue = targets::tar_cue("thorough"), 
        pattern = NULL, iteration = "list"), aggregate_seizures = targets::tar_target_raw(name = "subject_consensus", 
        command = quote({
            .__target_expr__. <- quote({
                subject_consensus <- ica_sl_aggregate(seizure_results, 
                  analysis_plan, consensus_method = consensus_method)
            })
            tryCatch({
                eval(.__target_expr__.)
                return(subject_consensus)
            }, error = function(e) {
                asNamespace("ravepipeline")$resolve_pipeline_error(name = "subject_consensus", 
                  condition = e, expr = .__target_expr__.)
            })
        }), format = asNamespace("ravepipeline")$target_format_dynamic(name = NULL, 
            target_export = "subject_consensus", target_expr = quote({
                {
                  subject_consensus <- ica_sl_aggregate(seizure_results, 
                    analysis_plan, consensus_method = consensus_method)
                }
                subject_consensus
            }), target_depends = c("seizure_results", "analysis_plan", 
            "consensus_method")), deps = c("seizure_results", 
        "analysis_plan", "consensus_method"), cue = targets::tar_cue("thorough"), 
        pattern = NULL, iteration = "list"), find_peaks = targets::tar_target_raw(name = "peak_table", 
        command = quote({
            .__target_expr__. <- quote({
                peak_table <- ica_sl_peak_table(seizure_results, 
                  subject_consensus, rns_contacts = rns_contacts)
            })
            tryCatch({
                eval(.__target_expr__.)
                return(peak_table)
            }, error = function(e) {
                asNamespace("ravepipeline")$resolve_pipeline_error(name = "peak_table", 
                  condition = e, expr = .__target_expr__.)
            })
        }), format = asNamespace("ravepipeline")$target_format_dynamic(name = NULL, 
            target_export = "peak_table", target_expr = quote({
                {
                  peak_table <- ica_sl_peak_table(seizure_results, 
                    subject_consensus, rns_contacts = rns_contacts)
                }
                peak_table
            }), target_depends = c("seizure_results", "subject_consensus", 
            "rns_contacts")), deps = c("seizure_results", "subject_consensus", 
        "rns_contacts"), cue = targets::tar_cue("thorough"), 
        pattern = NULL, iteration = "list"))
