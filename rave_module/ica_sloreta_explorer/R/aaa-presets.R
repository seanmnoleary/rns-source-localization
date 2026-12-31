#' This file runs right after `aa.R`. The goal of this script
#' is to generate a bunch of preset input components
#' and create a component container that collate all the components
NULL

# Create a component container
component_container <- ravedash::new_rave_shiny_component_container(
  module_id = module_id, pipeline_name = pipeline$pipeline_name,
  settings_file = "settings.yaml"
)

# Define components (the same data loader as the other RAVE explorer modules)
loader_project <- ravedash::presets_loader_project()
loader_subject <- ravedash::presets_loader_subject()
loader_epoch <- ravedash::presets_loader_epoch()
# `varname` is the settings.yaml entry the electrodes are saved under. The preset's
# own default ("loaded_electrodes") is not in this pipeline's settings, and looking
# up a missing entry fails with "object 'electrode_text' not found".
loader_electrodes <- ravedash::presets_loader_electrodes(varname = "load_electrodes")
loader_reference <- ravedash::presets_loader_reference()
loader_viewer <- ravedash::presets_loader_3dviewer(height = "100%")

# Register the components
component_container$add_components(
  loader_project, loader_subject, loader_epoch,
  loader_electrodes, loader_reference, loader_viewer
)
