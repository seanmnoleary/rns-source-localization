# UI components for loader
loader_html <- function(session = shiny::getDefaultReactiveDomain()){

  ravedash::simple_layout(
    input_width = 4L,
    container_fixed = TRUE,
    container_style = 'max-width:1444px;',
    input_ui = {
      # project & subject
      ravedash::input_card(
        title = "Data Selection",
        class_header = "",

        ravedash::flex_group_box(
          title = "Project and Subject",

          shidashi::flex_item(
            loader_project$ui_func()
          ),
          shidashi::flex_item(
            loader_subject$ui_func()
          )
        ),

        loader_epoch$ui_func(),
        shiny::helpText(
          "Choose the epoch that marks each seizure onset. The localization reads its own",
          "window around every onset (-12 to +12 s with the default settings), so the",
          "recording must extend that far; the window loaded here only fills the seizure list."
        ),

        ravedash::flex_group_box(
          title = "Electrodes and Reference",

          loader_reference$ui_func(),
          shidashi::flex_break(),
          shidashi::flex_item(
            loader_electrodes$ui_func()
          )
        ),

        footer = shiny::tagList(
          dipsaus::actionButtonStyled(
            inputId = ns("loader_ready_btn"),
            label = "Load subject",
            type = "primary",
            width = "100%"
          )
        )

      )
    },
    output_ui = {
      ravedash::output_card(
        title = "3D Viewer",
        class_body = "no-padding min-height-650 height-650",
        loader_viewer$ui_func()
      )
    }
  )

}


# Server functions for loader
loader_server <- function(input, output, session, ...){

  # When a loaded subject is already there, the data loader starts closed and its
  # epoch and reference lists stay empty until it is opened. Fill them in here.
  shiny::bindEvent(
    ravedash::safe_observe({
      if (isTRUE(as.logical(ravedash::watch_loader_opened()))) return()
      if (!isTRUE(loader_subject$sv$is_valid())) return()
      subject <- loader_subject$get_tool("get_subject")()
      if (!inherits(subject, "RAVESubject")) return()
      saved <- pipeline$get_settings()
      shiny::updateSelectInput(
        session = session, inputId = loader_epoch$id,
        choices = subject$epoch_names, selected = saved$epoch_file_name %OF% subject$epoch_names
      )
      shiny::updateSelectInput(
        session = session, inputId = loader_reference$id,
        choices = subject$reference_names, selected = saved$reference_name %OF% subject$reference_names
      )
    }),
    loader_project$current_value, loader_subject$current_value,
    ravedash::watch_loader_opened(),
    ignoreNULL = TRUE
  )

  # Triggers the event when `input$loader_ready_btn` is changed
  # i.e. loader button is pressed
  shiny::bindEvent(
    ravedash::safe_observe({
      # gather information from preset UIs
      settings <- component_container$collect_settings(
        ids = c(
          "loader_project_name",
          "loader_subject_code",
          "loader_electrode_text",
          "loader_epoch_name",
          "loader_reference_name"
        )
      )
      missing_choice <- c("an epoch", "a reference")[
        c(ica_sl_blank(settings$epoch_choice), ica_sl_blank(settings$reference_name))]
      if (length(missing_choice)) {
        dipsaus::shiny_alert2(
          title = "Not loaded",
          text = sprintf("Please choose %s first.", paste(missing_choice, collapse = " and ")),
          icon = "warning", auto_close = TRUE, buttons = "OK"
        )
        return()
      }

      # Save the variables into pipeline settings file
      pipeline$set_settings(
        project_name = settings$project_name,
        subject_code = settings$subject_code,
        epoch_file_name = settings$epoch_choice,
        time_window = c(
          settings$epoch_choice__trial_starts,
          settings$epoch_choice__trial_ends
        ),
        reference_name = settings$reference_name,
        load_electrodes = settings$load_electrodes
      )

      # Check if user has asked to set the epoch & reference to be the default
      default_epoch <- isTRUE(loader_epoch$get_sub_element_input("default"))
      default_reference <- isTRUE(loader_reference$get_sub_element_input("default"))

      # --------------------- Run the pipeline! ---------------------

      # Pop up alert to prevent user from making any changes (auto_close=FALSE)
      # This requires manually closing the alert window
      dipsaus::shiny_alert2(
        title = "Loading in progress",
        text = paste(
          "Everything takes time. Some might need more patience than others."
        ), icon = "info", auto_close = FALSE, buttons = FALSE
      )

      # Run the pipeline target `repository`
      # Use `as_promise=TRUE` to make result as a promise
      res <- pipeline$run(
        as_promise = TRUE,
        names = "repository",
        scheduler = "none",
        type = "smart",  # parallel
        callr_function = NULL,
        progress_quiet = TRUE
      )

      # The `res` contains a promise that might not have finished yet,
      # so register functions to run when the promise is resolved
      res$promise$then(

        # When data can be imported
        onFulfilled = function(e){

          # Set epoch and/or reference as default
          if(default_epoch || default_reference){
            repo <- pipeline$read("repository")
            if(default_epoch){
              repo$subject$set_default("epoch_name", repo$epoch_name)
            }
            if(default_reference) {
              repo$subject$set_default("reference_name", repo$reference_name)
            }
          }

          # Let the module know the data has been changed
          ravedash::fire_rave_event('data_changed', Sys.time())
          ravedash::logger("Data has been loaded")

          # Close the alert
          dipsaus::close_alert2()
        },


        # this is what should happen when pipeline fails
        onRejected = function(e){

          # Close the alert
          dipsaus::close_alert2()

          # Immediately open a new alert showing the error messages
          dipsaus::shiny_alert2(
            title = "Errors",
            text = paste(
              "Found an error while loading the voltage data:\n\n",
              paste(e$message, collapse = "\n")
            ),
            icon = "error",
            danger_mode = TRUE,
            auto_close = FALSE
          )
        }
      )
    }),
    input$loader_ready_btn, ignoreNULL = TRUE, ignoreInit = TRUE
  )

}
