
# ============================================================
# SpeciTimes - Analyze Species Intervals
# ============================================================
#
# Frequency-based time to speciation analysis.
#
# 1. Discrete time-point occupancy
#    - Default time step: 0.1 Myr
#    - Includes zero and both interval endpoints
#
# 2. Kernel density estimation (KDE)
#    - Preliminary TTS estimate
#    - Uses expanded occupancy frequencies
#    - Default bandwidth: 0.5 Myr
#
# 3. BOOTMODE / HRM
#    - Primary TTS estimate
#    - Uses expanded occupancy frequencies
#    - Provides bootstrap uncertainty
#    - Runs when requested
#
# Compatible with:
#   tts_analysis_ui(id)
#   tts_analysis_server(id, generated_intervals = NULL)
#
# Required:
#   shiny, bslib, ggplot2, dplyr, tibble,
#   readr, processx, stringr, patchwork
#
# Also requires bootmode_v3.py in working directory.
#
# ============================================================
# ============================================================
# 1. READ AND VALIDATE INTERVAL DATA
# ============================================================

tts_prepare_data <- function(data) {
  
  stopifnot(is.data.frame(data))
  
  if (nrow(data) == 0L) {
    stop("No species intervals were supplied.")
  }
  
  # Accept several naming conventions.
  
  normalized <- tolower(trimws(names(data)))
  normalized <- gsub("[._]+", " ", normalized)
  normalized <- gsub("\\s+", " ", normalized)
  
  find_column <- function(options) {
    idx <- match(options, normalized, nomatch = 0L)
    idx <- idx[idx > 0L]
    
    if (length(idx) == 0L) {
      return(NA_character_)
    }
    
    names(data)[idx[1L]]
  }
  
  species_col <- find_column(
    c("species", "sp")
  )
  
  crown_col <- find_column(
    c(
      "crown age",
      "crown time",
      "crown age mya",
      "crown age myr",
      "crown"
    )
  )
  
  stem_col <- find_column(
    c(
      "stem age",
      "stem time",
      "stem age mya",
      "stem age myr",
      "stem"
    )
  )
  
  if (
    is.na(crown_col) ||
    is.na(stem_col)
  ) {
    stop(
      paste(
        "CSV requires crown_age and stem_age",
        "(or equivalent crown/stem column names)."
      )
    )
  }
  
  # Species labels are optional for interval analysis.
  
  if (is.na(species_col)) {
    data$species <- paste0(
      "Interval_",
      seq_len(nrow(data))
    )
  } else {
    data$species <- as.character(
      data[[species_col]]
    )
  }
  
  data$crown_age <- suppressWarnings(
    as.numeric(data[[crown_col]])
  )
  
  data$stem_age <- suppressWarnings(
    as.numeric(data[[stem_col]])
  )
  
  if (
    any(!is.finite(data$crown_age)) ||
    any(!is.finite(data$stem_age))
  ) {
    stop("Crown and stem ages must be numeric and finite.")
  }
  
  if (any(data$crown_age < 0)) {
    stop("Crown ages cannot be negative.")
  }
  
  if (any(data$stem_age <= data$crown_age)) {
    stop("Each stem age must exceed its crown age.")
  }
  
  data |>
    dplyr::mutate(
      interval_id = dplyr::row_number(),
      species = ifelse(
        is.na(species) | species == "",
        paste0("Interval_", interval_id),
        species
      )
    )
}


# ============================================================
# 2. KERNEL DENSITY ESTIMATION (KDE)
# ============================================================
#
# Uses the expanded frequency-bin data to estimate
# a preliminary mode while BOOTMODE runs.
#
# Default Gaussian bandwidth = 0.5 Myr.
# ============================================================

tts_kde <- function(
    data,
    bandwidth = 0.5
) {
  
  kde <- stats::density(
    data,
    bw = bandwidth,
    kernel = "gaussian",
    from = 0,
    n = 4096
  )
  
  peak_idx <- which.max(kde$y)
  
  list(
    
    curve = tibble::tibble(
      time = kde$x,
      density = kde$y
    ),
    
    mode = kde$x[peak_idx],
    
    max_density = kde$y[peak_idx],
    
    bandwidth = kde$bw
  )
}

# ============================================================
# 3. DISCRETE TIME-POINT OCCUPANCY
# ============================================================
#
# Default grid:
#   0.0, 0.1, 0.2, 0.3, ... Myr
#
# A time point is counted when:
#   crown_age <= time_point <= stem_age
#
# Values are repeated according to occupancy
# before passing them to BOOTMODE.
#
# A difference array avoids scanning every interval
# separately for every time point.
# ============================================================

tts_discrete_frequencies <- function(
    data,
    time_step = 0.1
) {
  
  if (
    length(time_step) != 1L ||
    !is.finite(time_step) ||
    time_step <= 0
  ) {
    stop("Time step must be positive.")
  }
  
  n_points <- ceiling(max(data$stem_age) / time_step) + 1
  
  if (
    !is.finite(n_points) ||
    n_points < 1 ||
    n_points > 1000000
  ) {
    stop("Invalid grid size. Check intervals or time step.")
  }
  
  n_points <- as.integer(n_points)
  
  time_points <- round(
    (seq_len(n_points) - 1L) * time_step,
    6
  )
  
  first <- findInterval(
    data$crown_age,
    time_points,
    left.open = TRUE
  ) + 1L
  
  last <- findInterval(
    data$stem_age,
    time_points
  )
  
  first <- pmax(first, 1L)
  
  eligible <- first <= last &
    first <= n_points &
    last >= 1L
  
  differences <- tabulate(
    first[eligible],
    nbins = n_points + 1L
  ) -
    tabulate(
      last[eligible] + 1L,
      nbins = n_points + 1L
    )
  
  frequency <- head(
    cumsum(differences),
    n_points
  )
  
  tibble::tibble(
    
    time_point = time_points,
    
    frequency = frequency,
    
    cumulative_frequency = cumsum(frequency)
  )
}


tts_expand_discrete <- function(point_data) {
  
  positive <- point_data |>
    dplyr::filter(frequency > 0)
  
  if (nrow(positive) == 0L) {
    stop(
      "No discrete points fall within the intervals."
    )
  }
  
  total <- sum(positive$frequency)
  
  if (total > 5000000) {
    stop(
      paste(
        "BOOTMODE input would exceed five million",
        "values. Use a larger time step."
      )
    )
  }
  
  rep(
    positive$time_point,
    times = positive$frequency
  )
}

tts_interval_map <- function(data) {
  
  boundaries <- sort(
    unique(c(data$crown_age, data$stem_age))
  )
  
  starts <- head(boundaries, -1L)
  ends <- tail(boundaries, -1L)
  
  midpoints <- starts + (ends - starts) / 2
  
  overlap <- findInterval(
    midpoints,
    sort(data$crown_age)
  ) -
    findInterval(
      midpoints,
      sort(data$stem_age)
    )
  
  dplyr::bind_rows(
    
    lapply(seq_len(nrow(data)), function(i) {
      
      included <- starts >= data$crown_age[i] &
        ends <= data$stem_age[i]
      
      tibble::tibble(
        xmin = starts[included],
        xmax = ends[included],
        interval_index = i,
        overlap = overlap[included]
      )
    })
  )
}

# ============================================================
# 4. BOOTMODE PYTHON INTERFACE
# ============================================================
#
# Retains bootmode_v3.py and the original
# nested outer/inner bootstrap calculation.
# ============================================================

run_hrm_python <- function(
    values,
    outer_iterations,
    inner_iterations,
    progress_callback = NULL
) {
  
  data_file <- tempfile(fileext = ".txt")
  output_file <- tempfile(fileext = ".csv")
  response_file <- tempfile(fileext = ".txt")
  
  on.exit(
    unlink(
      c(data_file, output_file, response_file)
    ),
    add = TRUE
  )
  
  writeLines(
    as.character(stats::na.omit(values)),
    data_file
  )
  
  data_file <- normalizePath(
    data_file,
    winslash = "/",
    mustWork = TRUE
  )
  
  output_file <- normalizePath(
    output_file,
    winslash = "/",
    mustWork = FALSE
  )
  
  # Exact response order required by bootmode_v3.py.
  
  writeLines(
    c(
      paste0('"', data_file, '"'),
      paste0('"', output_file, '"'),
      "",
      "y",
      as.character(outer_iterations),
      as.character(inner_iterations)
    ),
    response_file
  )
  
  python_script <- normalizePath(
    "bootmode_v3.py",
    winslash = "/",
    mustWork = TRUE
  )
  
  candidates <- if (.Platform$OS.type == "windows") {
    c("python", "python3")
  } else {
    c("python3", "python")
  }
  
  locations <- unname(Sys.which(candidates))
  locations <- locations[nzchar(locations)]
  
  if (length(locations) == 0L) {
    stop("Python could not be found.")
  }
  
  python_exe <- normalizePath(
    locations[1],
    winslash = "/",
    mustWork = TRUE
  )
  
  proc <- processx::process$new(
    command = python_exe,
    args = c("-u", python_script),
    stdin = response_file,
    stdout = "|",
    stderr = "|"
  )
  
  output_log <- character()
  progress_buffer <- ""
  
  last_outer <- NA_integer_
  last_inner <- NA_integer_
  
  read_chunks <- function() {
    
    chunks <- c(
      proc$read_output(),
      proc$read_error()
    )
    
    paste0(chunks, collapse = "")
  }
  
  while (proc$is_alive()) {
    
    proc$poll_io(100)
    
    chunk <- read_chunks()
    
    if (!nzchar(chunk)) {
      next
    }
    
    output_log <- c(output_log, chunk)
    
    progress_buffer <- paste0(
      progress_buffer,
      chunk
    )
    
    clean <- stringr::str_replace_all(
      progress_buffer,
      "\033\\[[0-9;?]*[ -/]*[@-~]",
      ""
    )
    
    matches <- stringr::str_match_all(
      clean,
      "outer\\s+(\\d+)/(\\d+),\\s*inner\\s+(\\d+)/(\\d+)"
    )[[1]]
    
    if (nrow(matches) > 0L) {
      
      latest <- matches[nrow(matches), ]
      
      current_outer <- as.integer(latest[2])
      current_inner <- as.integer(latest[4])
      
      changed <-
        is.na(last_outer) ||
        is.na(last_inner) ||
        current_outer != last_outer ||
        current_inner != last_inner
      
      if (changed && !is.null(progress_callback)) {
        
        progress_callback(
          outer = current_outer,
          inner = current_inner
        )
      }
      
      last_outer <- current_outer
      last_inner <- current_inner
    }
    
    if (nchar(progress_buffer) > 10000L) {
      progress_buffer <- substr(
        progress_buffer,
        nchar(progress_buffer) - 5000L,
        nchar(progress_buffer)
      )
    }
  }
  
  output_log <- c(
    output_log,
    read_chunks()
  )
  
  status <- proc$get_exit_status()
  
  if (!is.null(status) && status != 0L) {
    stop(paste(output_log, collapse = "\n"))
  }
  
  if (!file.exists(output_file)) {
    stop(
      paste(
        "BOOTMODE did not create its output CSV.",
        paste(output_log, collapse = "\n")
      )
    )
  }
  
  readr::read_csv(
    output_file,
    show_col_types = FALSE
  )
}


# ============================================================
# 5. USER INTERFACE
# ============================================================

tts_analysis_ui <- function(id) {
  
  ns <- shiny::NS(id)
  
  shiny::tagList(
    
    shiny::h2(
      "Time to Speciation Interval Analysis"
    ),
    
    shiny::sidebarLayout(
      
      shiny::sidebarPanel(
        
        shiny::fileInput(
          ns("file"),
          "Upload interval CSV",
          accept = ".csv"
        ),
        
        shiny::helpText(
          "Upload species, crown_age and stem_age columns."
        ),
        
        shiny::tags$hr(),
        
        shiny::h4("Frequency distribution"),
        
        shiny::numericInput(
          ns("binwidth"),
          "Time step (Myr)",
          value = 0.1,
          min = 0.01,
          step = 0.01
        ),
        
        shiny::tags$hr(),
        
        shiny::h4("Preliminary KDE"),
        
        shiny::numericInput(
          ns("kde_bandwidth"),
          "KDE bandwidth (Myr)",
          value = 0.5,
          min = 0.001,
          step = 0.1
        ),
        
        shiny::strong("Preliminary TTS estimate"),
        
        shiny::textOutput(
          ns("preliminary_kde")
        ),
        
        shiny::br(),
        
        shiny::tags$hr(),
        
        shiny::h4("BOOTMODE / HRM"),
        
        shiny::numericInput(
          ns("bootmode_outer"),
          "BOOTMODE outer iterations",
          value = 1000,
          min = 100,
          step = 100
        ),
        
        shiny::numericInput(
          ns("bootmode_inner"),
          "BOOTMODE inner iterations",
          value = 1000,
          min = 10,
          step = 10
        ),
        
        shiny::actionButton(
          ns("start_analysis"),
          "Start BOOTMODE analysis"
        ),
        
        shiny::tags$hr(),
        
        shiny::h4("Figure settings"),
        
        shiny::radioButtons(
          ns("y_type"),
          "Main figure",
          choices = c(
            "Kernel density estimate" = "Density",
            "Frequency histogram" = "Histogram"
          ),
          selected = "Density"
        ),
        
        shiny::checkboxInput(
          ns("show_intervals"),
          "Show individual intervals and overlap colors",
          value = FALSE
        ),
        
        shiny::sliderInput(
          ns("x_limits"),
          "X-axis limits (Myr)",
          min = 0,
          max = 500,
          value = c(0, 500),
          step = 0.1
        ),
        
        shiny::tags$hr(),
        
        shiny::downloadButton(
          ns("download_data"),
          "Download interval CSV"
        ),
        
        shiny::br(),
        shiny::br(),
        
        shiny::downloadButton(
          ns("download_plot"),
          "Download plot"
        ),
        
        shiny::br(),
        shiny::br(),
        
        shiny::downloadButton(
          ns("download_bootmode"),
          "Download BOOTMODE statistics"
        )
      ),
      
      shiny::mainPanel(
        
        bslib::accordion(
          
          bslib::accordion_panel(
            "TTS interval plot",
            shiny::plotOutput(
              ns("tts_plot"),
              height = "750px"
            )
          ),
          
          bslib::accordion_panel(
            "TTS estimates",
            shiny::tableOutput(
              ns("quick_estimates")
            ),
            shiny::textOutput(
              ns("bootmode_status")
            ),
            shiny::tableOutput(
              ns("tts_mode_table")
            )
          ),
          
          bslib::accordion_panel(
            "Data preview",
            shiny::tableOutput(
              ns("preview")
            )
          ),
          
          bslib::accordion_panel(
            "Methods",
            shiny::tableOutput(
              ns("methods_table")
            )
          ),
          
          open = "TTS interval plot",
          multiple = TRUE
        )
      )
    )
  )
}


# ============================================================
# 6. SERVER
# ============================================================

tts_analysis_server <- function(
    id,
    generated_intervals = NULL
) {
  
  shiny::moduleServer(
    id,
    function(input, output, session) {
      
      # ====================================================
      # 6A. INPUT DATA
      # ====================================================
      
      tts_data <- shiny::reactive({
        
        if (!is.null(input$file)) {
          
          raw <- readr::read_csv(
            input$file$datapath,
            show_col_types = FALSE
          )
          
        } else {
          
          shiny::req(
            !is.null(generated_intervals)
          )
          
          raw <- generated_intervals()
          
          shiny::req(
            !is.null(raw),
            nrow(raw) > 0L
          )
        }
        
        tts_prepare_data(raw)
      })
      
      # Set x-axis extent after data arrives.
      
      shiny::observeEvent(tts_data(), {
        
        data <- tts_data()
        
        max_age <- max(data$stem_age)
        
        slider_step <- if (max_age <= 10) {
          0.5
        } else if (max_age <= 50) {
          5
        } else if (max_age <= 100) {
          10
        } else if (max_age <= 500) {
          50
        } else {
          100
        }
        
        max_age <- ceiling(max_age / slider_step) * slider_step
        
        shiny::updateSliderInput(
          session,
          "x_limits",
          min = 0,
          max = max_age,
          value = c(0, max_age),
          step = 0.1
        )
        
      }, ignoreInit = FALSE)
      
      
      # ====================================================
      # 6B. DISCRETE FREQUENCIES AND PRELIMINARY KDE
      # ====================================================
      
      preliminary_point_frequencies <- shiny::reactive({
        
        tts_discrete_frequencies(
          tts_data(),
          time_step = input$binwidth
        )
      })
      
      expanded_values <- shiny::reactive({
        
        tts_expand_discrete(
          preliminary_point_frequencies()
        )
      })
      
      kde_result <- shiny::reactive({
        
        tts_kde(
          expanded_values(),
          bandwidth = input$kde_bandwidth
        )
      })
      
      output$preliminary_kde <- shiny::renderText({
        
        result <- kde_result()
        
        paste0(
          round(result$mode, 3),
          " Myr"
        )
      })
      
      output$quick_estimates <- shiny::renderTable({
        
        kde <- kde_result()
        
        tibble::tibble(
          
          Method = "Preliminary KDE",
          
          `TTS (Myr)` = round(kde$mode, 3),
          
          Details = paste0(
            "Bandwidth: ",
            kde$bandwidth,
            " Myr"
          )
        )
        
      }, rownames = FALSE)
      
      # ====================================================
      # 6D. BOOTMODE
      # ====================================================
      
      analysis_run <- shiny::reactiveVal(NULL)
      hrm_result <- shiny::reactiveVal(NULL)
      
      shiny::observeEvent(input$start_analysis, {
        
        # Clear previous results.
        
        hrm_result(NULL)
        
        # Capture current data and settings.
        
        run <- list(
          data = tts_data(),
          time_step = input$binwidth,
          outer = as.integer(input$bootmode_outer),
          inner = as.integer(input$bootmode_inner)
        )
        
        analysis_run(run)
        
        # Generate BOOTMODE input.
        
        frequencies <- tts_discrete_frequencies(
          run$data,
          time_step = run$time_step
        )
        
        values <- tts_expand_discrete(frequencies)
        
        # Execute BOOTMODE.
        
        result <- shiny::withProgress(
          
          message = "Running BOOTMODE",
          value = 0,
          min = 0,
          max = run$outer,
          
          {
            
            run_hrm_python(
              
              values = values,
              
              outer_iterations = run$outer,
              
              inner_iterations = run$inner,
              
              progress_callback = function(outer, inner) {
                
                progress <- (outer - 1) +
                  inner / run$inner
                
                shiny::setProgress(
                  
                  value = progress,
                  
                  detail = paste0(
                    "Outer ", outer, "/", run$outer,
                    " | Inner ", inner, "/", run$inner
                  )
                )
              }
            )
          }
        )
        
        # Store completed results.
        
        hrm_result(result)
        
      }, ignoreInit = TRUE)
      # ====================================================
      # 6E. BOOTMODE RESULT TABLE
      # ====================================================
      
      output$bootmode_status <- shiny::renderText({
        
        if (input$start_analysis == 0) {
          
          return("Click Start BOOTMODE analysis to calculate TTS.")
        }
        
        result <- hrm_result()
        run <- analysis_run()
        
        if (is.null(result) || is.null(run)) {
          return("BOOTMODE results are not yet available.")
        }
        
        if (
          !identical(run$data, tts_data()) ||
          !identical(run$time_step, input$binwidth)
        ) {
          
          return("Input data or time step changed. Please rerun BOOTMODE.")
        }
        
        "BOOTMODE analysis complete."
      })
      
      output$tts_mode_table <- shiny::renderTable({
        
        shiny::req(input$start_analysis > 0)
        
        run <- analysis_run()
        
        shiny::req(run, hrm_result())
        
        shiny::req(
          identical(run$data, tts_data()),
          identical(run$time_step, input$binwidth)
        )
        
        result <- hrm_result() |>
          dplyr::slice(1)
        
        tibble::tibble(
          
          Method = "BOOTMODE / HRM",
          
          `Time step (Myr)` = run$time_step,
          
          `TTS (Myr)` = round(
            result$mode,
            3
          ),
          
          `95% CI lower` = round(
            result$ci_low_2_5_percent,
            3
          ),
          
          `95% CI upper` = round(
            result$ci_high_97_5_percent,
            3
          ),
          
          `Bootstrap SE` = round(
            result$bootstrap_std_error,
            3
          )
        )
        
      }, rownames = FALSE)
      
      valid_bootmode <- shiny::reactive({
        
        run <- analysis_run()
        result <- hrm_result()
        
        if (is.null(run) || is.null(result)) {
          return(NULL)
        }
        
        if (
          !identical(run$data, tts_data()) ||
          !identical(run$time_step, input$binwidth)
        ) {
          return(NULL)
        }
        
        result |>
          dplyr::slice(1)
      })
      
      # ====================================================
      # 6F. FIGURE
      # ====================================================
      
      tts_plot_object <- shiny::reactive({
        
        data <- tts_data()
        plot_type <- input$y_type
        show_map <- isTRUE(input$show_intervals)
        x_limits <- input$x_limits
        
        # --------------------------------------------------
        # 1. MAIN FIGURE
        # --------------------------------------------------
        
        if (plot_type == "Density") {
          
          kde <- kde_result()
          
          main_plot <- ggplot2::ggplot(
            kde$curve,
            ggplot2::aes(x = time, y = density)
          ) +
            
            ggplot2::geom_area(
              fill = "turquoise3",
              alpha = 0.35
            ) +
            
            ggplot2::geom_line(
              color = "turquoise4",
              linewidth = 1
            ) +
            
            ggplot2::geom_vline(
              xintercept = kde$mode,
              linetype = "dashed",
              linewidth = 0.8
            ) +
            
            ggplot2::labs(
              title = "Kernel density estimate",
              x = "Time (Myr)",
              y = "Density"
            )
          
          reference_time <- kde$mode
          
        } else {
          
          points <- preliminary_point_frequencies()
          
          modal_points <- points |>
            dplyr::filter(
              frequency == max(frequency),
              frequency > 0
            )
          
          main_plot <- ggplot2::ggplot(
            points,
            ggplot2::aes(
              x = time_point,
              y = frequency
            )
          ) +
            
            ggplot2::geom_col(
              width = input$binwidth,
              fill = "turquoise3"
            ) +
            
            ggplot2::geom_vline(
              xintercept = modal_points$time_point,
              linetype = "dashed",
              linewidth = 0.8
            ) +
            
            ggplot2::labs(
              title = "Discrete interval occupancy",
              x = "Time (Myr)",
              y = "Number of intervals"
            )
          
          reference_time <- modal_points$time_point
        }
        
        # Main plot formatting
        # Add BOOTMODE estimate and confidence interval.
        
        boot <- valid_bootmode()
        
        if (!is.null(boot)) {
          
          main_plot <- main_plot +
            
            ggplot2::annotate(
              "rect",
              xmin = boot$ci_low_2_5_percent,
              xmax = boot$ci_high_97_5_percent,
              ymin = -Inf,
              ymax = Inf,
              fill = "firebrick",
              alpha = 0.12
            ) +
            
            ggplot2::geom_vline(
              xintercept = boot$mode,
              color = "firebrick",
              linewidth = 1,
              linetype = "solid"
            )
        }
        
        main_plot <- main_plot +
          
          ggplot2::coord_cartesian(
            xlim = x_limits
          ) +
          
          ggplot2::theme_classic(
            base_size = 12
          ) +
          
          ggplot2::theme(
            plot.title = ggplot2::element_text(
              hjust = 0.5,
              face = "bold"
            )
          )
        
        # Return main figure if interval map is disabled.
        
        if (!show_map) {
          return(main_plot)
        }
        
        # --------------------------------------------------
        # 2. INDIVIDUAL INTERVAL MAP
        # --------------------------------------------------
        
        map_data <- tts_interval_map(data)
        
        interval_plot <- ggplot2::ggplot(
          map_data
        ) +
          
          ggplot2::geom_segment(
            ggplot2::aes(
              x = xmin,
              xend = xmax,
              y = interval_index,
              yend = interval_index,
              color = overlap
            ),
            linewidth = 1.5,
            lineend = "butt"
          ) +
          
          ggplot2::scale_color_gradient(
            low = "#F7C6D9",
            high = "#123B7A",
            name = "Overlapping\nintervals"
          ) +
          
          ggplot2::coord_cartesian(
            xlim = x_limits
          ) +
          
          ggplot2::labs(
            title = "Species intervals",
            x = "Time (Myr)",
            y = NULL
          ) +
          
          ggplot2::theme_classic(
            base_size = 12
          ) +
          
          ggplot2::theme(
            axis.text.y = ggplot2::element_blank(),
            axis.ticks.y = ggplot2::element_blank(),
            axis.line.y = ggplot2::element_blank(),
            
            plot.title = ggplot2::element_text(
              hjust = 0.5,
              face = "bold"
            ),
            
            legend.position = "bottom"
          )
        
        # --------------------------------------------------
        # 3. PRELIMINARY REFERENCE LINE
        # --------------------------------------------------
        
        if (length(reference_time) > 0L) {
          
          interval_plot <- interval_plot +
            
            ggplot2::geom_vline(
              xintercept = reference_time,
              linetype = "dashed",
              linewidth = 0.7
            )
        }
        
        # --------------------------------------------------
        # 4. COMBINE PLOTS
        # --------------------------------------------------
        
        patchwork::wrap_plots(
          main_plot,
          interval_plot,
          ncol = 1,
          heights = c(2, 1.3)
        )
      })
      
      output$tts_plot <- shiny::renderPlot({
        
        tts_plot_object()
        
      })
      # ====================================================
      # 6G. DATA AND METHODS
      # ====================================================
      
      output$preview <- shiny::renderTable({
        
        tts_data() |>
          dplyr::select(
            dplyr::any_of(
              c(
                "tree_file",
                "species",
                "crown_age",
                "stem_age",
                "speciation_interval"
              )
            )
          ) |>
          utils::head(30)
        
      }, rownames = FALSE)
      
      
      output$methods_table <- shiny::renderTable({
        
        data <- tts_data()
        
        tibble::tibble(
          
          Component = c(
            "Number of species intervals",
            "Distribution",
            "Endpoint inclusion",
            "Discrete time step",
            "KDE bandwidth",
            "BOOTMODE outer iterations",
            "BOOTMODE inner iterations"
          ),
          
          Setting = c(
            as.character(nrow(data)),
            "Occupancy-weighted discrete time points",
            "Inclusive; grid starts at zero",
            paste0(input$binwidth, " Myr"),
            paste0(input$kde_bandwidth, " Myr"),
            as.character(input$bootmode_outer),
            as.character(input$bootmode_inner)
          )
        )
        
      }, rownames = FALSE)
      
      
      # ====================================================
      # 6H. DOWNLOADS
      # ====================================================
      
      output$download_data <-
        shiny::downloadHandler(
          
          filename = function() {
            "tts_intervals.csv"
          },
          
          content = function(file) {
            
            readr::write_csv(
              tts_data(),
              file
            )
          }
        )
      
      
      output$download_plot <-
        shiny::downloadHandler(
          
          filename = function() {
            
            paste0(
              "tts_",
              tolower(input$y_type),
              "_plot.png"
            )
          },
          
          content = function(file) {
            
            ggplot2::ggsave(
              
              filename = file,
              
              plot = tts_plot_object(),
              
              width = 9,
              
              height = if (
                isTRUE(input$show_intervals)
              ) 8 else 6,
              
              dpi = 300
            )
          }
        )
      
      
      output$download_bootmode <-
        shiny::downloadHandler(
          
          filename = function() {
            
            paste0(
              "bootmode_statistics_",
              Sys.Date(),
              ".csv"
            )
          },
          
          content = function(file) {
            
            shiny::req(input$start_analysis > 0)
            
            run <- analysis_run()
            
            shiny::req(run, hrm_result())
            
            result <- hrm_result() |>
              dplyr::select(
                -dplyr::any_of("source_file")
              ) |>
              dplyr::mutate(
                n_intervals = nrow(run$data),
                time_step = run$time_step,
                outer_iterations = run$outer,
                inner_iterations = run$inner
              )
            
            readr::write_csv(
              result,
              file
            )
          }
        )
      
    }
  )
}

# ============================================================
# END OF ANALYZE INTERVALS MODULE
# ============================================================