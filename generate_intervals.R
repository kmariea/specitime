
# ============================================================
# SpeciTimes - Generate Species Intervals
# ============================================================
#
# Purpose:
#   Generate crown-to-stem speciation intervals from
#   rooted, ultrametric, time-calibrated phylogenies.
#
# This module does NOT:
#   - Generate time bins
#   - Calculate TTS
#   - Calculate KDE
#   - Run BOOTMODE
#
# Required packages:
#   shiny, bslib, ape, dplyr, tibble, purrr,
#   stringr, readr
#
# Tree branch lengths must be in Myr.
#
# ============================================================


# ============================================================
# 1. USER INTERFACE
# ============================================================

generate_intervals_ui <- function(id) {
  
  ns <- shiny::NS(id)
  
  shiny::tagList(
    
    shiny::h2(
      "Generate Species Intervals From Trees"
    ),
    
    shiny::sidebarLayout(
      
      shiny::sidebarPanel(
        
        # ----------------------------------------------------
        # Tree upload
        # ----------------------------------------------------
        
        shiny::fileInput(
          ns("tree_file"),
          "Upload timetree",
          accept = c(
            ".nwk",
            ".tree",
            ".tre",
            ".treefile"
          )
        ),
        
        shiny::helpText(
          paste(
            "Upload a rooted, ultrametric timetree.",
            "Branch lengths must represent time in Myr.",
            "Tip labels should use Genus_species",
            "or Genus_species_uniqueID.",
            "Unclassified tips should use Genus_sp._ID."
          )
        ),
        
        shiny::tags$hr(),
        
        # ----------------------------------------------------
        # Species classification
        # ----------------------------------------------------
        
        shiny::numericInput(
          ns("monophyly_threshold"),
          "Minimum monophyly (%)",
          value = 100,
          min = 0,
          max = 100,
          step = 1
        ),
        
        shiny::radioButtons(
          ns("unclassified_handling"),
          "Unclassified tips",
          choices = c(
            "Ignore" = "ignore",
            "Count as non-monophyly" = "include"
          ),
          selected = "ignore"
        ),
        
        shiny::tags$hr(),
        
        # ----------------------------------------------------
        # Species merging
        # ----------------------------------------------------
        
        shiny::h4("Merge species"),
        
        shiny::selectInput(
          ns("merge_species_1"),
          "Keep species name",
          choices = NULL
        ),
        
        shiny::selectInput(
          ns("merge_species_2"),
          "Merge this species into it",
          choices = NULL
        ),
        
        shiny::actionButton(
          ns("merge_species"),
          "Merge species"
        ),
        
        shiny::tags$hr(),
        
        # ----------------------------------------------------
        # Generate and export
        # ----------------------------------------------------
        
        shiny::actionButton(
          ns("add_tree"),
          "Add tree intervals"
        ),
        
        shiny::br(),
        shiny::br(),
        
        shiny::downloadButton(
          ns("download_intervals"),
          "Download generated intervals"
        )
      ),
      
      shiny::mainPanel(
        
        bslib::accordion(
          
          bslib::accordion_panel(
            "Tree figure",
            shiny::plotOutput(
              ns("tree_plot"),
              height = "700px"
            )
          ),
          
          bslib::accordion_panel(
            "Tree summary",
            shiny::tableOutput(
              ns("tree_summary")
            )
          ),
          
          bslib::accordion_panel(
            "Generated intervals",
            shiny::tableOutput(
              ns("interval_preview")
            )
          ),
          
          bslib::accordion_panel(
            "Recognized tip names",
            shiny::tableOutput(
              ns("tip_species_preview")
            )
          ),
          
          bslib::accordion_panel(
            "Species groups",
            shiny::tableOutput(
              ns("species_groups_preview")
            )
          ),
          
          open = "Tree summary",
          multiple = TRUE
        )
      )
    )
  )
}


# ============================================================
# 2. SERVER
# ============================================================

generate_intervals_server <- function(id) {
  
  shiny::moduleServer(
    id,
    function(input, output, session) {
      
      # ------------------------------------------------------
      # Store generated intervals
      # ------------------------------------------------------
      
      saved_intervals <- shiny::reactiveVal(
        tibble::tibble()
      )
      
      # Named vector:
      # original species name -> merged species name
      
      merge_map <- shiny::reactiveVal(
        character()
      )
      
      
      # ====================================================
      # 3. READ AND VALIDATE TREE
      # ====================================================
      
      tree <- shiny::reactive({
        
        shiny::req(input$tree_file)
        
        current_tree <- ape::read.tree(
          input$tree_file$datapath
        )
        
        shiny::validate(
          
          shiny::need(
            inherits(current_tree, "phylo"),
            "Upload one valid Newick phylogeny."
          ),
          
          shiny::need(
            ape::is.rooted(current_tree),
            "The tree must be rooted."
          ),
          
          shiny::need(
            !is.null(current_tree$edge.length),
            "The tree must contain branch lengths."
          ),
          
          shiny::need(
            !is.null(current_tree$edge.length) &&
              all(
                is.finite(current_tree$edge.length)
              ) &&
              all(current_tree$edge.length >= 0),
            "Branch lengths must be finite and nonnegative."
          ),
          
          shiny::need(
            !is.null(current_tree$edge.length) &&
              ape::is.ultrametric(
                current_tree,
                tol = 1e-4
              ),
            "The tree must be ultrametric."
          )
        )
        
        current_tree
      })
      
      
      # ====================================================
      # 4. TREE NODE AGES
      # ====================================================
      #
      # For an ultrametric tree:
      #
      # node age = tree height - root-to-node distance
      #
      # Tips have ages approximately equal to zero.
      #
      # Tree branch lengths must already be in Myr.
      # ====================================================
      
      node_ages <- shiny::reactive({
        
        current_tree <- tree()
        
        depths <- ape::node.depth.edgelength(
          current_tree
        )
        
        n_tips <- ape::Ntip(current_tree)
        
        tree_height <- max(
          depths[seq_len(n_tips)]
        )
        
        ages <- tree_height - depths
        
        # Remove tiny floating-point errors.
        
        ages[abs(ages) < 1e-10] <- 0
        
        ages
      })
      
      
      # ----------------------------------------------------
      # Parent node lookup
      # ----------------------------------------------------
      
      get_parent <- function(current_tree, node) {
        
        parent <- current_tree$edge[
          current_tree$edge[, 2] == node,
          1
        ]
        
        if (length(parent) == 0) {
          return(NA_integer_)
        }
        
        as.integer(parent[1])
      }
      
      
      # ====================================================
      # 5. EXTRACT SPECIES NAMES
      # ====================================================
      
      extract_species_name <- function(tip_labels) {
        
        cleaned <- stringr::str_replace_all(
          tip_labels,
          " ",
          "_"
        )
        
        matches <- stringr::str_match(
          cleaned,
          "^([^_]+)_(sp\\.?|[^_]+)(?:_|$)"
        )
        
        species <- paste0(
          matches[, 2],
          "_",
          ifelse(
            matches[, 3] %in% c("sp", "sp."),
            "sp.",
            matches[, 3]
          )
        )
        
        species[is.na(matches[, 1])] <- NA_character_
        
        species
      }
      
      
      tip_species <- shiny::reactive({
        
        current_tree <- tree()
        
        species_names <- extract_species_name(
          current_tree$tip.label
        )
        
        tibble::tibble(
          
          tip_index = seq_along(
            current_tree$tip.label
          ),
          
          tip_label = current_tree$tip.label,
          
          species = species_names
          
        ) |>
          dplyr::mutate(
            
            status = dplyr::case_when(
              
              is.na(species) ~ "Unrecognized",
              
              stringr::str_detect(
                species,
                "_sp\\.$"
              ) ~ "Unclassified",
              
              TRUE ~ "Recognized"
            )
          )
      })
      
      
      # ====================================================
      # 6. SPECIES MERGING
      # ====================================================
      
      # Reset merges when a new tree is uploaded.
      
      shiny::observeEvent(input$tree_file, {
        
        merge_map(character())
        
      })
      
      
      # Populate species choices.
      
      shiny::observe({
        
        species_choices <- tip_species() |>
          dplyr::filter(
            !is.na(species)
          ) |>
          dplyr::distinct(species) |>
          dplyr::arrange(species) |>
          dplyr::pull(species)
        
        shiny::updateSelectInput(
          session,
          "merge_species_1",
          choices = species_choices
        )
        
        shiny::updateSelectInput(
          session,
          "merge_species_2",
          choices = species_choices
        )
      })
      
      
      # Merge selected species.
      
      shiny::observeEvent(input$merge_species, {
        
        shiny::req(
          input$merge_species_1,
          input$merge_species_2
        )
        
        keep <- input$merge_species_1
        remove <- input$merge_species_2
        
        if (keep == remove) {
          
          shiny::showNotification(
            "Select two different species.",
            type = "error"
          )
          
          return()
        }
        
        current_map <- merge_map()
        
        # Resolve previously merged names.
        
        resolve_name <- function(name) {
          
          if (name %in% names(current_map)) {
            return(unname(current_map[name]))
          }
          
          name
        }
        
        keep <- resolve_name(keep)
        remove <- resolve_name(remove)
        
        if (keep == remove) {
          
          shiny::showNotification(
            "These species are already merged.",
            type = "warning"
          )
          
          return()
        }
        
        # Update previous merges that point to
        # the species being removed.
        
        current_map[
          current_map == remove
        ] <- keep
        
        current_map[remove] <- keep
        
        merge_map(current_map)
        
        shiny::showNotification(
          paste(
            remove,
            "merged into",
            keep
          ),
          type = "message"
        )
      })
      
      
      # Apply species merges to tip data.
      
      merged_tip_species <- shiny::reactive({
        
        tip_data <- tip_species()
        
        current_map <- merge_map()
        
        if (length(current_map) == 0) {
          return(tip_data)
        }
        
        original_species <- tip_data$species
        
        matched <- match(
          original_species,
          names(current_map)
        )
        
        has_merge <- !is.na(matched)
        
        tip_data$species[has_merge] <-
          unname(
            current_map[matched[has_merge]]
          )
        
        tip_data
      })
      
      
      # ====================================================
      # 7. SPECIES GROUPS AND MONOPHYLY
      # ====================================================
      
      species_groups <- shiny::reactive({
        
        current_tree <- tree()
        
        tip_data <- merged_tip_species()
        
        groups <- tip_data |>
          dplyr::filter(
            !is.na(species)
          ) |>
          dplyr::group_by(species) |>
          dplyr::summarise(
            
            n_tips = dplyr::n(),
            
            tip_indices = list(tip_index),
            
            all_unclassified = all(
              status == "Unclassified"
            ),
            
            .groups = "drop"
          )
        
        
        # --------------------------------------------------
        # Crown node
        # --------------------------------------------------
        
        groups$crown_node <- purrr::map_int(
          groups$tip_indices,
          
          function(indices) {
            
            if (length(indices) < 2) {
              return(NA_integer_)
            }
            
            as.integer(
              ape::getMRCA(
                current_tree,
                indices
              )
            )
          }
        )
        
        
        # --------------------------------------------------
        # Monophyly percentage
        # --------------------------------------------------
        
        groups$monophyly_percent <- purrr::pmap_dbl(
          
          list(
            groups$species,
            groups$tip_indices,
            groups$crown_node,
            groups$all_unclassified
          ),
          
          function(
    species_name,
    indices,
    crown_node,
    unclassified
          ) {
            
            if (unclassified) {
              return(NA_real_)
            }
            
            if (length(indices) == 1) {
              return(100)
            }
            
            # All tips descended from the crown node.
            
            descendant_tips <- ape::extract.clade(
              current_tree,
              crown_node
            )$tip.label
            
            descendant_data <- tip_data |>
              dplyr::filter(
                tip_label %in% descendant_tips
              )
            
            if (
              input$unclassified_handling ==
              "ignore"
            ) {
              
              descendant_data <- descendant_data |>
                dplyr::filter(
                  status != "Unclassified"
                )
            }
            
            if (nrow(descendant_data) == 0) {
              return(NA_real_)
            }
            
            100 * sum(
              descendant_data$species == species_name,
              na.rm = TRUE
            ) / nrow(descendant_data)
          }
        )
        
        
        # --------------------------------------------------
        # Species eligibility
        # --------------------------------------------------
        
        groups |>
          dplyr::mutate(
            
            status = dplyr::case_when(
              
              all_unclassified ~ "Unclassified",
              
              n_tips == 1 ~ "Singleton",
              
              monophyly_percent >=
                input$monophyly_threshold ~
                "Meets threshold",
              
              TRUE ~ "Below threshold"
            )
          )
      })
      
      
      # ====================================================
      # 8. GENERATE SPECIATION INTERVALS
      # ====================================================
      #
      # Crown age = age of species MRCA
      #
      # Stem age = age of parent of species MRCA
      #
      # Interval duration = stem age - crown age
      #
      # No time bins or discretization are used.
      # ====================================================
      
      intervals <- shiny::reactive({
        
        current_tree <- tree()
        
        ages <- node_ages()
        
        eligible <- species_groups() |>
          dplyr::filter(
            status == "Meets threshold"
          )
        
        # Return an empty table if no species qualifies.
        
        if (nrow(eligible) == 0) {
          
          return(
            tibble::tibble(
              species = character(),
              crown_age = numeric(),
              stem_age = numeric(),
              speciation_interval = numeric(),
              n_tips = integer()
            )
          )
        }
        
        eligible |>
          dplyr::mutate(
            
            stem_node = purrr::map_int(
              crown_node,
              function(node) {
                get_parent(current_tree, node)
              }
            ),
            
            crown_age = ages[crown_node],
            
            stem_age = ages[stem_node],
            
            speciation_interval =
              stem_age - crown_age
          ) |>
          dplyr::filter(
            
            is.finite(crown_age),
            
            is.finite(stem_age),
            
            speciation_interval > 0
          ) |>
          dplyr::select(
            
            species,
            
            crown_age,
            
            stem_age,
            
            speciation_interval,
            
            n_tips
          )
      })
      
      
      # ====================================================
      # 9. ADD INTERVALS TO SAVED DATA
      # ====================================================
      
      shiny::observeEvent(input$add_tree, {
        
        shiny::req(input$tree_file)
        
        new_intervals <- tryCatch(
          
          intervals(),
          
          error = function(e) {
            
            shiny::showNotification(
              conditionMessage(e),
              type = "error",
              duration = NULL
            )
            
            NULL
          }
        )
        
        if (is.null(new_intervals)) {
          return()
        }
        
        if (nrow(new_intervals) == 0) {
          
          shiny::showNotification(
            "No qualifying intervals found.",
            type = "warning"
          )
          
          return()
        }
        
        new_intervals <- new_intervals |>
          dplyr::mutate(
            
            tree_file = input$tree_file$name,
            
            .before = 1
          )
        
        saved_intervals(
          dplyr::bind_rows(
            saved_intervals(),
            new_intervals
          )
        )
        
        shiny::showNotification(
          paste(
            nrow(new_intervals),
            "intervals added successfully."
          ),
          type = "message"
        )
      })
      
      
      # ====================================================
      # 10. OUTPUT TABLES
      # ====================================================
      
      output$tree_summary <- shiny::renderTable({
        
        current_tree <- tree()
        
        tibble::tibble(
          
          `Tree property` = c(
            "File",
            "Number of tips",
            "Number of internal nodes",
            "Rooted",
            "Ultrametric",
            "Tree height (Myr)"
          ),
          
          Value = c(
            input$tree_file$name,
            ape::Ntip(current_tree),
            ape::Nnode(current_tree),
            ape::is.rooted(current_tree),
            ape::is.ultrametric(
              current_tree,
              tol = 1e-4
            ),
            round(max(node_ages()), 4)
          )
        )
        
      }, rownames = FALSE)
      
      
      output$interval_preview <- shiny::renderTable({
        
        shiny::validate(
          shiny::need(
            nrow(saved_intervals()) > 0,
            "Upload a tree and click Add tree intervals."
          )
        )
        
        saved_intervals()
        
      }, rownames = FALSE)
      
      
      output$tip_species_preview <- shiny::renderTable({
        
        tip_species()
        
      }, rownames = FALSE)
      
      
      output$species_groups_preview <- shiny::renderTable({
        
        species_groups() |>
          dplyr::mutate(
            monophyly_percent = round(
              monophyly_percent,
              1
            )
          ) |>
          dplyr::select(
            species,
            n_tips,
            monophyly_percent,
            status
          )
        
      }, rownames = FALSE)
      
      
      # ====================================================
      # 11. TREE VISUALIZATION
      # ====================================================
      
      output$tree_plot <- shiny::renderPlot({
        
        current_tree <- tree()
        
        tip_data <- merged_tip_species()
        
        plot_tree <- current_tree
        
        plot_tree$tip.label <- ifelse(
          is.na(tip_data$species),
          tip_data$tip_label,
          tip_data$species
        )
        
        graphics::par(
          mar = c(1, 1, 1, 1)
        )
        
        plot(
          plot_tree,
          use.edge.length = FALSE,
          direction = "rightwards",
          show.tip.label = TRUE,
          cex = 0.6,
          no.margin = TRUE
        )
        
        eligible <- species_groups() |>
          dplyr::filter(
            status == "Meets threshold"
          )
        
        if (nrow(eligible) == 0) {
          return(invisible(NULL))
        }
        
        ages <- node_ages()
        
        crown_nodes <- unique(
          eligible$crown_node
        )
        
        stem_nodes <- purrr::map_int(
          crown_nodes,
          function(node) {
            get_parent(current_tree, node)
          }
        ) |>
          unique()
        
        crown_nodes <- crown_nodes[
          !is.na(crown_nodes)
        ]
        
        stem_nodes <- stem_nodes[
          !is.na(stem_nodes)
        ]
        
        
        # --------------------------------------------------
        # Crown node labels
        # --------------------------------------------------
        
        if (length(crown_nodes) > 0) {
          
          ape::nodelabels(
            
            text = paste0(
              "C\n",
              round(ages[crown_nodes], 2),
              " MY"
            ),
            
            node = crown_nodes,
            
            frame = "circle",
            
            bg = "white",
            
            cex = 0.6
          )
        }
        
        
        # --------------------------------------------------
        # Stem node labels
        # --------------------------------------------------
        
        if (length(stem_nodes) > 0) {
          
          ape::nodelabels(
            
            text = paste0(
              "S\n",
              round(ages[stem_nodes], 2),
              " MY"
            ),
            
            node = stem_nodes,
            
            frame = "rect",
            
            bg = "white",
            
            cex = 0.6
          )
        }
        
        
        graphics::legend(
          
          "topleft",
          
          legend = c(
            "C = crown node",
            "S = stem node"
          ),
          
          bty = "n",
          
          cex = 0.8
        )
      })
      
      
      # ====================================================
      # 12. DOWNLOAD INTERVALS
      # ====================================================
      
      output$download_intervals <-
        shiny::downloadHandler(
          
          filename = function() {
            "combined_tree_intervals.csv"
          },
          
          content = function(file) {
            
            shiny::req(
              nrow(saved_intervals()) > 0
            )
            
            readr::write_csv(
              saved_intervals(),
              file
            )
          }
        )
      
      
      # ====================================================
      # 13. RETURN INTERVALS TO ANALYZE MODULE
      # ====================================================
      
      return(saved_intervals)
      
    }
  )
}
