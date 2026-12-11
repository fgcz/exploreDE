# Server logic for Multi DE Data Selection
# Note: multiProjectInfo is defined in app.R

# Where multi-DE datasets may come from (MULTI_DATA_ROOTS) and who may read
# them (multi_access_ok()) are defined in server-initInputData.R, because the
# extra ?data= datasets are added before this module is sourced.

# The "Upload files" panel: more .h5ad files, whose contrasts join Multi DE
# (multi_add_uploads() in server-initInputData.R).
multi_upload_panel <- function(note = NULL) {
  tagList(
    note,
    helpText(
      "Add exploreDE .h5ad files built with build_explore_h5ad(): the contrasts of each join the",
      "datasets below, named <file>_<contrast>. The files must hold the same kind of data as the",
      "loaded dataset. They are read into memory for this session only; up to 1 GB per upload."
    ),
    fileInput(
      inputId = "multiUploadH5ad",
      label = NULL,
      multiple = TRUE,
      accept = c(".h5ad", "application/octet-stream"),
      placeholder = "No files selected",
      width = "85%"
    )
  )
}

# The "Add from gStore" input: .h5ad files on gStore, by path or link, loaded
# as uploads are (multi_add_links() in server-initInputData.R). Shown only
# where gStore is mounted (the server), since nothing else can resolve.
multi_link_panel <- function() {
  if (!any(dir.exists(MULTI_DATA_ROOTS))) {
    return(NULL)
  }
  tagList(
    tags$hr(),
    helpText(
      "Or add exploreDE .h5ad files on gStore, one per line: the path from the project on",
      "(p12345/o67890_exploreDE/file.h5ad), or the file's fgcz-sushi or fgcz-gstore link. You need",
      "access to the project, as for ?data= links."
    ),
    textAreaInput(
      inputId = "multiLinkH5ad",
      label = NULL,
      width = "85%",
      rows = 3,
      placeholder = "p12345/o67890_exploreDE/file.h5ad"
    ),
    actionButton(inputId = "multiLinkH5adAdd", label = "Add files from gStore", icon = icon("link"))
  )
}

output$multiDataSelectionBoxUI <- renderUI({
  .eds <- inputDataReactive()$.eds
  # Proteomics data, and an uploaded .h5ad / Parquet directory, are
  # self-contained datasets whose contrasts are auto-loaded below (section 4).
  # The SUSHI project-browser / URL-import box is meaningless for them; more
  # contrasts come from uploaded files or .h5ad files on gStore.
  if (!is.null(.eds) && (.eds$omics_class() == "proteomics" || .eds$backend_kind() != "se")) {
    return(box(
      title = "Data Selection",
      width = NULL,
      solidHeader = TRUE,
      status = "success",
      multi_upload_panel(uiOutput("multiUploadNoteUI")),
      multi_link_panel()
    ))
  }

  # Show the data selection box for genomics or when no data is loaded yet
  box(
    title = "Data Selection",
    width = NULL,
    solidHeader = TRUE,
    status = "success",
    tabBox(
      width = 12,
      tabPanel(
        title = "Browse Projects",
        icon = icon("folder-open"),
        fluidRow(
          column(
            width = 12,
            helpText(
              "Click Refresh to find available datasets from projects you have access to. Select up to 12 datasets to load."
            ),
            actionButton(
              inputId = "multiRefreshProjects",
              label = "Refresh Available Datasets",
              icon = icon("sync")
            ),
            br(),
            br(),
            uiOutput("multiAvailableDatasetsCheckboxUI"),
            br(),
            actionButton(
              inputId = "multiLoadSelected",
              label = "Load Selected Datasets",
              icon = icon("download"),
              class = "btn-success"
            )
          )
        )
      ),
      tabPanel(
        title = "Manual Import",
        icon = icon("edit"),
        fluidRow(
          column(
            width = 6,
            helpText(
              "You can upload an Excel file with two columns here. Column 1 must contain the links to the live reports, and the second column the name you'd like to give to each contrast."
            ),
            splitLayout(
              fileInput(inputId = "multiImportFile", accept = ".xlsx", width = "85%", label = NULL),
              downloadButton(outputId = "multiDlExampleFile", label = "See example import file", inline = T)
            ),
            actionButton(inputId = "multiImportButton", label = "Click to load the data"),
            br(),
            br(),
            lapply(1:12, function(i) {
              splitLayout(
                textInput(
                  inputId = paste0("multiContrastLink", i),
                  label = paste0("Contrast Link: ", i),
                  width = "100%",
                  placeholder = "https://fgcz-shiny.uzh.ch/exploreDEG/?data=..."
                ),
                textInput(
                  inputId = paste0("multiContrastName", i),
                  label = paste0("Contrast Name: ", i),
                  width = "70%",
                  placeholder = "Treated over Untreated"
                )
              )
            })
          )
        )
      ),
      tabPanel(
        title = "Upload files",
        icon = icon("upload"),
        fluidRow(
          column(
            width = 12,
            multi_upload_panel()
          )
        )
      )
    )
  )
})

# An uploaded dataset with fewer than two contrasts has nothing to compare
# until a file is added.
output$multiUploadNoteUI <- renderUI({
  .eds <- inputDataReactive()$.eds
  req(.eds)
  nCon <- length(.eds$contrasts())
  req(.eds$backend_kind() != "se", nCon < 2, length(multiDeReactive$results) < 2)
  helpText(tags$b(
    if (nCon == 0) {
      "The loaded dataset has no DE contrasts: add files to compare their contrasts."
    } else {
      paste0("The loaded dataset has one contrast (\"", .eds$contrasts()[[1]], "\"): add a file to compare it with.")
    }
  ))
})

# Files added through the "Upload files" panel.
observeEvent(input$multiUploadH5ad, {
  files <- h5ad_uploads_only(input$multiUploadH5ad)
  req(nrow(files) > 0)
  waiter <- Waiter$new(
    id = "multiDataSelectionBoxUI",
    html = spin_fading_circles(),
    color = "#2d7a3e",
    fadeout = TRUE
  )
  waiter$show()
  currentTab <- isolate(input$tabs)
  tryCatch(
    {
      added <- multi_add_uploads(files)
      waiter$hide()
      if (added$contrasts > 0) {
        showNotification(
          sprintf(
            "Added %d contrast%s from %d file%s.",
            added$contrasts,
            if (added$contrasts == 1) "" else "s",
            added$files,
            if (added$files == 1) "" else "s"
          ),
          type = "message"
        )
        shinyjs::delay(100, {
          if (!is.null(currentTab)) {
            updateTabItems(session, "tabs", selected = currentTab)
          }
        })
      }
    },
    error = function(e) {
      waiter$hide()
      showNotification(paste("Error loading the files:", e$message), type = "error")
    }
  )
})

# Files added through the "Add from gStore" input: one path or link per line
# (commas also separate).
observeEvent(input$multiLinkH5adAdd, {
  links <- trimws(strsplit(input$multiLinkH5ad %||% "", "[\n,]")[[1]])
  links <- links[nzchar(links)]
  req(length(links) > 0)
  waiter <- Waiter$new(
    id = "multiDataSelectionBoxUI",
    html = spin_fading_circles(),
    color = "#2d7a3e",
    fadeout = TRUE
  )
  waiter$show()
  currentTab <- isolate(input$tabs)
  tryCatch(
    {
      added <- multi_add_links(links)
      waiter$hide()
      if (added$contrasts > 0) {
        updateTextAreaInput(session, "multiLinkH5ad", value = "")
        showNotification(
          sprintf(
            "Added %d contrast%s from %d file%s.",
            added$contrasts,
            if (added$contrasts == 1) "" else "s",
            added$files,
            if (added$files == 1) "" else "s"
          ),
          type = "message"
        )
        shinyjs::delay(100, {
          if (!is.null(currentTab)) {
            updateTabItems(session, "tabs", selected = currentTab)
          }
        })
      }
    },
    error = function(e) {
      waiter$hide()
      showNotification(paste("Error loading the files:", e$message), type = "error")
    }
  )
})

# 0. Colour Picker Logic (Ported from multiDEG)
# User requested nice + colourblind friendly with >10 colours.
# Mixing Okabe-Ito (8) with Paul Tol's Muted/Bright (4) to get 12 distinct, accessible colours.
houseCols <- c(
  "#E69F00", # Orange (OI)
  "#56B4E9", # Sky Blue (OI)
  "#009E73", # Bluish Green (OI)
  "#F0E442", # Yellow (OI)
  "#0072B2", # Blue (OI)
  "#D55E00", # Vermilion (OI)
  "#CC79A7", # Reddish Purple (OI)
  "#332288", # Indigo (Tol)
  "#88CCEE", # Cyan (Tol)
  "#44AA99", # Teal (Tol)
  "#117733", # Green (Tol)
  "#999933" # Olive (Tol)
)
houseCols <- paste0(houseCols, "FF")
# col_vector (all qualitative ColorBrewer colours) is defined in
# server-summary.R, which app.R sources into the same environment first.
colourPaletteList2 <- list(
  "House colours" = houseCols,
  "Paired" = brewer.pal(12, "Paired"),
  "Set1" = brewer.pal(9, "Set1"),
  "Set2" = brewer.pal(8, "Set2"),
  "Set3" = brewer.pal(12, "Set3"),
  "Dark2" = brewer.pal(8, "Dark2"),
  "Dealer's choice" = sample(col_vector, 20)
)

output$multiColourPaletteUI <- renderUI({
  selectizeInput(
    inputId = "multiColourPalette",
    label = "Colour Palette",
    choices = names(colourPaletteList2),
    selected = names(colourPaletteList2)[1],
    multiple = TRUE,
    options = list(plugins = list("remove_button", "drag_drop"))
  )
})
outputOptions(output, "multiColourPaletteUI", suspendWhenHidden = FALSE)

observeEvent(
  {
    multiDeReactive$results
    input$multiColourPalette
  },
  {
    req(multiDeReactive$results)
    output$multiColourPickerUI <- renderUI({
      # Fallback to first palette if multiColourPalette not yet available
      selectedPalette <- input$multiColourPalette
      if (is.null(selectedPalette) || length(selectedPalette) == 0) {
        selectedPalette <- names(colourPaletteList2)[1]
      }
      labels <- multiLabels()
      lapply(seq_along(names(multiDeReactive$results)), function(i) {
        colourpicker::colourInput(
          inputId = (paste0("multiGroupColour", names(multiDeReactive$results)[[i]]) %>% gsub(" ", "_", .)),
          label = labels[[names(multiDeReactive$results)[[i]]]],
          value = rep(as.character(unlist(colourPaletteList2[selectedPalette])), times = 5)[i],
          palette = "square",
          closeOnClick = TRUE,
          returnName = TRUE
        )
      })
    })
    outputOptions(output, "multiColourPickerUI", suspendWhenHidden = FALSE)
  }
)

# 1. Browse Projects Logic - Simplified to use current project only
observeEvent(input$multiRefreshProjects, {
  # The demo, uploads and local files belong to no project, so there is
  # nothing to browse: Say so rather than doing nothing.
  if (is.null(multiProjectInfo$projectDir)) {
    showNotification(
      paste(
        "There is no project to browse: This dataset wasn't opened from a SUSHI link.",
        "Use the Manual Import tab to load result links instead."
      ),
      type = "warning",
      duration = 10
    )
    return(NULL)
  }

  projectDir <- multiProjectInfo$projectDir
  # Listing a project's folders needs the same access as loading from it.
  # Proteomics links record their project without an LDAP check.
  if (!multi_access_ok(list(root = dirname(projectDir), project = basename(projectDir)))) {
    showNotification("You do not have access to this project's datasets.", type = "warning")
    return(NULL)
  }

  if (!dir.exists(projectDir)) {
    showNotification(paste("Could not find project directory:", projectDir), type = "warning")
    return(NULL)
  }

  # List all subdirectories in the project
  subdirs <- list.dirs(projectDir, full.names = TRUE, recursive = FALSE)

  # Filter for folders with DESeq2, EdgeR, or Limma in their name
  analysis_folders <- subdirs[grepl("DESeq2|EdgeR|Limma", basename(subdirs), ignore.case = TRUE)]

  # For each analysis folder, look for subfolders containing deResult.rds
  available <- lapply(analysis_folders, function(d) {
    name <- basename(d)

    # Determine analysis type from folder name
    type <- "Unknown"
    if (grepl("DESeq2", name, ignore.case = TRUE)) {
      type <- "DESeq2"
    }
    if (grepl("EdgeR", name, ignore.case = TRUE)) {
      type <- "EdgeR"
    }
    if (grepl("Limma", name, ignore.case = TRUE)) {
      type <- "Limma"
    }

    # Look for subfolders containing deResult.rds or deResult.qs2
    subfolders <- list.dirs(d, full.names = TRUE, recursive = FALSE)

    for (subfolder in subfolders) {
      has_deresult <- file.exists(file.path(subfolder, "deResult.rds"))
      has_qs2 <- file.exists(file.path(subfolder, "deResult.qs2"))

      if (has_deresult || has_qs2) {
        return(data.frame(
          Name = name,
          Path = subfolder, # Use the subfolder path where deResult is located
          Type = type,
          stringsAsFactors = FALSE
        ))
      }
    }

    return(NULL)
  }) %>%
    bind_rows()

  if (is.null(available) || nrow(available) == 0) {
    showNotification("No datasets found in current project.", type = "warning")
    multiDeReactive$available <- NULL
    return(NULL)
  }

  multiDeReactive$available <- available
  showNotification(paste("Found", nrow(available), "datasets in project", basename(projectDir)), type = "message")
})

# Render checkbox UI for available datasets
output$multiAvailableDatasetsCheckboxUI <- renderUI({
  req(multiDeReactive$available)
  req(nrow(multiDeReactive$available) > 0)

  available <- multiDeReactive$available

  # Each dataset by name and type; runs of the same name (SUSHI adds the time
  # they were started) with chips for what differs between them.
  chips <- multi_run_chips(lapply(dirname(available$Path), multi_read_run))
  choice_names <- lapply(seq_len(nrow(available)), function(i) {
    tagList(
      paste0(available$Name[[i]], " [", available$Type[[i]], "]"),
      multi_chip_tags(chips[[i]])
    )
  })

  # Pre-select the currently loaded dataset if it's in the list
  preselected <- NULL
  if (!is.null(multiProjectInfo$currentDataDir)) {
    # Normalize paths for comparison (remove trailing slashes)
    currentPath <- gsub("/$", "", multiProjectInfo$currentDataDir)
    availablePaths <- gsub("/$", "", available$Path)

    # Check if current path matches any available path
    matchIndex <- which(availablePaths == currentPath)
    if (length(matchIndex) > 0) {
      # Use the original path from available$Path (with or without trailing slash)
      preselected <- available$Path[matchIndex[1]]
    }
  }

  box(
    title = "Available Datasets",
    width = NULL,
    solidHeader = TRUE,
    status = "info",
    helpText(paste0(
      "Found ",
      nrow(available),
      " datasets. Select up to 12 to load.",
      if (any(lengths(chips) > 0)) {
        differ <- unique(unlist(lapply(chips, names)))
        differ[differ == "samples"] <- "samples (by what their names share)"
        paste0(" Runs of the same name differ in: ", paste(differ, collapse = ", "), ".")
      }
    )),
    checkboxGroupInput(
      inputId = "multiDatasetsCheckbox",
      label = NULL,
      choiceNames = choice_names,
      choiceValues = available$Path,
      selected = preselected
    )
  )
})

observeEvent(input$multiLoadSelected, {
  req(input$multiDatasetsCheckbox)
  req(length(input$multiDatasetsCheckbox) > 0)

  # Validate at least 2 datasets selected
  if (length(input$multiDatasetsCheckbox) < 2) {
    showNotification("Please select at least 2 datasets for multi-contrast analysis.", type = "warning")
    return(NULL)
  }

  # Validate selection limit
  if (length(input$multiDatasetsCheckbox) > 12) {
    showNotification("Please select 12 or fewer datasets.", type = "warning")
    return(NULL)
  }

  # Show waiter on the data selection box only
  waiter <- Waiter$new(
    id = "multiDataSelectionBoxUI",
    html = spin_fading_circles(),
    color = "#2d7a3e",
    fadeout = TRUE
  )
  waiter$show()

  # Only paths the project browser offered: Shiny does not check checkbox
  # values against the choices, so a modified client could send any path.
  selectedPaths <- intersect(input$multiDatasetsCheckbox, multiDeReactive$available$Path)

  tryCatch(
    {
      for (i in seq_along(selectedPaths)) {
        # Update waiter message
        waiter$update(
          html = tagList(
            spin_fading_circles(),
            h4(paste("Loading dataset", i, "of", length(selectedPaths)))
          )
        )

        fullPath <- selectedPaths[i]
        # Extract name from parent directory (contains DESeq2/EdgeR/Limma and date)
        # This ensures different methods of same contrast get unique names
        name <- basename(dirname(fullPath))

        resolved <- multi_resolve_dataset(fullPath, MULTI_DATA_ROOTS)
        if (is.null(resolved)) {
          showNotification(paste("No deResult found in", fullPath), type = "error")
          next
        }
        if (!multi_access_ok(resolved)) {
          showNotification(paste("You do not have access to the project of", name), type = "error")
          next
        }
        formatted <- multi_load_de_result(resolved$path)
        if (is.null(formatted)) {
          showNotification(paste("No deResult found in", fullPath), type = "error")
          next
        }
        formatted$source <- list(kind = "link", link = resolved$link) # for saved sessions
        multi_label_main_everywhere()
        multiDeReactive$results[[name]] <- formatted
      }

      # Hide waiter on success
      waiter$hide()
      showNotification("Datasets loaded successfully!", type = "message")

      # Store current tab before menu update
      currentTab <- isolate(input$tabs)

      # Trigger menu update to show new multi-analysis tabs
      multiDeReactive$menuUpdateTrigger <- multiDeReactive$menuUpdateTrigger + 1

      # After a brief delay, restore the tab selection
      shinyjs::delay(100, {
        if (!is.null(currentTab)) {
          updateTabItems(session, "tabs", selected = currentTab)
        }
      })
    },
    error = function(e) {
      # Hide waiter on error
      waiter$hide()
      showNotification(paste("Error loading datasets:", e$message), type = "error")
    }
  )
})


# 2. Manual Import Logic (Ported from multiDEG)
observeEvent(input$multiImportFile, {
  req(input$multiImportFile)
  userTable <- openxlsx::read.xlsx(input$multiImportFile[1, "datapath"], colNames = F)
  if (isTRUE(userTable[1, 1] == "Link")) {
    userTable <- userTable[-1, ]
  }
  lapply(1:nrow(userTable), function(i) {
    updateTextInput(
      session = session,
      inputId = paste0("multiContrastLink", i),
      value = userTable[i, 1]
    )
    updateTextInput(
      session = session,
      inputId = paste0("multiContrastName", i),
      value = userTable[i, 2]
    )
  })
})

output$multiDlExampleFile <- downloadHandler(
  filename = function() {
    paste0("example.xlsx")
  },
  content = function(file) {
    eg <- data.frame(
      "Link" = c(
        "https://fgcz-shiny.uzh.ch/exploreDEG/?data=p1234/o20000_DESeq2_KO--over--WT_2023-04-25--13-42-40/KO--over--WT/",
        "https://fgcz-shiny.uzh.ch/exploreDEG/?data=p1234/o20000_DESeq2_Treated--over--Untreated_2023-04-25--13-44-40/Treated--over--Untreated/"
      ),
      "Name" = c(
        "KO over WT",
        "Treated vs Untreated"
      )
    )
    openxlsx::write.xlsx(eg, file, rowNames = FALSE)
  }
)

observeEvent(input$multiImportButton, {
  withProgress(message = "Loading manually imported data...", value = 0, {
    inputTable <- data.frame("Link" = character(length = 12L), "Name" = character(length = 12L))
    for (i in 1:12) {
      inputTable[i, 1] <- input[[paste0("multiContrastLink", i)]]
      inputTable[i, 2] <- input[[paste0("multiContrastName", i)]]
    }
    inputTable <- inputTable[nzchar(inputTable$Link), , drop = FALSE]

    if (nrow(inputTable) == 0) {
      return(NULL)
    }

    # Loop through and load
    for (i in 1:nrow(inputTable)) {
      incProgress(1 / nrow(inputTable), detail = paste("Loading", inputTable[i, "Name"]))

      link <- inputTable[i, "Link"]
      name <- inputTable[i, "Name"]

      # Link -> result directory under a data root (strips spaces and an
      # exploreDE URL down to its ?data= path; refuses "..").
      resolved <- multi_resolve_dataset(link, MULTI_DATA_ROOTS)
      if (is.null(resolved)) {
        showNotification(paste("Could not find data for:", name), type = "warning")
        next
      }
      if (!multi_access_ok(resolved)) {
        showNotification(paste("You do not have access to the project of", name), type = "error")
        next
      }
      # An exploreDE .h5ad on gStore: All its contrasts, loaded as an upload
      # is, named <name>_<contrast>.
      if (identical(resolved$kind, "h5ad")) {
        multi_add_links(link, labels = name)
        next
      }
      formatted <- multi_load_de_result(resolved$path)
      if (is.null(formatted)) {
        showNotification(paste("Could not find data for:", name), type = "warning")
        next
      }
      formatted$source <- list(kind = "link", link = resolved$link) # for saved sessions
      multi_label_main_everywhere()
      multiDeReactive$results[[name]] <- formatted
    }
  })

  # Trigger menu update to show new multi-analysis tabs
  currentTab <- isolate(input$tabs)
  multiDeReactive$menuUpdateTrigger <- multiDeReactive$menuUpdateTrigger + 1

  # After a brief delay, restore the tab selection
  shinyjs::delay(100, {
    if (!is.null(currentTab)) {
      updateTabItems(session, "tabs", selected = currentTab)
    }
  })
})

# 3. Selected Datasets Management
# Every record is keyed by its name ("<file>_<contrast>"): input ids, column
# names, and saved sessions use it. The tabs show its label instead (file,
# pair of groups, method; R/utils_multi_de.R), which "Update Names" edits.
multiRecordTable <- reactive({
  multi_record_table(multiDeReactive$results, multi_main_label())
})
multiLabels <- reactive({
  tab <- multiRecordTable()
  stats::setNames(tab$label, tab$key)
})
# The labels of `keys` (unnamed), for plots; a key without a record stays as it is.
multiLabel <- function(keys) {
  keys <- as.character(keys)
  lab <- unname(multiLabels()[keys])
  ifelse(is.na(lab), keys, lab)
}

# The pool: Every record loaded, so contrasts taken out (by the picker or
# "Remove Selected") can be chosen again. Records keep their edits there.
observeEvent(multiDeReactive$results, {
  results <- multiDeReactive$results
  pool <- isolate(multiDeReactive$pool)
  pool[names(results)] <- results
  multiDeReactive$pool <- pool
})

# Choose contrasts by file, pair of groups, and method, from the pool. Offered
# when the pool holds more than one of any of them.
output$multiPickerUI <- renderUI({
  pool <- multiDeReactive$pool
  req(length(pool) > 1)
  tab <- multi_record_table(pool, multi_main_label())
  pick <- function(id, label, values, placeholder) {
    values <- sort(unique(values))
    if (length(values) < 2) {
      return(NULL)
    }
    selectizeInput(
      inputId = id,
      label = label,
      choices = values,
      selected = isolate(input[[id]]),
      multiple = TRUE,
      options = list(placeholder = placeholder, plugins = list("remove_button"))
    )
  }
  pickers <- list(
    pick("multiPickFile", "File", stats::na.omit(tab$file), "Every file"),
    pick("multiPickPair", "Contrast", tab$pair, "Every contrast"),
    pick("multiPickMethod", "Method", ifelse(is.na(tab$method), "(none)", tab$method), "Every method")
  )
  req(any(!vapply(pickers, is.null, logical(1))))
  tagList(
    h5(tags$b("Choose contrasts to compare")),
    helpText(sprintf(
      "%d contrasts loaded, %d compared. Leave a box empty for all.",
      length(pool),
      length(multiDeReactive$results)
    )),
    Filter(Negate(is.null), pickers),
    actionButton("multiPickApply", "Compare these", icon = icon("filter"), class = "btn-info"),
    hr()
  )
})

observeEvent(input$multiPickApply, {
  chosen <- multi_choose_records(
    multiDeReactive$pool,
    multiDeReactive$results,
    files = input$multiPickFile,
    pairs = input$multiPickPair,
    methods = input$multiPickMethod,
    main_file = multi_main_label()
  )
  if (!length(chosen)) {
    showNotification("No loaded contrast matches this choice.", type = "warning")
    return()
  }
  # Multi DE holds contrasts before and after, so the sidebar stays as it is
  # (rebuilding it hides this tab for a moment, and DT then keeps the old rows).
  multiDeReactive$results <- chosen
  showNotification(sprintf("Comparing %d contrasts.", length(chosen)), type = "message")
})

# Rendered in the browser (server = FALSE): A few dozen rows at most, and the
# server-side table kept showing the rows from before "Compare these".
output$multiSelectedDatasetsTable <- DT::renderDataTable(server = FALSE, {
  req(length(multiDeReactive$results) > 0)
  rt <- multiRecordTable()
  tab <- data.frame(Name = rt$label, stringsAsFactors = FALSE)
  # File, contrast, and method, so long names need not be read: Shown when
  # any record has them.
  if (any(!is.na(rt$file))) {
    tab$File <- rt$file
  }
  if (any(rt$pair != rt$key)) {
    tab$Contrast <- rt$pair
  }
  if (any(!is.na(rt$method))) {
    tab$Method <- rt$method
  }
  # What tells same-name SUSHI runs apart, and the user's tags
  if (any(!is.na(rt$chips))) {
    tab$Run <- ifelse(is.na(rt$chips), "", rt$chips)
  }
  if (any(!is.na(rt$tag))) {
    tab$Tag <- ifelse(is.na(rt$tag), "", rt$tag)
  }
  types <- vapply(multiDeReactive$results, function(x) x$dataType %||% NA_character_, character(1))
  if (length(unique(types)) > 1) {
    tab$Type <- types
  }
  DT::datatable(
    tab,
    rownames = FALSE,
    selection = "multiple",
    editable = FALSE, # Disable inline editing - use text inputs below instead
    filter = "top",
    # Draw at once: "Update Names" redraws the sidebar menu, which hides this
    # tab for a moment; a lazily drawn table waited for a resize that never
    # came and kept showing the old names.
    lazyRender = FALSE,
    # Every dataset, searchable and sortable; no pager.
    options = list(dom = "ft", paging = FALSE, scrollX = TRUE)
  )
})

# Render rename text inputs dynamically
observeEvent(
  multiDeReactive$results,
  {
    req(multiDeReactive$results)
    req(length(multiDeReactive$results) > 0)

    output$multiRenameInputsUI <- renderUI({
      rt <- multiRecordTable()
      tagList(
        h5("Edit Dataset Names and Tags:"),
        helpText(
          "A tag follows the name everywhere, e.g. the comment the dataset has in SUSHI. It replaces
          the chips that tell runs of the same name apart."
        ),
        lapply(seq_len(nrow(rt)), function(i) {
          splitLayout(
            cellWidths = c("65%", "35%"),
            textInput(
              inputId = paste0("multiRename_", i),
              label = paste0("Dataset ", i, ":"),
              value = rt$name[[i]],
              placeholder = "Enter dataset name...",
              width = "100%"
            ),
            textInput(
              inputId = paste0("multiTag_", i),
              label = "Tag:",
              value = if (is.na(rt$tag[[i]])) "" else rt$tag[[i]],
              placeholder = if (is.na(rt$chips[[i]])) "Optional" else rt$chips[[i]],
              width = "100%"
            )
          )
        })
      )
    })
  },
  ignoreNULL = TRUE,
  ignoreInit = FALSE
)

# Handle "Update Names" button click
observeEvent(input$multiUpdateNames, {
  req(multiDeReactive$results)
  req(length(multiDeReactive$results) > 0)

  # Store current tab before making changes
  currentTab <- isolate(input$tabs)

  # Collect all new names from the text inputs. They are labels: The records'
  # keys (input ids, saved sessions) stay as they are.
  newNames <- character(length(multiDeReactive$results))
  hasChanges <- FALSE
  rt <- isolate(multiRecordTable())
  labels <- stats::setNames(rt$name, rt$key)
  newTags <- vapply(
    seq_along(multiDeReactive$results),
    function(i) trimws(input[[paste0("multiTag_", i)]] %||% ""),
    ""
  )
  oldTags <- ifelse(is.na(rt$tag), "", rt$tag)
  hasChanges <- any(newTags != oldTags)

  for (i in seq_along(names(multiDeReactive$results))) {
    oldName <- labels[[names(multiDeReactive$results)[i]]]
    inputId <- paste0("multiRename_", i)
    newName <- trimws(input[[inputId]])

    # Validate the new name
    if (is.null(newName) || newName == "") {
      showNotification("Dataset names cannot be empty!", type = "warning")
      return()
    }

    newNames[i] <- newName

    if (newName != oldName) {
      hasChanges <- TRUE
    }
  }

  # Check for duplicate names (a tag can tell two apart)
  if (any(duplicated(paste(newNames, newTags)))) {
    showNotification("Dataset names must be unique!", type = "warning")
    return()
  }

  # If no changes, just notify and return
  if (!hasChanges) {
    showNotification("No changes to apply.", type = "message")
    return()
  }

  # A changed name becomes the record's label; the plots are redrawn with it.
  temp_results <- multiDeReactive$results
  for (i in seq_along(temp_results)) {
    if (newNames[i] != labels[[names(temp_results)[i]]]) {
      temp_results[[i]]$label <- newNames[i]
    }
    temp_results[[i]]$tag <- if (nzchar(newTags[i])) newTags[i]
  }

  # Update reactive values
  multiDeReactive$results <- temp_results
  multiDeReactive$menuUpdateTrigger <- multiDeReactive$menuUpdateTrigger + 1

  showNotification("Dataset names updated successfully!", type = "message")

  # Restore the current tab after a brief delay
  shinyjs::delay(100, {
    if (!is.null(currentTab)) {
      updateTabItems(session, "tabs", selected = currentTab)
    }
  })
})

observeEvent(input$multiRemoveSelected, {
  req(input$multiSelectedDatasetsTable_rows_selected)
  selected_indices <- input$multiSelectedDatasetsTable_rows_selected
  names_to_remove <- names(multiDeReactive$results)[selected_indices]

  # Create a temporary copy to modify
  temp_results <- multiDeReactive$results
  for (n in names_to_remove) {
    temp_results[[n]] <- NULL
  }
  # Assign back
  multiDeReactive$results <- temp_results

  showNotification(
    if (length(multiDeReactive$pool) > length(temp_results)) {
      "Selected datasets removed. Choose them again above to bring them back."
    } else {
      "Selected datasets removed."
    },
    type = "message"
  )
})

observeEvent(input$multiClearAll, {
  multiDeReactive$results <- list()
  multiDeReactive$pool <- list()
})

# 3b. Contrast Order Bucket (drag-and-drop reordering)
observeEvent(
  multiDeReactive$results,
  {
    output$multiContrastOrderBucket <- renderUI({
      req(multiDeReactive$results)
      req(length(multiDeReactive$results) > 0)
      # Shows the labels, returns the keys (data-rank-id).
      sortable::rank_list(
        text = "Drag to reorder contrasts:",
        labels = as.list(multiLabels()[names(multiDeReactive$results)]),
        input_id = "multiContrastOrder",
        options = sortable::sortable_options(multiDrag = TRUE)
      )
    })
  },
  ignoreNULL = TRUE,
  ignoreInit = FALSE
)

observeEvent(input$multiApplyOrder, {
  req(multiDeReactive$results)
  req(input$multiContrastOrder)
  newOrder <- input$multiContrastOrder
  req(length(newOrder) == length(multiDeReactive$results))
  req(all(newOrder %in% names(multiDeReactive$results)))

  # Store current tab before making changes
  currentTab <- isolate(input$tabs)

  multiDeReactive$results <- multiDeReactive$results[newOrder]
  multiDeReactive$menuUpdateTrigger <- multiDeReactive$menuUpdateTrigger + 1

  showNotification("Contrast order updated.", type = "message")

  shinyjs::delay(100, {
    if (!is.null(currentTab)) {
      updateTabItems(session, "tabs", selected = currentTab)
    }
  })
})

# TRUE when at least one loaded contrast carries a usable raw p-value. FDR-only
# producers (SAINTexpress: pValue all NA, fdr = BFDR) fall back to FDR in the
# multi Tile / Upset tabs, mirroring eds$has_pvalue() in the single-contrast tabs.
multiHasPvalue <- reactive({
  any(vapply(multiDeReactive$results, multi_record_has_pvalue, logical(1)))
})
# The keys of the loaded contrasts without raw p-values. With "Raw" chosen,
# these are judged on their FDR (multi_raw_or_fdr()).
multiNoPvalue <- reactive({
  res <- multiDeReactive$results
  names(res)[!vapply(res, multi_record_has_pvalue, logical(1))]
})
# Says which contrasts "Raw" judges on their FDR, under the Tile and Upset inputs.
multiNoPvalueNote <- function(p_type) {
  missing <- multiNoPvalue()
  if (!identical(p_type, "Raw") || !length(missing) || !isTRUE(multiHasPvalue())) {
    return(NULL)
  }
  helpText(paste0(
    "No raw p-values (e.g. SAINTexpress), so judged on FDR: ",
    paste(multiLabel(missing), collapse = ", "),
    "."
  ))
}
output$pTypeTileNote <- renderUI(multiNoPvalueNote(input$pTypeTile))
output$pTypeUpsetNote <- renderUI(multiNoPvalueNote(input$pTypeUpset))

# "all", "some", or "none" of the loaded contrasts have raw p-values. With only
# some (e.g. SAINTexpress next to limma), the Tile plot defaults to FDR, so
# every contrast is judged alike.
multiPvalueCoverage <- reactive({
  if (!isTRUE(multiHasPvalue())) {
    "none"
  } else if (length(multiNoPvalue())) {
    "some"
  } else {
    "all"
  }
})

observeEvent(multiPvalueCoverage(), {
  req(length(multiDeReactive$results) > 0)
  if (multiHasPvalue()) {
    tile_default <- if (multiPvalueCoverage() == "some") "FDR" else isolate(input$pTypeTile) %||% "Raw"
    updateSelectInput(session, "pTypeTile", choices = c("FDR", "Raw"), selected = tile_default)
    updateRadioButtons(
      session,
      "pTypeUpset",
      choices = c("FDR", "Raw"),
      selected = isolate(input$pTypeUpset) %||% "FDR",
      inline = TRUE
    )
  } else {
    updateSelectInput(session, "pTypeTile", choices = c("FDR"), selected = "FDR")
    updateRadioButtons(session, "pTypeUpset", choices = c("FDR"), selected = "FDR", inline = TRUE)
  }
})

# 4. Auto-load the loaded dataset's contrasts (once)
# A proteomics dataset, and an uploaded genomics .h5ad / Parquet directory,
# carry all their contrasts, so fan the dataset out into one Multi-DE record
# per contrast; the Selected Datasets list offers exactly those. A SUSHI
# genomics result (an SE from a ?data= link) holds one contrast; others are
# added through Browse Projects / Manual Import. Genomics needs >= 2 contrasts
# to compare. One-shot: never clobber the user's edits of the list.
observeEvent(inputDataReactive(), {
  eds <- inputDataReactive()$.eds
  req(eds)
  req(length(multiDeReactive$results) == 0)
  proteomics <- eds$omics_class() == "proteomics"
  req(
    proteomics ||
      (eds$omics_class() == "genomics" && eds$backend_kind() != "se" && length(eds$contrasts()) >= 2)
  )

  records <- multi_records_from_dataset(eds)
  multi_notify_failed(records, "the loaded dataset")
  multiDeReactive$results <- records

  if (length(multiDeReactive$results) > 0) {
    # Reveal the multi-analysis tabs, preserving the current tab selection.
    # The sidebar reads hasMultiData() under isolate(), so without this bump
    # it stays on "Data Selection" only.
    currentTab <- isolate(input$tabs)
    multiDeReactive$menuUpdateTrigger <- multiDeReactive$menuUpdateTrigger + 1
    shinyjs::delay(100, {
      if (!is.null(currentTab)) updateTabItems(session, "tabs", selected = currentTab)
    })
  }
})
