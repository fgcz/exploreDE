# Proxy Data Reactive for Single-Dataset Emulation
multiBoxplotDataReactive <- reactive({
  req(multiDeReactive$results)
  req(length(multiDeReactive$results) >= 1)
  # Return the first result as the primary dataset source
  # This tricks the boxplot logic into thinking it has a standard single input
  multiDeReactive$results[[1]]
})


# Update a bunch of input options ----
output$multiBoxplotStatic <- renderPlot({
  NULL
})

observe({
  req(multiBoxplotDataReactive())
  d <- multiBoxplotDataReactive()

  updateSelectInput(
    session = session,
    inputId = "multiBoxplotCounts",
    choices = names(d$countList),
    selected = switch(
      d$dataType,
      "RNASeq" = "Normalised + Log2",
      "CountQC" = "Normalised + Log2",
      "CrisprCountQC" = "Normalised + Log2",
      "proteomics" = "intensities",
      "metabolomics" = "intensities",
      "Normalised + Log2" # Fallback
    )
  )

  updateSelectizeInput(
    session = session,
    inputId = "multiBoxplotGenes",
    choices = d$genes,
    selected = "",
    server = TRUE
  )

  updateSelectInput(
    session = session,
    inputId = "multiBoxplotFactor1",
    choices = d$factors,
    selected = d$groupingName
  )
  updateSelectInput(
    session = session,
    inputId = "multiBoxplotFactor2",
    choices = c("None", "Feature", d$factors),
    selected = "None"
  )

  # Batch + design dropdowns: the rule of batch_design_defaults()
  # (R/utils_explore_dataset.R), applied to the legacy multi-DE record.
  .twoFactor <- !is.null(d$param$grouping2Name) &&
    nzchar(d$param$grouping2Name) &&
    !is.null(d$factors) &&
    d$param$grouping2Name %in% d$factors
  # Proteomics grouping: SUSHI "G_" if present, else the dataset's grouping.
  .protGroup <- if ("G_" %in% d$factors) "G_" else d$groupingName
  .deDesignCol <- switch(
    d$dataType,
    "RNASeq" = d$groupingName,
    "proteomics" = .protGroup,
    "metabolomics" = d$groupingName,
    NA_character_
  )

  batchChoices <- c("None", d$factors)
  batchDefault <- if (.twoFactor) d$param$grouping2Name else "None"
  updateSelectInput(
    session = session,
    inputId = "multiBoxplotBatch",
    choices = batchChoices,
    selected = batchDefault
  )

  designChoices <- if (d$dataType %in% c("RNASeq", "proteomics", "metabolomics") && .twoFactor) {
    c("None", .deDesignCol)
  } else {
    c("None", d$factors)
  }
  designDefault <- switch(
    d$dataType,
    "RNASeq" = d$groupingName,
    "proteomics" = .protGroup,
    "metabolomics" = d$groupingName,
    "None"
  )
  updateSelectInput(
    session = session,
    inputId = "multiBoxplotDesign",
    choices = designChoices,
    selected = designDefault
  )
})

observeEvent(
  {
    input$multiBoxplotFactor1
  },
  {
    output$multiBoxplotBucket <- renderUI({
      req(multiBoxplotDataReactive())
      d <- multiBoxplotDataReactive()
      req(input$multiBoxplotFactor1 %in% colnames(d$dataset))

      bucket_list(
        header = "Drag and drop groups in order to be plotted (Ctrl/Cmd to select multiple)",
        group_name = "multi_gemini_bucket_list_group",
        orientation = "horizontal",
        add_rank_list(
          text = "Include these groups",
          labels = as.list(unique(levels(as.factor(d$dataset[[input$multiBoxplotFactor1]])))),
          input_id = "multiBoxKeepBucket",
          options = sortable::sortable_options(multiDrag = TRUE)
        ),
        add_rank_list(
          text = "Exclude these groups",
          labels = NULL,
          input_id = "multiBoxExcludeBucket",
          options = sortable::sortable_options(multiDrag = TRUE)
        )
      )
    })
    outputOptions(output, "multiBoxplotBucket", suspendWhenHidden = FALSE)
  }
)

# Extract the appropriate data ----
# Using proxy, mostly for "design" text or simple access
observe({
  req(multiBoxplotDataReactive())
  d <- multiBoxplotDataReactive()
  output$multiBoxplotInfo <- renderText({
    # Just show info about number of contrasts loaded
    paste("Plots based on", length(multiDeReactive$results), "loaded contrasts.")
  })
})
# Note: Legacy seqAnnoReactive block removed as we handle multi-seqAnno differently.

# ---- Detection limit (prolfqua lm_impute; R/detection_limit.R) ----
# Offered when the plotted dataset (the first Multi DE record, whose counts are
# drawn) has imputed estimates. The LOD is on its intensities, so it is drawn
# only on those, without Z-scores or batch correction.
multiBoxplotLOD <- reactive({
  d <- multiBoxplotDataReactive()
  if (is.null(d) || !identical(d$dataType, "proteomics")) {
    return(NA_real_)
  }
  d$detectionLimit %||% NA_real_
})
output$multiBoxplotShowLODUI <- renderUI({
  req(!is.na(multiBoxplotLOD()))
  tagList(
    tagAppendAttributes(
      checkboxInput(
        inputId = "multiBoxplotShowLOD",
        label = "Show detection limit",
        value = restore_default("multiBoxplotShowLOD", FALSE)
      ),
      title = lod_tooltip(multiBoxplotLOD(), multiBoxplotDataReactive()$detectionLimitSource)
    ),
    uiOutput("multiBoxplotLODNote")
  )
})
outputOptions(output, "multiBoxplotShowLODUI", suspendWhenHidden = FALSE)
output$multiBoxplotLODNote <- renderUI({
  req(isTRUE(input$multiBoxplotShowLOD))
  if (!lod_applicable(input$multiBoxplotCounts, "intensities", input$multiBoxplotZScore, input$multiBoxplotBatch)) {
    return(helpText(
      "The detection limit is on the intensities scale: Plot that, without Z-scores or batch correction, to see it."
    ))
  }
  NULL
})
outputOptions(output, "multiBoxplotLODNote", suspendWhenHidden = FALSE)

# The main part of the gene bucket lives here ----
multiGenesReactive <- reactiveValues(genes = NULL)

# "Search by" radio (proteomics): swap the selectize choices, clear the picks
observeEvent(input$fb_search_by_multiBoxplot, ignoreInit = TRUE, {
  d <- multiBoxplotDataReactive()
  req(d)
  updateSelectizeInput(
    session,
    "multiBoxplotGenes",
    choices = search_mode_choices(input$fb_search_by_multiBoxplot, d$genes),
    selected = NULL,
    server = TRUE
  )
  updateTextAreaInput(session, "multiBoxplotGenesText", value = "")
  multiGenesReactive$genes <- NULL
})

observeEvent(
  {
    input$multiBoxplotGenes
    input$multiBoxplotGenesText
  },
  ignoreNULL = FALSE,
  ignoreInit = TRUE,
  {
    d <- multiBoxplotDataReactive()
    req(d)

    # Get all the genes that have been selected from the drop-downs
    genesList1 <- if (!is.null(input$multiBoxplotGenes)) input$multiBoxplotGenes else character(0)

    # Get all the genes that have been typed into the textbox
    genesList2 <- if (!is.null(input$multiBoxplotGenesText)) {
      strsplit(input$multiBoxplotGenesText, "\\ +|\\/+|\\,+|\n+|\r+|\n\r+|\t+")[[1]]
    } else {
      character(0)
    }

    genesUnlist <- unique(c(genesList1, genesList2))
    genesUnlist <- genesUnlist[genesUnlist != ""]
    # Proteomics: map gene symbols / protein IDs back to feature_ids
    genesUnlist <- fb_resolve(genesUnlist, input$fb_search_by_multiBoxplot %||% "feature_id")
    # Verify against first contrast genes
    genesUnlist <- genesUnlist[genesUnlist %in% d$genes]

    multiGenesReactive$genes <- genesUnlist
  }
)

observeEvent(
  input$resetGeneBucketMultiBoxplot,
  {
    multiGenesReactive$genes <- NULL
    updateSelectizeInput(session, inputId = "multiBoxplotGenes", selected = NULL)
    updateTextAreaInput(session, inputId = "multiBoxplotGenesText", value = NULL)
    output$multiBoxplotStatic <- NULL
  },
  ignoreNULL = T,
  ignoreInit = T
)


observeEvent(
  {
    multiGenesReactive$genes
  },
  {
    output$multiBoxplotGeneBucket1 <- renderUI({
      bucket_list(
        header = "Drag and drop features in order to be plotted (Ctrl/Cmd to select multiple)",
        group_name = "multi_gemini_feature_bucket_group",
        orientation = "horizontal",
        add_rank_list(
          text = "Include these features in this order",
          labels = multiGenesReactive$genes,
          input_id = "multiBoxFeatureKeepBucket",
          options = sortable::sortable_options(multiDrag = TRUE)
        ),
        add_rank_list(
          text = "Exclude these features",
          labels = NULL,
          input_id = "multiBoxFeatureExcludeBucket",
          options = sortable::sortable_options(multiDrag = TRUE)
        )
      )
    })
    outputOptions(output, "multiBoxplotGeneBucket1", suspendWhenHidden = FALSE)
  }
)


# Define catalyst colour palette (from exploreDE) ----

# Create colour pickers for each group ----

# Generate a reactive list of the count data to be plotted ----
debouncedMultiBoxplotFactor1 <- reactive({
  input$multiBoxFeatureKeepBucket
}) %>%
  debounce(200)

multiBoxplotCountsReactive <- eventReactive(
  {
    debouncedMultiBoxplotFactor1()
    bananaMode() # rebuild significance markers when banana mode toggles
    input$multiBoxplotFactor1
    input$multiBoxKeepBucket
    input$multiBoxplotFactor2
    input$multiBoxplotBatch
    input$multiBoxplotDesign
    input$multiBoxplotCounts
    input$multiBoxplotCountsLog
    input$multiBoxplotZScore
    input$multiBoxplotYScaleFree
  },
  ignoreNULL = FALSE,
  ignoreInit = TRUE,
  {
    req(length(debouncedMultiBoxplotFactor1()) >= 1)
    req(!is.null(input$multiBoxplotFactor1))

    # DATA HYGIENE CHECKING
    validate(
      need(length(debouncedMultiBoxplotFactor1()) >= 1, "No genes selected. Please select genes to plot."),
      need(
        input$multiBoxplotFactor1 %in% colnames(multiBoxplotDataReactive()$dataset),
        "Selected grouping factor is not present in the dataset."
      )
    )

    d <- multiBoxplotDataReactive() # Proxy
    req(input$multiBoxKeepBucket[[1]] %in% d$dataset[[input$multiBoxplotFactor1]])

    genesToPlot <- debouncedMultiBoxplotFactor1()
    if (length(genesToPlot) > 50) {
      genesToPlot <- genesToPlot[1:50]
    }

    datasetBoxplot <- d$dataset
    # STRICT Order
    datasetBoxplot$Name <- factor(datasetBoxplot$Name, levels = datasetBoxplot$Name)

    # Get the count data
    countsBoxplot <- d$countList[[input$multiBoxplotCounts]]

    # Log2, batch correction, then Z-scores
    countsBoxplot <- prepare_expression(
      countsBoxplot,
      datasetBoxplot,
      is_log2 = d$countLog2[[input$multiBoxplotCounts]],
      take_log2 = input$multiBoxplotCountsLog,
      batch = input$multiBoxplotBatch,
      design = input$multiBoxplotDesign
    )$counts
    if (input$multiBoxplotZScore) {
      countsBoxplot <- t(scale(t(countsBoxplot)))
    }
    if (d$dataType == "proteomics") {
      rownames(countsBoxplot) <- gsub("\\~.*", "", rownames(countsBoxplot))
    }

    countsBoxplot <- as.data.frame(t(countsBoxplot))
    countsBoxplot$Name <- rownames(countsBoxplot)
    countsBoxplot <- countsBoxplot %>% dplyr::select(all_of(c("Name", genesToPlot))) # strictly select only needed

    countsBoxplot <- left_join(countsBoxplot, datasetBoxplot[, c("Name", d$factors)], by = "Name")
    countsBoxplot <- countsBoxplot[countsBoxplot[[input$multiBoxplotFactor1]] %in% input$multiBoxKeepBucket, ]

    # Set factor levels strictly per bucket list
    countsBoxplot[[input$multiBoxplotFactor1]] <- factor(
      countsBoxplot[[input$multiBoxplotFactor1]],
      input$multiBoxKeepBucket
    )
    countsBoxplot[["Name"]] <- factor(countsBoxplot[["Name"]], levels = countsBoxplot[["Name"]])

    countsBoxplotMelt <- as.data.frame(tidyr::pivot_longer(
      countsBoxplot,
      cols = !dplyr::all_of(c("Name", d$factors)),
      names_to = "Feature",
      values_to = "Counts",
      cols_vary = "slowest"
    ))
    countsBoxplotMelt$Feature <- as.factor(x = countsBoxplotMelt$Feature)

    # Strictly force feature order
    countsBoxplotMelt$Feature <- factor(countsBoxplotMelt$Feature, genesToPlot)

    if (!input$multiBoxplotFactor2 == "None" & !input$multiBoxplotFactor2 == "Feature") {
      shapes <- c(rep(c(15, 16, 17, 18, 8), times = 10))[
        1:nlevels(as.factor(countsBoxplot[[input$multiBoxplotFactor2]]))
      ]
      names(shapes) <- levels(as.factor(countsBoxplot[[input$multiBoxplotFactor2]]))
      countsBoxplotMelt$shapes <- shapes[match(
        as.character(countsBoxplotMelt[[input$multiBoxplotFactor2]]),
        names(shapes)
      )]
    }

    # NEW MULTI-CONTRAST P-VALUE LOGIC
    # Replaces single-contrast logic from boxplot.R
    pvalueDF <- list()

    # Resolve a parsed contrast group label to an actual plotted factor level.
    # Contrast names sometimes use a shorthand that differs from the factor
    # level (e.g. a contrast named "KO-inf--over--WT-inf" over a `condition`
    # factor whose level is "cKO-inf"). Exact match wins; otherwise fall back to
    # a level the label is a prefix/suffix of (either direction) ONLY when that
    # is unambiguous — so a well-labelled contrast is untouched and an ambiguous
    # one is skipped rather than mis-bracketed.
    .resolveLevel <- function(g, levels) {
      if (g %in% levels) {
        return(g)
      }
      hit <- unique(levels[endsWith(levels, g) | startsWith(levels, g) | endsWith(g, levels) | startsWith(g, levels)])
      if (length(hit) == 1L) hit else NA_character_
    }

    for (nm in names(multiDeReactive$results)) {
      res <- multiDeReactive$results[[nm]]
      if (!is.null(res$seqAnno)) {
        # Find comparison groups
        group1 <- NULL
        group2 <- NULL

        # Helper to parse param$comparison or design string
        designStr <- if (!is.null(res$param$comparison)) {
          res$param$comparison
        } else if (!is.null(res$design)) {
          res$design
        } else {
          ""
        }

        # The groups as the dataset states them (legacy_multi_contrast_from_eds),
        # not split from a name that can be free text ("WT_vs_KO_SAINT").
        if (length(res$designLevels) == 2L) {
          group1 <- res$designLevels[[1]]
          group2 <- res$designLevels[[2]]
        } else if (grepl("--over--", designStr)) {
          parts <- strsplit(designStr, "--over--")[[1]]
          group1 <- parts[1]
          group2 <- parts[2]
        } else if (grepl("_vs_", designStr)) {
          parts <- strsplit(designStr, "_vs_")[[1]]
          group1 <- parts[1]
          group2 <- parts[2]
        } else if (grepl(" vs ", designStr)) {
          parts <- strsplit(designStr, " vs ")[[1]]
          group1 <- parts[1]
          group2 <- parts[2]
        }

        # If we successfully parsed groups, and genes match
        if (!is.null(group1) && !is.null(group2)) {
          # Filtering Step: only show P-values if BOTH contrast groups
          # map to a level in the currently plotted factor. Resolve the
          # parsed labels to real levels first (handles shorthand names);
          # an unresolved / off-plot group skips this contrast's bracket.
          currentFactorLevels <- unique(as.character(datasetBoxplot[[input$multiBoxplotFactor1]]))
          group1 <- .resolveLevel(group1, currentFactorLevels)
          group2 <- .resolveLevel(group2, currentFactorLevels)
          if (is.na(group1) || is.na(group2)) {
            next
          }

          sa <- res$seqAnno
          # Ensure unique Gene ID matching if possible, or use gene_name
          # Assuming feature level gene_name
          matched <- sa[sa$feature_id %in% genesToPlot, ]

          if (nrow(matched) > 0) {
            df <- data.frame(
              Feature = matched$feature_id,
              fdr = matched$fdr,
              log2Ratio = matched$log2Ratio,
              Contrast = nm,
              group1 = group1,
              group2 = group2,
              stringsAsFactors = FALSE
            )
            pvalueDF[[nm]] <- df
          }
        }
      }
    }
    pvalueDF <- do.call(rbind, pvalueDF)

    if (!is.null(pvalueDF)) {
      pvalueDF$Feature <- factor(pvalueDF$Feature, levels = genesToPlot)
      pvalueDF <- rstatix::add_significance(
        pvalueDF,
        p.col = "fdr",
        output.col = "stars",
        cutpoints = c(0, significance_cutpoints, 1),
        symbols = c("****", "***", "**", "*", "ns")
      )

      # Calculate y.positions based on max counts
      # When y-axis is fixed (free_x), use global max so brackets don't clip
      maxC <- tapply(countsBoxplotMelt$Counts, countsBoxplotMelt$Feature, max, na.rm = TRUE)
      globalMaxC <- max(countsBoxplotMelt$Counts, na.rm = TRUE)

      pvalueDF$y.position <- 0
      for (i in 1:nrow(pvalueDF)) {
        ft <- as.character(pvalueDF$Feature[i])
        if (ft %in% names(maxC)) {
          pvalueDF$y.position[i] <- if (input$multiBoxplotYScaleFree) globalMaxC else maxC[ft]
        }
      }
    }

    # Barplot Summary
    countsBarplot <- data_summary(
      data = countsBoxplotMelt[!is.na(countsBoxplotMelt$Counts), ],
      varname = "Counts",
      groupnames = c(input$multiBoxplotFactor1, "Feature")
    )
    countsBarplot[[input$multiBoxplotFactor1]] <- factor(
      countsBarplot[[input$multiBoxplotFactor1]],
      levels = input$multiBoxKeepBucket
    )
    countsBarplot$Feature <- factor(countsBarplot$Feature, genesToPlot)

    return(list(
      "datasetBoxplot" = datasetBoxplot,
      "countsBoxplot" = countsBoxplot,
      "countsBoxplotMelt" = countsBoxplotMelt,
      "countsBarplot" = countsBarplot,
      "pvalueDF" = pvalueDF
    ))
  }
)

observeEvent(
  {
    multiBoxplotCountsReactive()
    bananaMode() # redraw with bananas / asterisks when banana mode toggles
    input$multiBoxplotYScaleFree
    input$textSizeMultiBoxplot
    input$multiBoxplotNCol
    input$multiBoxplotVertLines
    input$multiBoxplotGrey
    input$multiBoxplotShowP
    # ...
    input$multiBoxplotShowBox
    input$multiBoxplotShowPoint
    input$multiBoxplotShowViolin
    input$showDotsMultiBarplot
    input$multiBoxplotPointSize
    input$multiBoxplotPointAlpha
    input$multiBoxplotMeanLine
    input$multiBoxplotShowMeanBar
    input$multiBoxplotBoxAlpha
    input$multiBoxplotPointDodge
    input$multiBoxplotShowPLabelSize
    input$multiBoxplotShowPBracketSize
    input$multiBoxplotShowPTipSizeA
    input$multiBoxplotShowPTipSizeB
    input$multiBoxplotShowPJust
    input$multiBoxplotShowPDodge
    input$multiBoxplotShowPBracketShorten
    input$multiBoxplotPointBorder
    input$multiBoxplotMeanBarFront
    input$multiBoxplotShowConditions
    input$multiBoxplotConditionAngle
    input$multiBoxplotConditionFormat
    input$multiBarplotSDorSE
    input$multiBoxplotPStack
    input$multiBoxplotPStackOffset
    input$multiBoxplotFont
    input$multiBoxplotPlotBorder
    input$multiBoxplotColourP
    input$multiBoxplotShowLOD
    # Colour dependencies
    # Watch for changes in Contrast Colours (for P-values)
    lapply(names(multiDeReactive$results), function(n) {
      input[[paste0("multiGroupColour", gsub(" ", "_", n))]]
    })

    # Watch for changes in Group Colours (for Boxplot/Dots)
    # We need to access the current dataset levels to know which inputs to watch
    if (!is.null(multiBoxplotCountsReactive())) {
      d_melt <- multiBoxplotCountsReactive()$datasetBoxplot
      levels_to_watch <- unique(d_melt[[input$multiBoxplotFactor1]])
      lapply(levels_to_watch, function(lvl) {
        list(
          input[[paste0("GroupColour", input$multiBoxplotFactor1, lvl)]],
          input[[paste0("GroupLabel", input$multiBoxplotFactor1, lvl)]]
        )
      })
      if (isTRUE(!input$multiBoxplotFactor2 %in% c("None", "Feature"))) {
        lapply(unique(d_melt[[input$multiBoxplotFactor2]]), function(lvl) {
          input[[paste0("GroupLabel", input$multiBoxplotFactor2, lvl)]]
        })
      }
    }
  },
  ignoreNULL = FALSE,
  ignoreInit = FALSE,
  {
    req(!is.null(multiBoxplotCountsReactive()$countsBoxplotMelt))
    d <- multiBoxplotCountsReactive()
    datasetBoxplot <- d$datasetBoxplot
    countsBoxplot <- d$countsBoxplot
    countsBoxplotMelt <- d$countsBoxplotMelt
    countsBarplot <- d$countsBarplot
    pvalueDF <- d$pvalueDF

    genesToPlot <- levels(as.factor(countsBoxplotMelt$Feature))

    # Fetch Group Colours
    groupLevels <- levels(as.factor(countsBoxplotMelt[[input$multiBoxplotFactor1]]))
    cols <- setNames(
      lapply(groupLevels, function(lvl) {
        # Check Main App Group Colours (from Colours Tab)
        # ID format from server-summary.R: paste0("GroupColour", FactorName, LevelName)
        # We need to construct this ID using the selected factor and the current level.
        # Note: server-summary.R iterates factorLevels. We assume input$multiBoxplotFactor1 is the FactorName.
        inputId <- paste0("GroupColour", input$multiBoxplotFactor1, lvl)
        col <- input[[inputId]]

        if (is.null(col)) {
          # Fallback if input not ready
          "grey50"
        } else {
          paste0(col2hex(col), "FF")
        }
      }),
      groupLevels
    )

    cols <- unlist(cols)

    # Display labels from the Colours tab (x-axis/fill factor, and shape factor).
    # If either is rich, both are, as they share the markdown legend text.
    mbShapeFactor <- if (input$multiBoxplotFactor2 %in% c("None", "Feature")) NULL else input$multiBoxplotFactor2
    mbShapeLevels <- if (is.null(mbShapeFactor)) NULL else levels(as.factor(countsBoxplotMelt[[mbShapeFactor]]))
    mbLabels <- level_labels(input, input$multiBoxplotFactor1, groupLevels, wrap = input$multiBoxplotConditionFormat)
    mbShapeLabels <- if (is.null(mbShapeFactor)) NULL else level_labels(input, mbShapeFactor, mbShapeLevels)
    mbRich <- is_rich_labels(mbLabels) || is_rich_labels(mbShapeLabels)
    if (mbRich) {
      mbLabels <- level_labels(
        input,
        input$multiBoxplotFactor1,
        groupLevels,
        wrap = input$multiBoxplotConditionFormat,
        force_rich = TRUE
      )
      if (!is.null(mbShapeFactor)) mbShapeLabels <- level_labels(input, mbShapeFactor, mbShapeLevels, force_rich = TRUE)
    }

    facetFree <- "free"
    if (input$multiBoxplotYScaleFree) {
      facetFree <- "free_x"
    }

    # Detection limit: The points (and its layers) are drawn from the runs
    # with those not quantified placed at the LOD, so all share one layout.
    lodOn <- isTRUE(input$multiBoxplotShowLOD) &&
      !is.na(multiBoxplotLOD()) &&
      lod_applicable(input$multiBoxplotCounts, "intensities", input$multiBoxplotZScore, input$multiBoxplotBatch)
    pointsData <- if (lodOn) lod_plot_data(countsBoxplotMelt, multiBoxplotLOD()) else countsBoxplotMelt

    # Boxplot ----
    boxplot <- ggplot(data = countsBoxplotMelt, aes(x = .data[[input$multiBoxplotFactor1]], y = Counts))
    if (input$multiBoxplotShowBox & !input$multiBoxplotShowViolin) {
      boxplot <- boxplot +
        geom_boxplot(
          aes(fill = .data[[input$multiBoxplotFactor1]]),
          alpha = input$multiBoxplotBoxAlpha,
          outlier.shape = NA,
          show.legend = FALSE
        )
    }
    if (!input$multiBoxplotShowBox & input$multiBoxplotShowViolin) {
      boxplot <- boxplot +
        geom_violin(
          aes(fill = .data[[input$multiBoxplotFactor1]]),
          alpha = input$multiBoxplotBoxAlpha,
          draw_quantiles = 0.5,
          show.legend = FALSE
        )
    }
    if (input$multiBoxplotShowMeanBar & !input$multiBoxplotMeanBarFront) {
      boxplot <- boxplot +
        stat_summary(
          geom = "crossbar",
          fun = mean,
          position = position_dodge(0.9),
          colour = "black",
          linewidth = 0.4,
          width = input$multiBoxplotMeanLine,
          show.legend = FALSE
        )
    }
    if (input$multiBoxplotShowPoint) {
      if (input$multiBoxplotFactor2 == "None" | input$multiBoxplotFactor2 == "Feature") {
        boxplot <- boxplot +
          geom_beeswarm(
            data = pointsData,
            aes(fill = .data[[input$multiBoxplotFactor1]]),
            size = input$multiBoxplotPointSize,
            alpha = input$multiBoxplotPointAlpha,
            shape = 21,
            cex = input$multiBoxplotPointDodge,
            method = "swarm",
            corral = "none",
            corral.width = 0.9,
            stroke = input$multiBoxplotPointBorder
          )
      } else {
        boxplot <- boxplot +
          geom_beeswarm(
            data = pointsData,
            aes(fill = .data[[input$multiBoxplotFactor1]], shape = .data[[input$multiBoxplotFactor2]]),
            size = input$multiBoxplotPointSize,
            alpha = input$multiBoxplotPointAlpha,
            cex = input$multiBoxplotPointDodge,
            method = "swarm",
            corral = "none",
            corral.width = 0.9,
            stroke = input$multiBoxplotPointBorder
          )
        boxplot <- boxplot +
          scale_shape_manual(
            values = c(rep(c(21, 22, 23, 24, 25), times = 10))[
              1:nlevels(as.factor(countsBoxplotMelt[[input$multiBoxplotFactor2]]))
            ],
            labels = mbShapeLabels
          )
      }
    }
    if (input$multiBoxplotShowMeanBar & input$multiBoxplotMeanBarFront) {
      boxplot <- boxplot +
        stat_summary(
          geom = "crossbar",
          fun = mean,
          position = position_dodge(0.9),
          colour = "black",
          linewidth = 0.4,
          width = input$multiBoxplotMeanLine,
          show.legend = FALSE
        )
    }
    if (lodOn) {
      boxplot <- boxplot +
        lod_layers(
          pointsData,
          multiBoxplotLOD(),
          input$multiBoxplotFactor1,
          shape_col = mbShapeFactor,
          size = input$multiBoxplotPointSize,
          cex = input$multiBoxplotPointDodge,
          stroke = input$multiBoxplotPointBorder,
          text_size = input$textSizeMultiBoxplot,
          family = input$multiBoxplotFont,
          fixed_y = isTRUE(input$multiBoxplotYScaleFree),
          mark_below = lod_marks_below(multiBoxplotDataReactive()$detectionLimitSource)
        )
    }

    if (input$multiBoxplotGrey) {
      boxplot <- boxplot + scale_colour_grey() + scale_fill_grey(labels = mbLabels)
    } else {
      boxplot <- boxplot + scale_fill_manual(values = cols, labels = mbLabels)
    }

    # Level labels (custom and/or "format condition names" line breaks)
    boxplot <- boxplot + scale_x_discrete(labels = mbLabels)

    # Facet labels: "gene symbol\nfeature_id" for proteomics, as in the single
    # boxplot; plain feature_id otherwise.
    facetLabeller <- labeller(Feature = function(fids) {
      gnames <- label_features(fids, "gene_name")
      ifelse(gnames != fids, paste0(gnames, "\n", fids), fids)
    })

    ylabToPlot <- if (multiBoxplotDataReactive()$dataType == "metabolomics") {
      input$multiBoxplotCounts
    } else {
      paste(input$multiBoxplotCounts, "Counts")
    }
    if (input$multiBoxplotCountsLog) {
      ylabToPlot <- paste(ylabToPlot, "(Log2)")
    }
    if (input$multiBoxplotZScore) {
      ylabToPlot <- paste(ylabToPlot, "[Z-score]")
    }
    boxplot <- boxplot + labs(y = ylabToPlot)

    boxplot <- boxplot +
      facet_wrap(~Feature, scales = facetFree, ncol = input$multiBoxplotNCol, labeller = facetLabeller)

    if (input$multiBoxplotVertLines) {
      boxplot <- boxplot +
        geom_vline(
          xintercept = seq_along(input$multiBoxKeepBucket)[-length(seq_along(input$multiBoxKeepBucket))] + 0.5,
          linetype = "dashed",
          alpha = 0.7
        )
    }

    # MULTI-CONTRAST P-VALUE PLOTTING
    if (input$multiBoxplotShowP && !is.null(pvalueDF) && nrow(pvalueDF) > 0) {
      # Get unique contrasts
      contrasts <- unique(pvalueDF$Contrast)

      for (i in seq_along(contrasts)) {
        con <- contrasts[i]
        dat <- pvalueDF[pvalueDF$Contrast == con, ]

        # Stacking offset
        # If stack is ON, add offset * i.
        # Base Y is already set to max(count).
        offset <- 0
        if (input$multiBoxplotPStack) {
          offset <- (i - 1) * (max(countsBoxplotMelt$Counts, na.rm = TRUE) * (input$multiBoxplotPStackOffset / 10))
        }

        # Check if y.position exists and add offset
        if (!is.null(dat$y.position)) {
          # P Height (Dodge) controls the buffer above the boxplot default y
          buffer <- if (input$multiBoxplotShowPDodge > 0) (input$multiBoxplotShowPDodge / 20) else 0
          dat$y.position <- dat$y.position + (dat$y.position * buffer) + offset
        }

        # Fetch colour from Data Selection inputs
        colInput <- input[[paste0("multiGroupColour", gsub(" ", "_", con))]]
        if (is.null(colInput)) {
          colInput <- "black"
        }

        # User option to force black P-values
        if (!input$multiBoxplotColourP) {
          colInput <- "black"
        }

        # Manual Bracket Shortening
        # Map group1/group2 to x-coordinates
        # We must use the exact levels used in the plot
        x_levels <- levels(as.factor(countsBoxplotMelt[[input$multiBoxplotFactor1]]))
        dat$x1 <- match(dat$group1, x_levels)
        dat$x2 <- match(dat$group2, x_levels)

        # Apply shortening symmetrically
        # Logic: Center = (x1 + x2) / 2. Original Width = abs(x1 - x2).
        # New Width = Original Width * (1 - shorten_fraction)
        # xmin = Center - (New Width / 2)
        # xmax = Center + (New Width / 2)
        bananaOK <- banana_on(bananaMode())
        datB <- dat
        if (bananaOK) {
          datB$stars <- ""
        } # keep the bracket, blank its label

        if (input$multiBoxplotShowPBracketShorten > 0) {
          center <- (datB$x1 + datB$x2) / 2
          width <- abs(datB$x1 - datB$x2)
          new_width <- width * (1 - input$multiBoxplotShowPBracketShorten)
          datB$xmin <- center - (new_width / 2)
          datB$xmax <- center + (new_width / 2)

          # Use xmin/xmax mapping
          boxplot <- boxplot +
            stat_pvalue_manual(
              data = datB,
              y.position = "y.position",
              xmin = "xmin",
              xmax = "xmax",
              label = "stars",
              size = input$multiBoxplotShowPLabelSize * 2,
              label.size = input$multiBoxplotShowPLabelSize * 2,
              bracket.size = input$multiBoxplotShowPBracketSize / 6,
              tip.length = c(input$multiBoxplotShowPTipSizeA / 50, input$multiBoxplotShowPTipSizeB / 50),
              color = colInput,
              bracket.nudge.y = input$multiBoxplotShowPJust
            )
        } else {
          # Standard plotting if shortening is 0 (to stay safe)
          boxplot <- boxplot +
            stat_pvalue_manual(
              data = datB,
              y.position = "y.position",
              label = "stars",
              size = input$multiBoxplotShowPLabelSize * 2,
              label.size = input$multiBoxplotShowPLabelSize * 2,
              bracket.size = input$multiBoxplotShowPBracketSize / 6,
              tip.length = c(input$multiBoxplotShowPTipSizeA / 50, input$multiBoxplotShowPTipSizeB / 50),
              color = colInput,
              bracket.nudge.y = input$multiBoxplotShowPJust
            )
        }

        if (bananaOK) {
          # Bananas bottom-anchored just above this contrast's bracket line
          # (vjust = 0 in banana_layer), so they can't fall under it
          # regardless of the gene's count scale or the stacking offset.
          boxplot <- boxplot +
            banana_layer(
              dat,
              x = (dat$x1[1] + dat$x2[1]) / 2,
              y = dat$y.position + input$multiBoxplotShowPJust,
              fdr_col = "fdr",
              px = max(12L, round(input$multiBoxplotShowPLabelSize * 8))
            )
        }
      }

      if (banana_on(bananaMode())) {
        boxplot <- boxplot +
          scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
          coord_cartesian(clip = "off")
      }
    }

    boxplot <- boxplot +
      theme_prism(
        base_size = input$textSizeMultiBoxplot,
        axis_text_angle = input$multiBoxplotConditionAngle,
        base_family = input$multiBoxplotFont,
        border = input$multiBoxplotPlotBorder
      )
    if (mbRich) {
      boxplot <- boxplot + rich_label_theme(axis_x = TRUE, legend = TRUE)
    }

    if (!input$multiBoxplotShowConditions) {
      boxplot <- boxplot + theme(axis.text.x = element_blank())
    }

    multiBoxplotFiguresReactive$boxplot <- boxplot

    # Barplot logic can follow similar pattern if needed (omitted for brevity, focus on boxplot)
    # Just copying minimal barplot
    countsBarplot <- countsBarplot %>%
      tidyr::complete(!!sym(input$multiBoxplotFactor1), Feature, fill = list(Counts = 0))
    barplot <- ggplot(
      data = countsBarplot,
      aes(x = .data[[input$multiBoxplotFactor1]], y = Counts, fill = .data[[input$multiBoxplotFactor1]])
    )
    barplot <- barplot +
      facet_wrap(~Feature, scales = facetFree, ncol = input$multiBoxplotNCol, labeller = facetLabeller)
    barplot <- barplot +
      geom_bar(
        stat = "identity",
        color = "black",
        position = position_dodge(),
        alpha = input$multiBoxplotBoxAlpha,
        show.legend = FALSE
      )
    barplot <- barplot + scale_x_discrete(labels = mbLabels)
    barplot <- barplot + theme_prism(base_size = input$textSizeMultiBoxplot)
    if (mbRich) {
      barplot <- barplot + rich_label_theme(axis_x = TRUE)
    }

    multiBoxplotFiguresReactive$barplot <- barplot
  }
)

multiBoxplotFiguresReactive <- reactiveValues(boxplot = NULL, barplot = NULL)

lapply(c("boxplot", "barplot"), function(b) {
  output[[paste0("multi", toupper(substr(b, 1, 1)), substr(b, 2, nchar(b)), "Static")]] <- renderPlot(
    {
      req(!is.null(multiBoxplotFiguresReactive[[b]]))
      # Additional hygiene check at render time
      validate(
        need(length(multiGenesReactive$genes) > 0, "Please select at least one gene to plot.")
      )
      multiBoxplotFiguresReactive[[b]]
    },
    width = function() {
      as.numeric(input$figWidthMultiBoxplot)
    },
    height = function() {
      as.numeric(input$figHeightMultiBoxplot)
    }
  )
})

# Download Handlers
# Download Handlers
output$dlTable_multiBoxplotCounts <- downloadHandler(
  filename = function() {
    generate_filename(
      base_name = paste0(input$filename_multiBoxplot, "_", values_word(multiBoxplotDataReactive()$dataType)),
      design_name = "Multi",
      extension = "xlsx"
    )
  },
  content = function(file) {
    req(multiBoxplotCountsReactive()$countsBoxplot)
    d <- multiBoxplotCountsReactive()

    data_to_export <- d$countsBoxplot
    values_sheet <- values_word(multiBoxplotDataReactive()$dataType)

    # If stats are requested
    if (input$includeDEStatsMultiBoxplot && !is.null(d$pvalueDF)) {
      wb <- openxlsx::createWorkbook()
      addWorksheet(wb, values_sheet)
      writeDataTable(wb, values_sheet, data_to_export, tableStyle = "TableStyleMedium9", withFilter = TRUE)

      addWorksheet(wb, "Statistics")
      writeDataTable(wb, "Statistics", d$pvalueDF, tableStyle = "TableStyleMedium9", withFilter = TRUE)

      saveWorkbook(wb, file, overwrite = TRUE)
    } else {
      export_excel_standard(
        df = data_to_export,
        filename = file,
        sheet_name = values_sheet,
        table_name = values_sheet
      )
    }
  }
)

output$dlPlot_multiBoxplot <- downloadHandler(
  filename = function() {
    generate_filename(
      base_name = paste0(input$filename_multiBoxplot, "_Boxplot"),
      design_name = "Multi",
      extension = tolower(input$downloadFormatMultiBoxplot)
    )
  },
  content = function(file) {
    req(multiBoxplotFiguresReactive$boxplot)
    export_plot_standard(
      plot_object = multiBoxplotFiguresReactive$boxplot,
      filename = file,
      format = tolower(input$downloadFormatMultiBoxplot),
      width = as.numeric(input$figWidthMultiBoxplot) / 75,
      height = as.numeric(input$figHeightMultiBoxplot) / 75,
      dpi = as.numeric(input$dpiMultiBoxplot)
    )
  }
)

output$dlPlot_multiBarplot <- downloadHandler(
  filename = function() {
    generate_filename(
      base_name = paste0(input$filename_multiBoxplot, "_Barplot"),
      design_name = "Multi",
      extension = tolower(input$downloadFormatMultiBoxplot)
    )
  },
  content = function(file) {
    req(multiBoxplotFiguresReactive$barplot)
    export_plot_standard(
      plot_object = multiBoxplotFiguresReactive$barplot,
      filename = file,
      format = tolower(input$downloadFormatMultiBoxplot),
      width = as.numeric(input$figWidthMultiBoxplot) / 75,
      height = as.numeric(input$figHeightMultiBoxplot) / 75,
      dpi = as.numeric(input$dpiMultiBoxplot)
    )
  }
)
