eds <- inputDataReactive()$.eds
req(eds)

# Display-only extra score (e.g. SAINTexpress SaintScore: probability, high =
# significant). When present it is offered as an alternative volcano y-axis,
# plotted on its own 0-1 scale (no -log10), and shown in hover + tables.
volcanoScoreCol <- if (eds$has_de()) {
  intersect(eds$de_display_extras(), colnames(eds$de(eds$primary_contrast())))[1]
} else {
  NA_character_
}
volcanoHasScore <- !is.na(volcanoScoreCol)
volcanoScoreSel <- if (volcanoHasScore) volcanoScoreCol else character(0) # for any_of()
volcanoScoreThresholds <- c(0.5, 0.8, 0.9, 0.95, 0.99)
volcanoPThresholds <- c(1.0, 0.1, 0.05, 0.01, 0.001, 0.0001, 0.00001, 1e-6)

volcano_score_mode <- function() volcanoHasScore && identical(input$pTypeVolcano, volcanoScoreCol)
# Threshold on the plotted y scale: the score itself, or -log10(p)
volcano_y_threshold <- function() {
  t <- as.numeric(input$pThresholdVolcano)
  if (volcano_score_mode()) t else -log10(t)
}
volcano_y_label <- function() if (volcano_score_mode()) volcanoScoreCol else "-log10 p-value"

# FDR-only producers (no raw p-value, e.g. SAINTexpress) lock the volcano
# significance axis to FDR rather than plotting an all-NA -log10(pValue).
# With a score column, the score is offered (and preferred) as the y-axis.
if (!isTRUE(eds$has_pvalue())) {
  if (volcanoHasScore) {
    updateSelectInput(
      session = session,
      inputId = "pTypeVolcano",
      choices = c(volcanoScoreCol, "FDR"),
      selected = volcanoScoreCol
    )
  } else {
    updateSelectInput(session = session, inputId = "pTypeVolcano", choices = c("FDR"), selected = "FDR")
  }
} else if (volcanoHasScore) {
  updateSelectInput(
    session = session,
    inputId = "pTypeVolcano",
    choices = c("FDR", "Raw", volcanoScoreCol),
    selected = "FDR"
  )
}

# Swap the threshold choices between score (>=) and p-value (<=) scales
if (volcanoHasScore) {
  observeEvent(input$pTypeVolcano, {
    if (isTRUE(restoring())) {
      return()
    } # save-state restore guard
    if (volcano_score_mode()) {
      updateSelectInput(
        session,
        "pThresholdVolcano",
        label = paste(volcanoScoreCol, "threshold (>=)"),
        choices = volcanoScoreThresholds,
        selected = 0.8
      )
    } else {
      updateSelectInput(
        session,
        "pThresholdVolcano",
        label = "P-value Threshold",
        choices = volcanoPThresholds,
        selected = 0.05
      )
    }
  })
}

if (eds$omics_class() == "proteomics") {
  updateNumericInput(session = session, inputId = "xLimVolcano", value = 2)
}

# Quadrant-count position sliders are in data units and reach 1.5x the current
# axis limits (so the counts can sit above/beside the dots). On a limit change,
# keep the label at the same relative spot on the plot.
volcanoCountsLims <- c(x = 5, y = 50) # axis limits the UI slider defaults assume
observeEvent(
  {
    input$xLimVolcano
    input$yLimVolcano
    input$pTypeVolcano
  },
  {
    if (isTRUE(restoring())) {
      return()
    } # save-state restore guard
    xMax <- as.numeric(input$xLimVolcano)
    yMax <- if (volcano_score_mode()) 1 else as.numeric(input$yLimVolcano)
    req(isTRUE(xMax > 0), isTRUE(yMax > 0))
    xVal <- as.numeric(input$volcanoCountsX) / volcanoCountsLims[["x"]] * xMax
    yVal <- as.numeric(input$volcanoCountsY) / volcanoCountsLims[["y"]] * yMax
    updateSliderInput(session, "volcanoCountsX", min = 0, max = xMax * 1.5, value = xVal, step = signif(xMax / 100, 1))
    updateSliderInput(session, "volcanoCountsY", min = 0, max = yMax * 1.5, value = yVal, step = signif(yMax / 100, 1))
    volcanoCountsLims <<- c(x = xMax, y = yMax)
  },
  ignoreInit = TRUE
)

volcanoColoursDefault <- c(
  "Highlight" = "goldenrod3",
  "NotSignificant" = "grey60",
  "SignificantUp" = "lightcoral",
  "SignificantDown" = "steelblue",
  "FoldChangeUp" = "lightpink2",
  "FoldChangeDown" = "skyblue",
  "FoldChangeSignificantUp" = "firebrick3",
  "FoldChangeSignificantDown" = "deepskyblue4"
)

# prolfqua's imputed features (estimate_type, or modelName in older files;
# de_is_imputed() in R/detection_limit.R); peptide counts below likewise
if (eds$omics_class() == "proteomics" && eds$data_type() != "metabolomics" && eds$has_de()) {
  if (de_has_imputation_flag(eds$de(eds$primary_contrast()))) {
    volcanoColoursDefault <- c(volcanoColoursDefault, "Imputed" = "burlywood3")
  }
}

output$volcanoColourPicker <- renderUI({
  lapply(names(volcanoColoursDefault), function(x) {
    colourpicker::colourInput(
      inputId = paste0("volcanoColour", x),
      label = x,
      value = as.character(volcanoColoursDefault[x]),
      closeOnClick = TRUE,
      returnName = TRUE
    )
  })
})
outputOptions(output, "volcanoColourPicker", suspendWhenHidden = FALSE)

fb_update_select("fb_select_volcano", fb_choices(fbSearchMode()))

# Bucket render, reset handler removed — now in server-featureBucket.R

observeEvent(
  {
    input$pTypeVolcano
    selectedContrast()
  },
  ignoreInit = TRUE,
  ignoreNULL = TRUE,
  {
    # Volcano plots are only applicable for RNASeq and proteomics data with DE results
    # CountQC data does not have differential expression results
    req(eds$data_type() == "RNASeq" || eds$omics_class() == "proteomics")
    req(eds$has_de()) # counts-only uploads carry no contrasts

    if (eds$data_type() == "RNASeq") {
      contrast <- selectedContrast()
      design <- eds$contrast_label(contrast)
      seqAnno <- eds$de(contrast)
      seqAnnoFilt <- seqAnno[which(seqAnno$usedInTest), ]
      updateTextInput(session = session, inputId = "filename_volcano", value = design)
    }

    if (eds$omics_class() == "proteomics") {
      req(!is.null(selectedContrast()))
      req(selectedContrast() %in% eds$contrasts())
      seqAnnoFilt <- eds$de(selectedContrast())
      seqAnnoFilt <- seqAnnoFilt %>% dplyr::select(feature_id, log2Ratio, pValue, fdr)
      updateTextInput(session = session, inputId = "filename_volcano", value = selectedContrast())
    }

    if (input$pTypeVolcano == "Raw") {
      pTypeVolcano <- "pValue"
    } else {
      pTypeVolcano <- "fdr"
    }

    # Default axis limits: 90% of the max, so a few extreme outliers don't
    # squash the rest of the cloud (points beyond are clamped to the edge).
    # y limit is only used on the -log10 scale; skip Inf (p/BFDR == 0) and NA,
    # and keep it above the significance line.
    if (!volcano_score_mode()) {
      y <- -log10(seqAnnoFilt[[pTypeVolcano]])
      y <- y[is.finite(y)]
      sig <- suppressWarnings(-log10(as.numeric(input$pThresholdVolcano)))
      if (!length(sig) || !is.finite(sig)) {
        sig <- -log10(0.05)
      }
      if (length(y)) {
        updateNumericInput(
          session = session,
          inputId = "yLimVolcano",
          value = max(ceiling(max(y) * 0.9), ceiling(sig * 1.1), 1)
        )
      }
    }
    # x limit from finite log2FCs of plotted points only (an NA/Inf ratio
    # would blank the input; NA-p rows, e.g. independent filtering, aren't
    # drawn but carry noisy low-count ratios), at least 1
    yCol <- if (volcano_score_mode()) volcanoScoreCol else pTypeVolcano
    x <- abs(seqAnnoFilt[["log2Ratio"]])
    x <- x[is.finite(x) & !is.na(seqAnnoFilt[[yCol]])]
    updateNumericInput(
      session = session,
      inputId = "xLimVolcano",
      value = if (length(x)) max(ceiling(max(x) * 0.9), 1) else 5
    )
  }
)

if (eds$omics_class() == "proteomics" && eds$data_type() != "metabolomics" && eds$has_de()) {
  proto_de <- eds$de(eds$primary_contrast())

  if ("nrPeptides" %in% colnames(proto_de)) {
    output$nrPeptidesVolcanoUI <- renderUI({
      sliderInput(
        inputId = "nrPeptideVolcano",
        label = "Minimum number of peptides",
        min = 0,
        max = 20,
        value = 0,
        step = 1,
        width = "85%"
      )
    })
    outputOptions(output, "nrPeptidesVolcanoUI", suspendWhenHidden = FALSE)
  } else {
    output$nrPeptidesVolcanoUI <- renderUI({
      NULL
    })
  }

  if (de_has_imputation_flag(proto_de)) {
    output$showImputedVolcanoUI <- renderUI({
      checkboxInput(inputId = "showImputedVolcano", label = "Include imputed features?", value = TRUE)
    })
    output$highlightImputedVolcanoUI <- renderUI({
      checkboxInput(inputId = "highlightImputedVolcano", label = "Highlight imputed features?", value = FALSE)
    })
    outputOptions(output, "showImputedVolcanoUI", suspendWhenHidden = FALSE)
    outputOptions(output, "highlightImputedVolcanoUI", suspendWhenHidden = FALSE)
  } else {
    output$showImputedVolcanoUI <- renderUI({
      NULL
    })
    output$highlightImputedVolcanoUI <- renderUI({
      NULL
    })
  }
}

volcanoStagedGenes <- reactiveValues(brushGenes = character(0))

observeEvent(
  {
    input$volcanoBrush
    input$MABrush
  },
  ignoreNULL = FALSE,
  ignoreInit = TRUE,
  {
    volcanoBrushGenes <- brushedPoints(
      volcanoResultsList()$volcanoTable,
      input$volcanoBrush,
      xvar = "log2Ratio",
      yvar = "log10p"
    )
    volcanoBrushGenes <- volcanoBrushGenes$feature_id
    maBrushGenes <- brushedPoints(
      volcanoResultsList()$volcanoTable,
      input$MABrush,
      xvar = "Log2_Mean",
      yvar = "log2Ratio_full"
    )
    maBrushGenes <- maBrushGenes$feature_id
    volcanoStagedGenes$brushGenes <- unique(c(volcanoBrushGenes, maBrushGenes))
  }
)

observeEvent(input$lfcVolcano, ignoreInit = T, {
  showNotification("Volcano log2FC threshold changed")
})

# Volcano Plot Output ----
volcanoResultsList <- eventReactive(
  {
    input$lfcVolcano
    input$yLimVolcano
    input$xLimVolcano
    input$pTypeVolcano
    input$pThresholdVolcano
    input$fb_exclude_volcano
    selectedContrast()
    input$nrPeptideVolcano
    input$showImputedVolcano
    input$highlightImputedVolcano
    lapply(names(volcanoColoursDefault), function(x) {
      input[[paste0("volcanoColour", x)]]
    })
  },
  ignoreInit = FALSE,
  ignoreNULL = FALSE,
  {
    # Volcano plots are only applicable for RNASeq and proteomics data with DE results
    # CountQC data does not have differential expression results
    req(eds$data_type() == "RNASeq" || eds$omics_class() == "proteomics")
    req(eds$has_de()) # counts-only uploads carry no contrasts

    if (eds$data_type() == "RNASeq") {
      contrast <- selectedContrast()
      design <- eds$contrast_label(contrast)
      seqAnno <- eds$de(contrast)
      seqAnnoFilt <- seqAnno[which(seqAnno$usedInTest), ]
    }
    if (eds$omics_class() == "proteomics") {
      req(!is.null(selectedContrast()))
      req(selectedContrast() %in% eds$contrasts())
      design <- eds$contrast_label(selectedContrast())
      seqAnnoFilt <- eds$de(selectedContrast())
      if (!is.null(input$nrPeptideVolcano)) {
        if (any(seqAnnoFilt$nrPeptides >= input$nrPeptideVolcano)) {
          seqAnnoFilt <- seqAnnoFilt[which(seqAnnoFilt$nrPeptides >= input$nrPeptideVolcano), ]
        } else {
          showNotification("No features with this number of peptides!", type = "error", duration = 5)
        }
      }
      seqAnnoFilt$imputed <- de_is_imputed(seqAnnoFilt)
      if (!is.null(input$showImputedVolcano)) {
        if (!input$showImputedVolcano) {
          seqAnnoFilt <- seqAnnoFilt[!seqAnnoFilt$imputed, ]
        }
      }
      if (!is.null(input$highlightImputedVolcano)) {
        if (input$highlightImputedVolcano) {
          seqAnnoFilt <- seqAnnoFilt %>%
            dplyr::select(feature_id, description, log2Ratio, pValue, fdr, imputed, dplyr::any_of(volcanoScoreSel))
        }
      } else {
        seqAnnoFilt <- seqAnnoFilt %>%
          dplyr::select(feature_id, description, log2Ratio, pValue, fdr, dplyr::any_of(volcanoScoreSel))
      }
    }

    if (length(input$fb_exclude_volcano) > 0) {
      seqAnnoFilt <- seqAnnoFilt[!seqAnnoFilt$feature_id %in% input$fb_exclude_volcano, ]
    }

    scoreMode <- volcano_score_mode()
    if (scoreMode) {
      pTypeVolcano <- volcanoScoreCol
    } else if (input$pTypeVolcano == "Raw") {
      pTypeVolcano <- "pValue"
    } else {
      pTypeVolcano <- "fdr"
    }

    # Get the colours
    volcanoColours <- unlist(setNames(
      lapply(names(volcanoColoursDefault), function(x) {
        input[[paste0("volcanoColour", x)]]
      }),
      names(volcanoColoursDefault)
    ))

    # Create table of gene names, LFC, and p-value selected by user:
    # (plus FDR alongside a score axis, and the score alongside a p-value axis)
    volcanoTable <- seqAnnoFilt[, unique(c(
      "feature_id",
      "description",
      "log2Ratio",
      pTypeVolcano,
      if (scoreMode) "fdr" else intersect(volcanoScoreSel, colnames(seqAnnoFilt))
    ))]

    # The plotted y value (column name kept as "log10p" for the brush/plot
    # plumbing): -log10 of the p-value, or the score itself (0-1, high =
    # significant) on the score axis.
    volcanoTable["log10p"] <- if (scoreMode) {
      as.numeric(volcanoTable[[pTypeVolcano]])
    } else {
      -log10(as.numeric(volcanoTable[[pTypeVolcano]]))
    }

    # Significance threshold on the same y scale as a single value:
    log10pToFilter <- volcano_y_threshold()

    # Get mean log2 count for MA plot
    if (eds$data_type() == "RNASeq") {
      rMs <- rowMeans(eds$assay("normalised_log2"))
    } else {
      rMs <- rowMeans(eds$assay("intensities"))
    }
    volcanoTable$Log2_Mean <- rMs[match(volcanoTable$feature_id, names(rMs))]

    volcanoTable$Status <- classify_volcano_status(
      volcanoTable$log10p,
      volcanoTable$log2Ratio,
      log10pToFilter,
      as.numeric(input$lfcVolcano)
    )

    if (!is.null(input$highlightImputedVolcano)) {
      if (input$highlightImputedVolcano) {
        volcanoTable[
          which(volcanoTable$feature_id %in% seqAnnoFilt$feature_id[seqAnnoFilt$imputed]),
          "Status"
        ] <- "Imputed"
      }
    }

    # Set limits of data frame to x/y-axes limits
    volcanoTable$log10p_full <- volcanoTable$log10p
    volcanoTable$log2Ratio_full <- volcanoTable$log2Ratio
    if (!scoreMode) {
      volcanoTable$log10p[volcanoTable$log10p > as.numeric(input$yLimVolcano)] <- as.numeric(input$yLimVolcano)
    }
    xlim <- as.numeric(input$xLimVolcano)
    volcanoTable$log2Ratio <- pmin(pmax(volcanoTable$log2Ratio, -xlim), xlim)

    list(
      volcanoTable = volcanoTable,
      volcanoColours = volcanoColours,
      design = design,
      scoreMode = scoreMode,
      pTypeVolcano = pTypeVolcano,
      log10pToFilter = log10pToFilter
    )
  }
)

# The contrast shown, and every point with its class
output$volcanoDesign <- renderText(volcanoResultsList()$design)

output$volcanoOverviewTable <- DT::renderDataTable({
  res <- volcanoResultsList()
  volcanoTable <- res$volcanoTable
  volcanoColours <- res$volcanoColours
  scoreMode <- res$scoreMode
  pTypeVolcano <- res$pTypeVolcano
  log10pToFilter <- res$log10pToFilter
  if (scoreMode) {
    # Score axis: the score is the plotted value (no -log10 column); FDR alongside
    shown <- volcano_label_col(volcanoTable[, c(
      "feature_id",
      "description",
      "log2Ratio",
      pTypeVolcano,
      "fdr",
      "Status"
    )])
    dt <- DT::datatable(
      data = shown$df,
      filter = "top",
      class = "cell-border stripe",
      rownames = FALSE,
      colnames = c("Feature Symbol", shown$colname, "Description", "Log2 Ratio", pTypeVolcano, "fdr", "Significance")
    ) %>%
      DT::formatSignif(columns = c(pTypeVolcano, "fdr", "log2Ratio"), digits = 3) %>%
      DT::formatStyle(
        columns = pTypeVolcano,
        color = styleInterval(cuts = log10pToFilter, values = c("black", "green")),
        fontWeight = "bold"
      )
  } else {
    scoreCols <- intersect(volcanoScoreSel, colnames(volcanoTable))
    shown <- volcano_label_col(volcanoTable[, c(
      "feature_id",
      "description",
      "log2Ratio",
      pTypeVolcano,
      "log10p",
      scoreCols,
      "Status"
    )])
    dt <- DT::datatable(
      data = shown$df,
      filter = "top",
      class = "cell-border stripe",
      rownames = FALSE,
      colnames = c(
        "Feature Symbol",
        shown$colname,
        "Description",
        "Log2 Ratio",
        pTypeVolcano,
        paste("-log10", pTypeVolcano),
        scoreCols,
        "Significance"
      )
    ) %>%
      DT::formatSignif(columns = c("log10p", pTypeVolcano, "log2Ratio", scoreCols), digits = 3) %>%
      DT::formatStyle(
        columns = "log10p",
        color = styleInterval(cuts = log10pToFilter, values = c("black", "green")),
        fontWeight = "bold"
      ) %>%
      DT::formatStyle(
        columns = "fdr",
        color = styleInterval(cuts = input$pThresholdVolcano, values = c("green", "black")),
        fontWeight = "bold"
      )
  }
  dt %>%
    DT::formatStyle(columns = colnames(.$x$data), `font-size` = "14px") %>%
    DT::formatStyle(
      columns = "log2Ratio",
      color = styleInterval(cuts = 0, values = c("blue", "darkorange")),
      fontWeight = "bold"
    ) %>%
    DT::formatStyle(
      columns = "Status",
      color = styleEqual(levels = names(volcanoColours), values = as.character(volcanoColours)),
      fontWeight = "bold"
    )
})

observeEvent(
  {
    input$textSizeVolcano
    input$showLinesVolcano
    input$showAxesVolcano
    input$borderVolcano
    input$alphaVolcano
    input$dotSizeVolcano
    input$volcanoShowGenes
    featureBucket$features
    volcanoStagedGenes$brushGenes
    fbLabelMode()
    input$pTypeVolcano
    input$volcanoLabelAllUp
    input$volcanoLabelAllDown
    input$volcanoAnnotationHighlightColour
    input$volcanoLabelMaxOverlap
    input$showLinesVolcano
    input$geneLabelSizeVolcano
    input$geneLabelNudgeVolcanoX
    input$geneLabelNudgeVolcanoY
    input$volcanoPointBorder
    input$volcanoHaloStyle
    input$volcanoHaloMult
    input$volcanoShowCounts
    input$volcanoCountsX
    input$volcanoCountsY
    input$volcanoCountsSize
    input$figWidthVolcano
    input$figHeightVolcano
    volcanoResultsList()
  },
  ignoreInit = TRUE,
  ignoreNULL = FALSE,
  {
    req(!is.null(volcanoResultsList()$volcanoColours))
    volcanoTable <- volcanoResultsList()$volcanoTable
    volcanoColours <- volcanoResultsList()$volcanoColours
    design <- volcanoResultsList()$design

    volcanoTableFull <- volcanoTable
    volcanoTableFull$Label <- NA
    # Point labels follow the "Label features by" radio (proteomics)
    volcanoTableFull$display_label <- label_features(volcanoTableFull$feature_id)
    # Plotly hover: label, id and annotation, plus the score when it is not
    # already the y-axis
    volcanoTableFull$hover_text <- hover_features(volcanoTableFull$feature_id)
    if (volcanoHasScore && !volcano_score_mode() && volcanoScoreCol %in% colnames(volcanoTableFull)) {
      volcanoTableFull$hover_text <- paste0(
        volcanoTableFull$hover_text,
        "<br>",
        volcanoScoreCol,
        ": ",
        signif(volcanoTableFull[[volcanoScoreCol]], 3)
      )
    }
    if (input$volcanoShowGenes & input$volcanoLabelAllUp) {
      volcanoTableFull$Label[which(
        volcanoTableFull$Status == "FoldChangeSignificantUp"
      )] <- volcanoTableFull$display_label[which(volcanoTableFull$Status == "FoldChangeSignificantUp")]
    }
    if (input$volcanoShowGenes & input$volcanoLabelAllDown) {
      volcanoTableFull$Label[which(
        volcanoTableFull$Status == "FoldChangeSignificantDown"
      )] <- volcanoTableFull$display_label[which(volcanoTableFull$Status == "FoldChangeSignificantDown")]
    }
    # Annotate bucket genes AND staged (brushed but not yet added) genes
    allAnnotated <- unique(c(featureBucket$features, volcanoStagedGenes$brushGenes))
    if (input$volcanoShowGenes & length(allAnnotated) >= 1) {
      volcanoTableFull$Label[which(
        volcanoTableFull$feature_id %in% allAnnotated
      )] <- volcanoTableFull$display_label[which(volcanoTableFull$feature_id %in% allAnnotated)]
      if (input$volcanoAnnotationHighlightColour) {
        volcanoTableFull$Status[which(volcanoTableFull$feature_id %in% featureBucket$features)] <- "Highlight"
      }
    }

    figuresDataReactive$volcanoTableFull <- volcanoTableFull
    # The label layers get the labelled features only; ggplot would drop the others with a warning
    labelled_rows <- function(d) d[!is.na(d$Label), , drop = FALSE]

    # Create the MA plot
    maplot <- ggplot(volcanoTableFull, aes(x = Log2_Mean, y = log2Ratio_full))
    maplot <- maplot +
      theme_prism(base_size = input$textSizeVolcano) +
      xlab("Log2 Normalised Mean") +
      ylab("Log2 Ratio")
    if (input$volcanoHaloStyle) {
      maplot <- maplot +
        geom_point(colour = "black", size = as.numeric(input$dotSizeVolcano) * as.numeric(input$volcanoHaloMult)) +
        geom_point(
          aes(fill = Status),
          size = as.numeric(input$dotSizeVolcano),
          alpha = as.numeric(input$alphaVolcano),
          pch = 21,
          stroke = 0
        )
    } else {
      maplot <- maplot +
        geom_point(
          pch = 21,
          size = as.numeric(input$dotSizeVolcano),
          alpha = as.numeric(input$alphaVolcano),
          aes(fill = Status),
          stroke = input$volcanoPointBorder
        )
    }
    maplot <- maplot + scale_fill_manual(breaks = names(volcanoColours), values = as.character(volcanoColours))
    if (input$volcanoShowGenes == TRUE) {
      maplot <- maplot +
        geom_label_repel(
          data = labelled_rows,
          aes(label = Label, colour = Status),
          force = 2,
          nudge_y = as.numeric(input$geneLabelNudgeVolcanoY) / 10,
          nudge_x = as.numeric(input$geneLabelNudgeVolcanoX) / 10,
          size = (input$geneLabelSizeVolcano / 3),
          max.overlaps = input$volcanoLabelMaxOverlap,
          fontface = "bold",
          show.legend = F
        ) +
        scale_colour_manual(breaks = names(volcanoColours), values = as.character(volcanoColours))
    }
    maplot <- maplot + guides()
    # Record the labels the screen draws, for the download (repel_capture())
    figuresDataReactive$volcanoMALabels <- new.env()
    figuresDataReactive$volcanoMA <- repel_capture(maplot, figuresDataReactive$volcanoMALabels)

    # Create the volcano plot
    volcanoStatic <- ggplot(
      data = volcanoTableFull,
      aes(x = log2Ratio, y = log10p, text = feature_id)
    )
    # Score axis is a probability: fixed 0-1 (yLimVolcano applies to -log10 only)
    yMaxVolcano <- if (volcano_score_mode()) 1 else input$yLimVolcano
    # Axis limits extend to fit the n = counts (which may sit above/beside the
    # dots), but ticks stay within the user's limits.
    xMaxVolcano <- as.numeric(input$xLimVolcano)
    showCounts <- isTRUE(input$volcanoShowCounts)
    xPlotMax <- max(xMaxVolcano, if (showCounts) as.numeric(input$volcanoCountsX))
    yPlotMax <- max(yMaxVolcano, if (showCounts) as.numeric(input$volcanoCountsY))
    within_breaks <- function(lo, hi) {
      b <- scales::breaks_extended()(c(lo, hi))
      b[b >= lo & b <= hi]
    }
    volcanoStatic <- volcanoStatic +
      scale_y_continuous(limits = c(0, yPlotMax), breaks = within_breaks(0, yMaxVolcano)) +
      scale_x_continuous(limits = c(-xPlotMax, xPlotMax), breaks = within_breaks(-xMaxVolcano, xMaxVolcano))
    volcanoStatic <- volcanoStatic + theme_prism(base_size = input$textSizeVolcano, border = input$borderVolcano)
    # The fold-change threshold lines, when the threshold lies within the axis
    lfcLine <- as.numeric(input$lfcVolcano)
    if (isTRUE(lfcLine <= xPlotMax)) {
      volcanoStatic <- volcanoStatic + geom_vline(xintercept = c(-lfcLine, lfcLine), col = "black", linetype = "dashed")
    }
    volcanoStatic <- volcanoStatic + geom_hline(yintercept = volcano_y_threshold(), col = "black", linetype = "dashed")
    if (input$volcanoHaloStyle) {
      volcanoStatic <- volcanoStatic +
        geom_point(colour = "black", size = as.numeric(input$dotSizeVolcano) * as.numeric(input$volcanoHaloMult)) +
        geom_point(
          aes(fill = Status),
          size = as.numeric(input$dotSizeVolcano),
          alpha = as.numeric(input$alphaVolcano),
          pch = 21,
          stroke = 0
        ) +
        scale_fill_manual(breaks = names(volcanoColours), values = as.character(volcanoColours)) +
        guides(fill = guide_legend(override.aes = list(shape = 21, size = 4, colour = "black")))
    } else if (input$volcanoPointBorder > 0) {
      volcanoStatic <- volcanoStatic +
        geom_point(
          aes(fill = Status),
          size = as.numeric(input$dotSizeVolcano),
          alpha = as.numeric(input$alphaVolcano),
          pch = 21,
          stroke = input$volcanoPointBorder
        )
      volcanoStatic <- volcanoStatic +
        scale_fill_manual(breaks = names(volcanoColours), values = as.character(volcanoColours))
      volcanoStatic <- volcanoStatic +
        guides(fill = guide_legend(override.aes = list(shape = 21, size = 4, stroke = input$volcanoPointBorder)))
    } else if (input$volcanoPointBorder == 0) {
      volcanoStatic <- volcanoStatic +
        geom_point(
          aes(colour = Status),
          size = as.numeric(input$dotSizeVolcano) * 0.8,
          alpha = as.numeric(input$alphaVolcano),
          pch = 19
        )
      volcanoStatic <- volcanoStatic +
        scale_colour_manual(breaks = names(volcanoColours), values = as.character(volcanoColours))
      volcanoStatic <- volcanoStatic + guides(colour = guide_legend(override.aes = list(shape = 19, size = 4)))
    }
    if (input$volcanoShowGenes) {
      volcanoStatic <- volcanoStatic +
        geom_label_repel(
          data = labelled_rows,
          aes(label = Label, colour = Status),
          force = 3,
          nudge_y = as.numeric(input$geneLabelNudgeVolcanoY) / 10,
          nudge_x = as.numeric(input$geneLabelNudgeVolcanoX) / 10,
          size = (input$geneLabelSizeVolcano / 3),
          max.overlaps = input$volcanoLabelMaxOverlap,
          fontface = "bold",
          show.legend = F
        ) +
        scale_colour_manual(breaks = names(volcanoColours), values = as.character(volcanoColours))
    }
    # n = for the top-left/top-right quadrants: features past both the LFC and
    # significance thresholds, from the unclipped values (so Highlight/Imputed
    # relabelling of Status doesn't change the count).
    if (isTRUE(input$volcanoShowCounts)) {
      lfcThr <- as.numeric(input$lfcVolcano)
      isSig <- !is.na(volcanoTable$log10p_full) & volcanoTable$log10p_full >= volcano_y_threshold()
      nUp <- sum(isSig & volcanoTable$log2Ratio_full >= lfcThr, na.rm = TRUE)
      nDown <- sum(isSig & volcanoTable$log2Ratio_full <= -lfcThr, na.rm = TRUE)
      # Positioned in data units (log2 FC, y-axis scale); the scales above
      # already extend to include these positions.
      countsX <- as.numeric(input$volcanoCountsX)
      countsY <- as.numeric(input$volcanoCountsY)
      volcanoStatic <- volcanoStatic +
        annotate(
          "text",
          x = c(-countsX, countsX),
          y = countsY,
          label = paste0("n = ", c(nDown, nUp)),
          size = as.numeric(input$volcanoCountsSize) / ggplot2::.pt,
          fontface = "bold"
        )
    }
    volcanoStatic <- volcanoStatic +
      labs(
        x = "Log2 Fold Change",
        y = volcano_y_label(),
        fill = "Significance"
      )

    if (!input$showAxesVolcano) {
      volcanoStatic <- volcanoStatic +
        theme(
          axis.line = element_blank(),
          axis.text.x = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks = element_blank(),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          panel.border = element_blank()
        )
    }
    if (!input$showLinesVolcano) {
      volcanoStatic <- volcanoStatic +
        theme(
          panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank()
        )
    }
    figuresDataReactive$volcanoStaticLabels <- new.env()
    figuresDataReactive$volcanoStatic <- repel_capture(volcanoStatic, figuresDataReactive$volcanoStaticLabels)

    volcanoPlotly <- plot_ly(
      data = volcanoTableFull,
      x = ~log2Ratio,
      y = ~log10p,
      type = "scattergl",
      mode = "markers",
      color = ~Status,
      colors = volcanoColours,
      text = ~hover_text,
      width = input$figWidthVolcano,
      height = input$figHeightVolcano,
      hovertemplate = paste(
        "%{text}<br>",
        "log2FC: %{x:.2f}<br>",
        paste0(if (volcano_score_mode()) volcanoScoreCol else "-log10(p)", ": %{y:.2f}<br>"),
        "<extra></extra>"
      ),
      marker = list(
        size = input$dotSizeVolcano * 2,
        color = "fill_colour",
        line = list(
          color = "black",
          width = input$volcanoPointBorder
        )
      )
    )
    figuresDataReactive$volcanoPlotly <- volcanoPlotly

    output$dlTable_volcano <- downloadHandler(
      filename = function() {
        generate_filename(
          base_name = paste0(input$filename_volcano, "_Results"),
          design_name = NULL,
          extension = "xlsx"
        )
      },
      content = function(file) {
        export_excel_standard(
          df = export_features(volcanoTable),
          filename = file,
          sheet_name = "Volcano Results",
          table_name = "VolcanoResults"
        )
      }
    )
  }
)

# Insert the features' label after feature_id when it says more than the id
# (proteomics); returns the table plus its display colname (or NULL).
volcano_label_col <- function(df) {
  label <- table_labels(df$feature_id)
  if (identical(label, as.character(df$feature_id))) {
    return(list(df = df, colname = NULL))
  }
  list(df = tibble::add_column(df, label = label, .after = "feature_id"), colname = "Label")
}

output$volcanoBrushTable <- renderDataTable({
  req(figuresDataReactive$volcanoTableFull)
  volcanoTableFull <- figuresDataReactive$volcanoTableFull
  # Score column alongside a p-value axis (on the score axis log10p IS the score)
  scoreCols <- if (volcano_score_mode()) character(0) else intersect(volcanoScoreSel, colnames(volcanoTableFull))
  volcanoTableFull2 <- volcanoTableFull %>%
    dplyr::select(
      feature_id,
      description,
      log2Ratio,
      log2Ratio_full,
      log10p,
      log10p_full,
      dplyr::all_of(scoreCols),
      Status
    )
  # Proteomics: the label next to the feature_id
  gene_cols <- volcano_label_col(volcanoTableFull2)
  volcanoTableFull2 <- gene_cols$df
  yName <- if (volcano_score_mode()) volcanoScoreCol else "-Log10p"

  DT::datatable(
    data = brushedPoints(volcanoTableFull2, input$volcanoBrush),
    colnames = c(
      "Feature name",
      gene_cols$colname,
      "Description",
      "Log2 Ratio (plot)",
      "Log2 Ratio (full)",
      paste(yName, "(plot)"),
      paste(yName, "(full)"),
      scoreCols,
      "Status"
    ),
    filter = "top",
    caption = "Click and drag over dots on the volcano plot to see those features in this table.",
    rownames = F
  ) %>%
    DT::formatSignif(c("log2Ratio", "log2Ratio_full", "log10p", "log10p_full", scoreCols), digits = 3) %>%
    DT::formatStyle(columns = colnames(.$x$data), `font-size` = "14px") %>%
    DT::formatStyle(
      columns = c("log2Ratio", "log2Ratio_full"),
      color = styleInterval(cuts = 0, values = c("blue", "darkorange")),
      fontWeight = "bold"
    ) %>%
    DT::formatStyle(
      columns = c("log10p", "log10p_full"),
      color = styleInterval(cuts = volcano_y_threshold(), values = c("black", "green")),
      fontWeight = "bold"
    ) %>%
    DT::formatStyle(
      columns = "Status",
      color = styleEqual(
        levels = names(volcanoResultsList()$volcanoColours),
        values = as.character(volcanoResultsList()$volcanoColours)
      ),
      fontWeight = "bold"
    )
})

output$MABrushTable <- renderDataTable({
  req(figuresDataReactive$volcanoTableFull)
  volcanoTableFull <- figuresDataReactive$volcanoTableFull
  scoreCols <- if (volcano_score_mode()) character(0) else intersect(volcanoScoreSel, colnames(volcanoTableFull))
  volcanoTableFullMA <- volcanoTableFull %>%
    dplyr::select(feature_id, description, log2Ratio_full, Log2_Mean, log10p_full, dplyr::all_of(scoreCols), Status)
  gene_cols <- volcano_label_col(volcanoTableFullMA)
  volcanoTableFullMA <- gene_cols$df
  yName <- if (volcano_score_mode()) volcanoScoreCol else "-Log10p"

  DT::datatable(
    data = brushedPoints(volcanoTableFullMA, input$MABrush),
    colnames = c(
      "Feature name",
      gene_cols$colname,
      "Description",
      "Log2 Ratio",
      "Log2 Mean",
      yName,
      scoreCols,
      "Status"
    ),
    filter = "top",
    caption = "Click and drag over dots on the volcano plot to see those features in this table.",
    rownames = F
  ) %>%
    DT::formatSignif(c("log2Ratio_full", "log10p_full", "Log2_Mean", scoreCols), digits = 3) %>%
    DT::formatStyle(columns = colnames(.$x$data), `font-size` = "14px") %>%
    DT::formatStyle(
      columns = c("log2Ratio_full"),
      color = styleInterval(cuts = 0, values = c("blue", "darkorange")),
      fontWeight = "bold"
    ) %>%
    DT::formatStyle(
      columns = c("log10p_full"),
      color = styleInterval(cuts = volcano_y_threshold(), values = c("black", "green")),
      fontWeight = "bold"
    ) %>%
    DT::formatStyle(
      columns = "Status",
      color = styleEqual(
        levels = names(volcanoResultsList()$volcanoColours),
        values = as.character(volcanoResultsList()$volcanoColours)
      ),
      fontWeight = "bold"
    )
})
output$volcanoStatic <- renderPlot(
  {
    req(!is.null(figuresDataReactive$volcanoStatic))
    figuresDataReactive$volcanoStatic
  },
  width = function() {
    as.numeric(input$figWidthVolcano)
  },
  height = function() {
    as.numeric(input$figHeightVolcano)
  }
)
output$volcanoPlotly <- renderPlotly({
  req(!is.null(figuresDataReactive$volcanoPlotly))
  volcanoPlotly <- figuresDataReactive$volcanoPlotly
  plotly::config(
    volcanoPlotly,
    displaylogo = FALSE,
    displayModeBar = TRUE,
    modeBarButtonsToRemove = c("toImage", "select2d", "lasso2d")
  )
})
# Download button for the plot
# Download button for the plot
output$dlPlot_volcano <- downloadHandler(
  filename = function() {
    generate_filename(
      base_name = "volcano",
      design_name = input$filename_volcano,
      extension = tolower(input$downloadFormatVolcano)
    )
  },
  content = function(file) {
    export_plot_standard(
      # The labels the screen drew, on a canvas of the screen's size (72 px/in)
      plot_object = repel_as_drawn(figuresDataReactive$volcanoStatic, figuresDataReactive$volcanoStaticLabels),
      filename = file,
      format = input$downloadFormatVolcano,
      dpi = input$dpiVolcano,
      width = as.numeric(input$figWidthVolcano) / 72,
      height = as.numeric(input$figHeightVolcano) / 72
    )
  }
)

output$MAPlot <- renderPlot(
  {
    req(!is.null(figuresDataReactive$volcanoMA))
    figuresDataReactive$volcanoMA
  },
  height = function() as.numeric(input$figHeightVolcano) / 1.5,
  width = function() as.numeric(input$figWidthVolcano) * 1.2
)
output$dlPlot_MA <- downloadHandler(
  filename = function() {
    generate_filename(
      base_name = paste0(input$filename_volcano, "_MA"),
      design_name = NULL,
      extension = tolower(input$downloadFormatVolcano)
    )
  },
  content = function(file) {
    export_plot_standard(
      # As drawn on screen: The labels it drew, at its size (72 px/in)
      plot_object = repel_as_drawn(figuresDataReactive$volcanoMA, figuresDataReactive$volcanoMALabels),
      filename = file,
      format = tolower(input$downloadFormatVolcano),
      width = as.numeric(input$figWidthVolcano) * 1.2 / 72,
      height = as.numeric(input$figHeightVolcano) / 1.5 / 72,
      dpi = as.numeric(input$dpiVolcano)
    )
  }
)
