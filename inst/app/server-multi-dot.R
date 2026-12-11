# Multi DE: Dot Plot. A ProHits-Viz-style dot per feature and contrast
# (R/multi_contrast_plots.R builds the table, the order, and the plot).

multiDotFigure <- reactiveVal(NULL)

# The ProHits-Viz encoding needs an abundance (SAINTexpress avgAbd) in every
# contrast shown; otherwise the plot uses log2 ratio and FDR.
multiDotHasAbundance <- reactive(multi_has_abundance(multiDeReactive$results))

output$multiDotProhitsUI <- renderUI({
  if (!multiDotHasAbundance()) {
    return(helpText("Fill: log2 ratio; size: -log10 FDR. (The ProHits-Viz encoding needs SAINTexpress avgAbd.)"))
  }
  checkboxInput(
    inputId = "multiDotProhits",
    label = "ProHits-Viz encoding (abundance)",
    value = isolate(input$multiDotProhits) %||% TRUE
  )
})
outputOptions(output, "multiDotProhitsUI", suspendWhenHidden = FALSE)

multiDotProhits <- reactive(multiDotHasAbundance() && isTRUE(input$multiDotProhits %||% TRUE))

# Every feature of the contrasts shown, for the custom list.
multiDotAllFeatures <- reactive({
  unique(unlist(lapply(multiDeReactive$results, function(r) as.character(r$seqAnno$feature_id))))
})

observeEvent(
  {
    multiDotAllFeatures()
    input$fb_search_by_multiDot
  },
  {
    updateSelectizeInput(
      session,
      "multiDotGenes",
      choices = search_mode_choices(input$fb_search_by_multiDot %||% "feature_id", multiDotAllFeatures()),
      selected = isolate(input$multiDotGenes),
      server = TRUE
    )
  }
)

multiDotTiers <- reactive({
  t <- c(input$multiDotTier1 %||% 0.01, input$multiDotTier2 %||% 0.05)
  t[is.na(t)] <- c(0.01, 0.05)[is.na(t)]
  sort(t)
})

# The features shown, in order.
multiDotFeatures <- reactive({
  results <- multiDeReactive$results
  req(length(results) >= 1)
  if (identical(input$multiDotSource, "custom")) {
    typed <- strsplit(input$multiDotGenesText %||% "", "\\ +|\\/+|\\,+|\n+|\r+|\t+")[[1]]
    ids <- unique(c(input$multiDotGenes, typed))
    ids <- ids[nzchar(ids)]
    if (!length(ids)) {
      return(character())
    }
    ids <- fb_resolve(ids, input$fb_search_by_multiDot %||% "feature_id")
    return(intersect(ids, multiDotAllFeatures()))
  }
  multi_dot_features(
    results,
    n = max(1L, as.integer(input$multiDotN %||% 10L), na.rm = TRUE),
    fdr = if (isTRUE(input$multiDotOnlySig)) multiDotTiers()[2]
  )
})

multiDotTableReactive <- reactive({
  results <- multiDeReactive$results
  feats <- multiDotFeatures()
  validate(need(length(feats) > 0, "No features to show: Choose some, or lower the filters."))
  cap <- input$multiDotCap
  multi_dot_table(
    results,
    feats,
    prohits = multiDotProhits(),
    fdr_tiers = multiDotTiers(),
    abundance_cap = if (is.null(cap) || is.na(cap)) NULL else cap
  )
})

output$multiDotPlot <- renderPlot(
  {
    tab <- multiDotTableReactive()
    validate(need(nrow(tab) > 0, "The contrasts report none of these features."))
    results <- multiDeReactive$results
    feats <- multiDotFeatures()
    ord <- multi_dot_order(
      tab,
      feats,
      names(results),
      cluster_rows = isTRUE(input$multiDotClusterRows),
      cluster_cols = isTRUE(input$multiDotClusterCols)
    )
    p <- multi_dot_plot(
      tab,
      ord,
      contrast_labels = stats::setNames(multiLabel(names(results)), names(results)),
      feature_labels = stats::setNames(label_features(feats, input$fb_label_by_multiDot), feats),
      prohits = multiDotProhits(),
      palette = input$multiDotPalette %||% "Blues",
      max_size = input$multiDotMaxSize %||% 6,
      text_size = input$multiDotTextSize %||% 12,
      border = isTRUE(input$multiDotBorder %||% TRUE),
      border_colours = c(
        input$multiDotBorder1 %||% "#000000",
        input$multiDotBorder2 %||% "#737373",
        input$multiDotBorder3 %||% "#D9D9D9"
      ),
      border_width = input$multiDotBorderWidth %||% 1,
      grid = input$multiDotGrid %||% "both",
      grid_colour = input$multiDotGridColour %||% "#EBEBEB",
      grid_width = input$multiDotGridWidth %||% 0.5,
      ratio_colours = c(
        input$multiDotRatioLow %||% "#2166AC",
        input$multiDotRatioMid %||% "#FFFFFF",
        input$multiDotRatioHigh %||% "#B2182B"
      )
    )
    multiDotFigure(p)
    p
  },
  width = function() as.numeric(input$multiDotWidth %||% 600),
  height = function() as.numeric(input$multiDotHeight %||% 800)
)

output$multiDotDlPlot <- downloadHandler(
  filename = function() {
    generate_filename(
      base_name = input$multiDotDlName,
      design_name = "Multi",
      extension = tolower(input$multiDotDlFormat)
    )
  },
  content = function(file) {
    req(multiDotFigure())
    export_plot_standard(
      plot_object = multiDotFigure(),
      filename = file,
      format = tolower(input$multiDotDlFormat),
      width = as.numeric(input$multiDotWidth) / 75,
      height = as.numeric(input$multiDotHeight) / 75,
      dpi = as.numeric(input$multiDotDlDPI)
    )
  }
)

output$multiDotDlTable <- downloadHandler(
  filename = function() {
    generate_filename(base_name = input$multiDotDlName, design_name = "Multi", extension = "xlsx")
  },
  content = function(file) {
    tab <- multiDotTableReactive()
    out <- data.frame(
      feature_id = tab$feature_id,
      label = label_features(tab$feature_id, input$fb_label_by_multiDot),
      contrast = multiLabel(tab$contrast),
      log2_ratio = tab$log2,
      fdr = tab$fdr,
      abundance = tab$abundance,
      fdr_tier = as.character(tab$tier),
      stringsAsFactors = FALSE
    )
    export_excel_standard(out, file, sheet_name = "DotPlot")
  }
)
