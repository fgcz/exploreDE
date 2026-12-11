# Multi DE: Contrast Scatter. One contrast's log2 ratios against another's,
# per feature (R/multi_contrast_plots.R builds the table and the plot).

multiScatterFigure <- reactiveVal(NULL)

# The contrasts to choose from, shown by label; the first two by default, or
# the ones chosen before when they are still loaded.
observeEvent(multiDeReactive$results, {
  results <- multiDeReactive$results
  req(length(results) >= 2)
  keys <- names(results)
  choices <- stats::setNames(keys, multiLabel(keys))
  keep <- function(id, default) {
    v <- isolate(input[[id]])
    if (!is.null(v) && v %in% keys) v else default
  }
  x <- keep("multiScatterX", keys[[1]])
  y <- keep("multiScatterY", setdiff(keys, x)[[1]])
  # The previous y can be the new default x: Keep the two different.
  if (identical(x, y)) {
    y <- setdiff(keys, x)[[1]]
  }
  updateSelectInput(session, "multiScatterX", choices = choices, selected = x)
  updateSelectInput(session, "multiScatterY", choices = choices, selected = y)
})

# Every feature of the two contrasts, for the label box.
multiScatterFeatures <- reactive({
  results <- multiDeReactive$results
  req(input$multiScatterX %in% names(results), input$multiScatterY %in% names(results))
  unique(c(
    as.character(results[[input$multiScatterX]]$seqAnno$feature_id),
    as.character(results[[input$multiScatterY]]$seqAnno$feature_id)
  ))
})

observeEvent(
  {
    multiScatterFeatures()
    input$fb_search_by_multiScatter
  },
  {
    updateSelectizeInput(
      session,
      "multiScatterGenes",
      choices = search_mode_choices(input$fb_search_by_multiScatter %||% "feature_id", multiScatterFeatures()),
      selected = isolate(input$multiScatterGenes),
      server = TRUE
    )
  }
)

# The features to label, as feature ids.
multiScatterLabelled <- reactive({
  typed <- strsplit(input$multiScatterGenesText %||% "", "\\ +|\\/+|\\,+|\n+|\r+|\t+")[[1]]
  ids <- unique(c(input$multiScatterGenes, typed))
  ids <- ids[nzchar(ids)]
  if (!length(ids)) {
    return(character())
  }
  ids <- fb_resolve(ids, input$fb_search_by_multiScatter %||% "feature_id")
  intersect(ids, multiScatterFeatures())
})

multiScatterTableReactive <- reactive({
  results <- multiDeReactive$results
  x <- input$multiScatterX
  y <- input$multiScatterY
  req(x %in% names(results), y %in% names(results))
  multi_pair_table(
    results[[x]],
    results[[y]],
    fdr = input$multiScatterFDR %||% 0.05,
    lfc = input$multiScatterLFC %||% 0,
    keep_missing = isTRUE(input$multiScatterKeepMissing),
    names_xy = multiLabel(c(x, y))
  )
})

output$multiScatterPlot <- renderPlot(
  {
    tab <- multiScatterTableReactive()
    validate(need(nrow(tab) > 0, "The two contrasts have no features to plot."))
    validate(need(
      input$multiScatterX != input$multiScatterY,
      "Choose two different contrasts."
    ))
    ids <- multiScatterLabelled()
    p <- multi_pair_scatter(
      tab,
      x_lab = multiLabel(input$multiScatterX),
      y_lab = multiLabel(input$multiScatterY),
      colour_by = input$multiScatterColourBy %||% "class",
      labels = if (length(ids)) stats::setNames(label_features(ids, input$fb_label_by_multiScatter), ids),
      point_size = input$multiScatterPointSize %||% 1.5,
      alpha = input$multiScatterAlpha %||% 0.7,
      text_size = input$multiScatterTextSize %||% 12
    )
    multiScatterFigure(p)
    p
  },
  width = function() as.numeric(input$multiScatterWidth %||% 750),
  height = function() as.numeric(input$multiScatterHeight %||% 600)
)

output$multiScatterPlotly <- plotly::renderPlotly({
  tab <- multiScatterTableReactive()
  validate(need(nrow(tab) > 0, "The two contrasts have no features to plot."))
  validate(need(input$multiScatterX != input$multiScatterY, "Choose two different contrasts."))
  ids <- tab$feature_id
  p <- multi_pair_plotly(
    tab,
    x_lab = multiLabel(input$multiScatterX),
    y_lab = multiLabel(input$multiScatterY),
    colour_by = input$multiScatterColourBy %||% "class",
    feature_labels = stats::setNames(label_features(ids, input$fb_label_by_multiScatter), ids),
    point_size = input$multiScatterPointSize %||% 1.5,
    alpha = input$multiScatterAlpha %||% 0.7
  )
  plotly::config(p, displaylogo = FALSE, modeBarButtonsToRemove = c("select2d", "lasso2d")) |>
    plotly::layout(
      width = as.numeric(input$multiScatterWidth %||% 750),
      height = as.numeric(input$multiScatterHeight %||% 600)
    )
})

# The table shown and downloaded: Features with labels and both contrasts' values.
multiScatterOut <- reactive({
  tab <- multiScatterTableReactive()
  lab <- multiLabel(c(input$multiScatterX, input$multiScatterY))
  out <- data.frame(
    feature_id = tab$feature_id,
    label = label_features(tab$feature_id, input$fb_label_by_multiScatter),
    x = tab$x,
    fdr_x = tab$fdr_x,
    y = tab$y,
    fdr_y = tab$fdr_y,
    class = as.character(tab$class),
    in_one_only = !is.na(tab$missing),
    stringsAsFactors = FALSE
  )
  colnames(out)[3:6] <- c(
    paste(lab[1], "log2 ratio"),
    paste(lab[1], "FDR"),
    paste(lab[2], "log2 ratio"),
    paste(lab[2], "FDR")
  )
  out
})

output$multiScatterTable <- DT::renderDataTable(server = FALSE, {
  DT::datatable(
    multiScatterOut(),
    rownames = FALSE,
    filter = "top",
    options = list(pageLength = 10, scrollX = TRUE)
  ) %>%
    DT::formatSignif(columns = 3:6, digits = 3)
})

output$multiScatterDlPlot <- downloadHandler(
  filename = function() {
    generate_filename(
      base_name = input$multiScatterDlName,
      design_name = "Multi",
      extension = tolower(input$multiScatterDlFormat)
    )
  },
  content = function(file) {
    req(multiScatterFigure())
    export_plot_standard(
      plot_object = multiScatterFigure(),
      filename = file,
      format = tolower(input$multiScatterDlFormat),
      width = as.numeric(input$multiScatterWidth) / 75,
      height = as.numeric(input$multiScatterHeight) / 75,
      dpi = as.numeric(input$multiScatterDlDPI)
    )
  }
)

output$multiScatterDlTable <- downloadHandler(
  filename = function() {
    generate_filename(base_name = input$multiScatterDlName, design_name = "Multi", extension = "xlsx")
  },
  content = function(file) {
    export_excel_standard(multiScatterOut(), file, sheet_name = "ContrastScatter")
  }
)
