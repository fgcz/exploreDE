# Multi DE: Contrast Scatter. One contrast's log2 ratios against another's,
# per feature (R/multi_contrast_plots.R builds the table and the plot).

multiScatterFigure <- reactiveVal(NULL)
# The labels the Static plot drew on screen, for the download (repel_capture())
multiScatterDrawn <- reactiveVal(NULL)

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
    fb_update_select(
      "multiScatterGenes",
      fb_choices(
        input$fb_search_by_multiScatter %||% fb_search_default(multiFeatureLabels()),
        multiScatterFeatures(),
        multiFeatureLabels()
      ),
      selected = isolate(input$multiScatterGenes)
    )
  }
)

# The features to label, as feature ids.
multiScatterLabelled <- reactive({
  labels <- multiFeatureLabels()
  ids <- c(fb_resolve(input$multiScatterGenes, labels = labels), fb_resolve_text(input$multiScatterGenesText, labels))
  intersect(ids, multiScatterFeatures())
})

# The features inside the box dragged over the Static plot, labelled at once.
multiScatterBrushed <- reactive({
  brush <- input$multiScatterBrush
  if (is.null(brush)) {
    return(character())
  }
  tab <- multiScatterTableReactive()
  as.character(brushedPoints(tab, brush, xvar = "x", yvar = "y")$feature_id)
})

# "Keep brushed labels": The brushed features join the paste box (as ids, one
# per line), so they stay labelled once the box is cleared or moved, and a
# saved session keeps them.
observeEvent(input$multiScatterKeepBrushed, {
  ids <- setdiff(multiScatterBrushed(), multiScatterLabelled())
  req(length(ids))
  text <- trimws(input$multiScatterGenesText %||% "")
  updateTextAreaInput(session, "multiScatterGenesText", value = paste(c(if (nzchar(text)) text, ids), collapse = "\n"))
  session$resetBrush("multiScatterBrush")
})

observeEvent(input$multiScatterClearLabels, {
  updateTextAreaInput(session, "multiScatterGenesText", value = "")
  updateSelectizeInput(session, "multiScatterGenes", selected = character(0))
  session$resetBrush("multiScatterBrush")
})

# Colours: The four significance classes (both, x only, y only, neither)
multiScatterClassColours <- reactive(c(
  input$multiScatterColBoth %||% "#7B3294",
  input$multiScatterColX %||% "#D95F02",
  input$multiScatterColY %||% "#1B9E77",
  input$multiScatterColNeither %||% "#B3B3B3"
))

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
    ids <- unique(c(multiScatterLabelled(), multiScatterBrushed()))
    p <- multi_pair_scatter(
      tab,
      x_lab = multiLabel(input$multiScatterX),
      y_lab = multiLabel(input$multiScatterY),
      colour_by = input$multiScatterColourBy %||% "class",
      labels = if (length(ids)) stats::setNames(label_features(ids, labels = multiFeatureLabels()), ids),
      point_size = input$multiScatterPointSize %||% 1.5,
      alpha = input$multiScatterAlpha %||% 0.7,
      text_size = input$multiScatterTextSize %||% 12,
      max_overlaps = input$multiScatterLabelMaxOverlap %||% 10,
      class_colours = multiScatterClassColours(),
      fdr_palette = input$multiScatterFdrPalette %||% "Plasma",
      fdr_reverse = isTRUE(input$multiScatterFdrReverse)
    )
    drawn <- new.env()
    p <- repel_capture(p, drawn)
    multiScatterDrawn(drawn)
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
    feature_labels = stats::setNames(label_features(ids, labels = multiFeatureLabels()), ids),
    point_size = input$multiScatterPointSize %||% 1.5,
    alpha = input$multiScatterAlpha %||% 0.7,
    class_colours = multiScatterClassColours(),
    fdr_palette = input$multiScatterFdrPalette %||% "Plasma",
    fdr_reverse = isTRUE(input$multiScatterFdrReverse),
    width = as.numeric(input$multiScatterWidth %||% 750),
    height = as.numeric(input$multiScatterHeight %||% 600)
  )
  plotly::config(p, displaylogo = FALSE, modeBarButtonsToRemove = c("select2d", "lasso2d"))
})

# The table shown and downloaded: Features with labels and both contrasts' values.
multiScatterOut <- reactive({
  tab <- multiScatterTableReactive()
  lab <- multiLabel(c(input$multiScatterX, input$multiScatterY))
  out <- data.frame(
    feature_id = tab$feature_id,
    label = table_labels(tab$feature_id, multiFeatureLabels()),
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

# The brushed features, as in the table below
output$multiScatterBrushTable <- DT::renderDataTable(server = FALSE, {
  brushed <- multiScatterBrushed()
  validate(need(length(brushed) > 0, "Click and drag over points on the plot to see those features here."))
  out <- multiScatterOut()
  DT::datatable(
    out[out$feature_id %in% brushed, , drop = FALSE],
    rownames = FALSE,
    caption = "Features in the box dragged over the plot",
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
      # The labels the screen drew, where it drew them, at the screen's size
      plot_object = repel_as_drawn(multiScatterFigure(), multiScatterDrawn()),
      filename = file,
      format = tolower(input$multiScatterDlFormat),
      width = as.numeric(input$multiScatterWidth) / 72,
      height = as.numeric(input$multiScatterHeight) / 72,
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
