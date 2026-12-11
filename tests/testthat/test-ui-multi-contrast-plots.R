# -----------------------------------------------------------------------------
# Multi DE Contrast Scatter and Dot Plot tabs, on a SAINTexpress result from
# pStore (workunit 355373, five baits; avgAbd for the ProHits-Viz encoding),
# opened as a launch file. Skips when pStore cannot be reached.
# -----------------------------------------------------------------------------

saint_rds <- local({
  path <- NULL
  function() {
    if (is.null(path)) {
      f <- file.path(tempdir(), "wu355373.rds")
      ok <- tryCatch(
        {
          utils::download.file(fixture_specs$proteomics_saint_pooled$url, f, mode = "wb", quiet = TRUE)
          TRUE
        },
        error = function(e) FALSE
      )
      if (!ok) {
        skip("Workunit 355373 is not reachable on pStore")
      }
      path <<- f
    }
    path
  }
})

test_that("Contrast Scatter and Dot Plot draw a SAINTexpress result", {
  skip_if_not_installed("anndataR")
  app <- app_session("multi-contrast-plots", options = list(exploreDE.file = saint_rds()))
  app$wait_for_value(output = "settingsTable", timeout = 180e3)
  app$wait_for_idle()
  expect_true(all(c("multiScatterTab", "multiDotTab") %in% app_menu_tabs(app)))
  plot_src <- function(id) app$get_value(output = id)$src

  # Scatter: the first two contrasts, then with features in one contrast only
  app_open_tab(app, "multiScatterTab")
  app_wait_for(app, function() !is.null(plot_src("multiScatterPlot")))
  expect_identical(app_output_errors(app), character(0))
  rows <- function() app$get_js("$('#multiScatterTable table.dataTable').DataTable().rows().count()")
  app_wait_for(app, function() isTRUE(rows() > 0))
  left_out <- rows()
  app$set_inputs(multiScatterKeepMissing = TRUE, multiScatterColourBy = "fdr")
  app_wait_for(app, function() isTRUE(rows() > left_out))
  expect_gt(rows(), left_out)
  app$set_inputs(multiScatterY = "PPE4_wt", multiScatterGenesText = "A0QNF5")
  app$wait_for_idle()
  expect_identical(app_output_errors(app), character(0))

  # Own class colours and FDR palette draw
  src_before <- plot_src("multiScatterPlot")
  app$set_inputs(multiScatterColBoth = "#FF0000", multiScatterFdrPalette = "Blues", multiScatterFdrReverse = TRUE)
  app_wait_for(app, function() !identical(plot_src("multiScatterPlot"), src_before))
  expect_identical(app_output_errors(app), character(0))

  # Click and drag: The brushed features are labelled and listed; "Keep" adds
  # them to the paste box, "Clear" empties it
  brushed_rows <- function() {
    app$get_js(
      "$('#multiScatterBrushTable table.dataTable').length ? $('#multiScatterBrushTable table.dataTable').DataTable().rows().count() : 0"
    )
  }
  app$set_inputs(
    multiScatterBrush = list(
      xmin = 1,
      xmax = 100,
      ymin = -100,
      ymax = 100,
      direction = "xy",
      mapping = list(x = "x", y = "y")
    ),
    allow_no_input_binding_ = TRUE
  )
  app_wait_for(app, function() isTRUE(brushed_rows() > 0))
  n_brushed <- brushed_rows()
  expect_gt(n_brushed, 0)
  # A brush set as an input is cleared when the plot redraws (the browser has
  # no brush of its own), so send it again with the click
  app$run_js(paste(
    "Shiny.setInputValue('multiScatterBrush', {xmin: 1, xmax: 100, ymin: -100, ymax: 100, direction: 'xy',",
    "mapping: {x: 'x', y: 'y'}}); $('#multiScatterKeepBrushed').click();"
  ))
  # Text inputs are debounced: Wait for the box to take the brushed ids
  app_wait_for(app, function() grepl("\n", app$get_value(input = "multiScatterGenesText"), fixed = TRUE))
  kept <- strsplit(app$get_value(input = "multiScatterGenesText"), "\n")[[1]]
  expect_identical(kept[[1]], "A0QNF5")
  expect_gte(length(kept), n_brushed)
  # The download draws the labels the screen drew
  app_open_subtab(app, "multiScatterTab", "Download")
  app$set_inputs(multiScatterDlFormat = "PNG", multiScatterDlDPI = "72")
  app_wait_download(app, "multiScatterDlPlot")
  expect_gt(
    file.size(app$get_download("multiScatterDlPlot", filename = file.path(tempdir(), "scatter-brushed-download.png"))),
    0
  )
  app$click("multiScatterClearLabels")
  app_wait_for(app, function() identical(app$get_value(input = "multiScatterGenesText"), ""))
  expect_identical(app$get_value(input = "multiScatterGenesText"), "")
  expect_identical(app_output_errors(app), character(0))

  # Interactive: A point per feature, each with hover text
  app$run_js("$('#multiScatterPlot').closest('.box').find('a[data-toggle=\"tab\"]:contains(\"Interactive\")').click()")
  n_points <- function() {
    app$get_js(
      "(function () { var g = document.getElementById('multiScatterPlotly'); return g && g.data ? g.data.reduce(function (n, t) { return n + (t.text ? t.text.length : 0); }, 0) : 0; })()"
    )
  }
  app_wait_for(app, function() isTRUE(n_points() > 0))
  expect_identical(as.integer(n_points()), as.integer(rows()))
  hover <- app$get_js("document.getElementById('multiScatterPlotly').data[0].text[0]")
  expect_match(hover, "<br>.*FDR", perl = TRUE)
  expect_identical(app_output_errors(app), character(0))

  # Dot plot: ProHits-Viz encoding offered and on, then off; a list of features
  app_open_tab(app, "multiDotTab")
  app_wait_for(app, function() !is.null(plot_src("multiDotPlot")))
  expect_true(isTRUE(app$get_value(input = "multiDotProhits")))
  app$set_inputs(multiDotProhits = FALSE, multiDotClusterCols = TRUE)
  app$wait_for_idle()
  expect_identical(app_output_errors(app), character(0))
  # Border and grid lines: Off, rows only, own colours
  src_before <- plot_src("multiDotPlot")
  app$set_inputs(multiDotBorder = FALSE, multiDotGrid = "none")
  app_wait_for(app, function() !identical(plot_src("multiDotPlot"), src_before))
  app$set_inputs(multiDotBorder = TRUE, multiDotBorderWidth = 2, multiDotGrid = "rows", multiDotRatioHigh = "#FF8800")
  app$wait_for_idle()
  expect_identical(app_output_errors(app), character(0))
  app$set_inputs(multiDotSource = "custom")
  app$set_inputs(multiDotGenesText = "A0QNE5 A0QNE9 A0QNF2 A0QNF5")
  app$wait_for_idle()
  expect_identical(app_output_errors(app), character(0))
  expect_false(is.null(plot_src("multiDotPlot")))
  expect_true(app$get_js("Shiny.shinyapp.isConnected()"))
})

test_that("DE Tile Plots default to FDR when a chosen contrast has no raw p-values", {
  skip_if_not_installed("anndataR")
  p <- apms_pieces()
  f <- build_apms(p, contrasts = p$contrasts)
  app <- app_session("multi-tile-saint", options = list(exploreDE.file = f))
  app$wait_for_value(output = "settingsTable", timeout = 180e3)
  app$wait_for_idle()
  app_open_tab(app, "multiTilePlotTab")
  # lm and limma have raw p-values, SAINTexpress has none: FDR, so all are judged alike
  app_wait_for(app, function() identical(app$get_value(input = "pTypeTile"), "FDR"))
  expect_identical(app$get_value(input = "pTypeTile"), "FDR")
  note <- function() app$get_js("$('#pTypeTileNote').text()")
  expect_identical(note(), "")
  # Raw anyway: The note names the SAINT contrast, judged on its FDR
  app$set_inputs(pTypeTile = "Raw")
  app_wait_for(app, function() grepl("SAINT", note()))
  expect_match(note(), "judged on FDR", fixed = TRUE)
  expect_identical(app_output_errors(app), character(0))
})
