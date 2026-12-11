# -----------------------------------------------------------------------------
# Several uploaded .h5ad files compared in Multi DE (helper-app.R): the
# landing page takes more than one file, Multi DE's Data Selection tab adds
# more and refuses a file without contrasts, and the Multi DE tabs render.
# exploreDE(c(...)) does the same with launch files (test-ui-launch.R).
# -----------------------------------------------------------------------------

test_that("the contrasts of several uploaded files are compared in Multi DE", {
  skip_if_not_installed("anndataR")
  dir <- withr::local_tempdir()
  design1 <- toy_h5ad(dir, "design1", seed = 1)
  design2 <- toy_h5ad(dir, "design2", seed = 2)
  design3 <- toy_h5ad(dir, "design3", seed = 3)
  counts_only <- file.path(dir, "counts_only.h5ad")
  p <- make_toy_pieces()
  build_explore_h5ad(p$counts, out = counts_only, omics = "rnaseq", coldata = p$coldata)
  own <- c("control_vs_treated", "treated_vs_control")

  app <- app_session("multi-upload")
  app$upload_file(uploadH5ad = c(design1, design2), timeout_ = 180e3)
  app$wait_for_value(output = "settingsTable", timeout = 180e3)
  app$wait_for_idle()
  expect_true("multiDataSelectionTab" %in% app_menu_tabs(app))

  app_open_tab(app, "multiDataSelectionTab")
  # With several files, the first file's contrasts are named by it too
  two <- c(paste0("design1_", own), paste0("design2_", own))
  expect_setequal(multi_datasets_when(app, two), two)

  app$upload_file(multiUploadH5ad = design3, timeout_ = 180e3)
  app$wait_for_idle()
  three <- c(two, paste0("design3_", own))
  expect_setequal(multi_datasets_when(app, three), three)

  # A file without contrasts adds nothing
  app$upload_file(multiUploadH5ad = counts_only, timeout_ = 180e3)
  app$wait_for_idle()
  expect_setequal(multi_datasets(app), three)
  expect_identical(app_output_errors(app), character(0))

  multi_tabs <- setdiff(grep("^multi", app_menu_tabs(app), value = TRUE), "multiDataSelectionTab")
  expect_true(length(multi_tabs) > 0)
  for (tab in multi_tabs) {
    app_open_tab(app, tab)
    expect_identical(app_output_errors(app), character(0), label = paste("R errors on", tab))
  }
  expect_true(app$get_js("Shiny.shinyapp.isConnected()"))
})

# The same contrast loaded twice gives identical tile columns; ComplexHeatmap
# cannot cluster those ("invalid 'yscale' in viewport").
test_that("DE Tile Plots draw the same contrast loaded twice", {
  skip_if_not_installed("anndataR")
  dir <- withr::local_tempdir()
  dds <- make_toy_dds(n_genes = 80, seed = 1)
  one <- file.path(dir, "one.h5ad")
  build_explore_h5ad(
    dds,
    out = one,
    omics = "rnaseq",
    de = list(treated_vs_control = DESeq2::results(dds, contrast = c("condition", "treated", "control"))),
    organism = "Homo sapiens"
  )
  copy <- file.path(dir, "copy.h5ad")
  file.copy(one, copy)

  app <- app_session("multi-tile-identical")
  app$upload_file(uploadH5ad = c(one, copy), timeout_ = 180e3)
  app$wait_for_value(output = "settingsTable", timeout = 180e3)
  app$wait_for_idle()
  app_open_tab(app, "multiDataSelectionTab")
  both <- c("one_treated_vs_control", "copy_treated_vs_control")
  expect_setequal(multi_datasets_when(app, both), both)

  app_open_tab(app, "multiTilePlotTab")
  expect_identical(app_output_errors(app), character(0))
  expect_false(is.null(app$get_value(output = "TopNTileMap")$src))
})

# An .rds is opened with readRDS(), which can run code: uploads take .h5ad only.
test_that("an uploaded .rds is refused, on the landing page and in Multi DE", {
  skip_if_not_installed("anndataR")
  rds <- file.path(withr::local_tempdir(), "deResult.rds")
  file.copy(system.file("examples", "genomics", "deResult.rds", package = "exploreDE"), rds)
  app <- app_session("upload-rds")
  app$upload_file(uploadH5ad = rds, timeout_ = 180e3)
  app$wait_for_idle()
  expect_identical(app_menu_tabs(app), "landingTab")

  design1 <- toy_h5ad(withr::local_tempdir(), "design1", seed = 1)
  app$upload_file(uploadH5ad = design1, timeout_ = 180e3)
  app$wait_for_value(output = "settingsTable", timeout = 180e3)
  app$wait_for_idle()
  app_open_tab(app, "multiDataSelectionTab")
  before <- multi_datasets(app)
  app$upload_file(multiUploadH5ad = rds, timeout_ = 180e3)
  app$wait_for_idle()
  expect_setequal(multi_datasets(app), before)
})

# Files holding several methods for one pair of groups (build_explore_h5ad(
# contrasts =)): The contrasts are chosen by file, pair, and method; the table
# and the colour list show labels, while the keys (input ids, sessions) stay.
test_that("Multi DE contrasts are chosen by file and method, and shown by label", {
  skip_if_not_installed("anndataR")
  dir <- withr::local_tempdir()
  dds <- make_toy_dds(n_genes = 80, seed = 1)
  res <- DESeq2::results(dds, contrast = c("condition", "treated", "control"))
  pair <- function(model) list(factor = "condition", test = "treated", reference = "control", model = model)
  a <- file.path(dir, "o1_runA_x.h5ad")
  build_explore_h5ad(
    dds,
    out = a,
    omics = "rnaseq",
    de = list(tc_wald = res, tc_lrt = res),
    contrasts = list(tc_wald = pair("Wald"), tc_lrt = pair("LRT")),
    organism = "Homo sapiens"
  )
  b <- file.path(dir, "o1_runB_x.h5ad")
  file.copy(a, b)
  keys <- c(paste0("o1_runA_x_", c("tc_lrt", "tc_wald")), paste0("o1_runB_x_", c("tc_lrt", "tc_wald")))

  app <- app_session("multi-pick")
  app$upload_file(uploadH5ad = c(a, b), timeout_ = 180e3)
  app$wait_for_value(output = "settingsTable", timeout = 180e3)
  app$wait_for_idle()
  app_open_tab(app, "multiDataSelectionTab")
  expect_setequal(multi_datasets_when(app, keys), keys)

  # The table: One name per row, with file, contrast, and method; searchable
  headers <- function() {
    unlist(app$get_js(
      # The first table's header: Scrolling sideways, DataTables draws a second, hidden one
      "Array.from(document.querySelector('#multiSelectedDatasetsTable table').querySelectorAll('thead tr:first-child th')).map(th => th.innerText.trim())"
    ))
  }
  names_shown <- function() {
    unlist(app$get_js(
      "Array.from(document.querySelectorAll('#multiSelectedDatasetsTable tbody tr td:first-child')).map(td => td.innerText)"
    ))
  }
  app_wait_for(app, function() "Method" %in% headers())
  expect_identical(headers(), c("Name", "File", "Contrast", "Method"))
  expect_true(app$get_js("!!document.querySelector('#multiSelectedDatasetsTable .dataTables_filter input')"))
  expect_true("runA · treated vs control · LRT" %in% names_shown())
  # The colour list shows labels too
  colour_labels <- unlist(app$get_js(
    "Array.from(document.querySelectorAll('#multiColourPickerUI label')).map(l => l.innerText.trim())"
  ))
  expect_true("runB · treated vs control · Wald" %in% colour_labels)

  # Wald only, every file: The method drops out of the labels
  app_wait_for(app, function() isTRUE(app$get_js("!!document.getElementById('multiPickMethod')")))
  app$set_inputs(multiPickMethod = "Wald")
  app$click("multiPickApply")
  wald <- keys[grepl("wald$", keys)]
  expect_identical(multi_datasets_when(app, wald), wald)
  app_wait_for(app, function() length(names_shown()) == 2L)
  dt_rows <- app$get_js("$('#multiSelectedDatasetsTable table.dataTable').DataTable().rows().count()")
  expect_identical(as.integer(dt_rows), 2L)
  expect_setequal(names_shown(), c("runA · treated vs control", "runB · treated vs control"))

  # Empty boxes bring every contrast back, the ones shown first
  app$set_inputs(multiPickMethod = character(0))
  app$click("multiPickApply")
  all_back <- multi_datasets_when(app, keys)
  expect_identical(all_back[1:2], wald)

  # A new name is a label: The keys stay
  app$wait_for_value(input = "multiRename_1", timeout = 60e3)
  app$set_inputs(multiRename_1 = "Mine")
  app$click("multiUpdateNames")
  app_wait_for(app, function() "Mine" %in% names_shown())
  expect_identical(multi_datasets(app), all_back)

  for (tab in setdiff(grep("^multi", app_menu_tabs(app), value = TRUE), "multiDataSelectionTab")) {
    app_open_tab(app, tab)
    expect_identical(app_output_errors(app), character(0), label = paste("R errors on", tab))
  }
})
