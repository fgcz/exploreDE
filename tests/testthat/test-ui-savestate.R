# -----------------------------------------------------------------------------
# Save / Load Session (helper-app.R) of a proteomics dataset, and of a dataset
# with Multi DE contrasts. Saving and restoring on the demo is in
# test-ui-demo-explore.R.
# -----------------------------------------------------------------------------

test_that("a session of a proteomics dataset is saved", {
  f <- system.file("examples", "proteomics", "SummarizedExperiment.rds", package = "exploreDE")
  app <- app_session("save-proteomics", options = list(exploreDE.file = f))
  app$wait_for_value(output = "settingsTable", timeout = 180e3)
  app$wait_for_idle()

  # "Label features by" is one setting: chosen on one tab, every tab has it
  app_open_tab(app, "boxplotTab")
  app$wait_for_js("$('#fb_label_by_boxplot input').length > 0")
  expect_identical(app$get_value(input = "fb_label_by_boxplot"), "protein_Id")
  app$set_inputs(fb_label_by_boxplot = "feature_id")
  app$wait_for_idle()
  expect_identical(app$get_value(input = "fb_label_by_volcano"), "feature_id")
  expect_identical(app$get_value(input = "fb_label_by_heatmap"), "feature_id")
  expect_identical(app_output_errors(app), character(0))

  app_open_tab(app, "saveStateTab")
  app$wait_for_js("!!$('#download_state_json').attr('href')")
  saved <- jsonlite::fromJSON(app$get_download("download_state_json"))
  expect_identical(saved$meta$fingerprint$omics, "proteomics")
  expect_identical(saved$inputs$fb_label_by_boxplot, "feature_id")
  expect_true(app$get_js("Shiny.shinyapp.isConnected()"))
})

test_that("restoring a session brings back the loaded dataset's own contrast in Multi DE", {
  skip_if_not_installed("anndataR")
  dir <- withr::local_tempdir()
  dds <- make_toy_dds(n_genes = 80, seed = 1)
  main <- file.path(dir, "main.h5ad")
  build_explore_h5ad(
    dds,
    out = main,
    omics = "rnaseq",
    de = list(treated_vs_control = DESeq2::results(dds, contrast = c("condition", "treated", "control"))),
    organism = "Homo sapiens"
  )
  other <- file.path(dir, "B.h5ad")
  file.copy(main, other)

  # The saving session is closed (local()) before the restoring one opens, as
  # when a user saves, closes the app and comes back later.
  saved <- local({
    app <- app_session("save-own-contrast")
    app$upload_file(uploadH5ad = main, timeout_ = 180e3)
    app$wait_for_value(output = "settingsTable", timeout = 180e3)
    app$wait_for_idle()
    app_open_tab(app, "multiDataSelectionTab")
    app$upload_file(multiUploadH5ad = other, timeout_ = 180e3)
    app$wait_for_idle()
    both <- c("main_treated_vs_control", "B_treated_vs_control")
    expect_setequal(multi_datasets_when(app, both), both)
    app_open_tab(app, "saveStateTab")
    app$wait_for_js("!!$('#download_state_json').attr('href')")
    app$get_download("download_state_json")
  })

  fresh <- app_session("restore-own-contrast")
  fresh$upload_file(uploadH5ad = main, timeout_ = 180e3)
  fresh$wait_for_value(output = "settingsTable", timeout = 180e3)
  fresh$wait_for_idle()
  app_open_tab(fresh, "saveStateTab")
  fresh$upload_file(load_state_file = saved)
  fresh$wait_for_idle()
  status <- fresh$get_value(output = "load_state_status")
  expect_match(status, "1 of 2 datasets restored", fixed = TRUE)
  expect_match(status, "add B again", fixed = TRUE)
  app_open_tab(fresh, "multiDataSelectionTab")
  # Restored under the name it was saved with
  expect_identical(multi_datasets(fresh), "main_treated_vs_control")
})
