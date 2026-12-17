# -----------------------------------------------------------------------------
# Volcano downloads (helper-app.R): The volcano and MA plots download at the
# size they are drawn on screen, with the labels the screen drew (ggrepel
# leaves labels out by the canvas, so another size left out others).
# -----------------------------------------------------------------------------

app <- app_session("volcano-download", .local_envir = environment())

test_that("the volcano and MA plots download at the screen's size, with labels on", {
  app_load_demo(app)
  app_open_tab(app, "volcanoTab")
  # A log2FC threshold of 4 labels 724 demo genes, more than the canvas takes.
  # At 0.5 it labelled 4,993: Drawing them took over 60 s on the macOS runner.
  app$set_inputs(lfcVolcano = 4, volcanoLabelAllUp = TRUE, volcanoLabelAllDown = TRUE, volcanoLabelMaxOverlap = 30)
  app$wait_for_idle(duration = 3000)
  app_open_subtab(app, "volcanoTab", "Download")
  app$set_inputs(downloadFormatVolcano = "PNG", dpiVolcano = "72")
  app$wait_for_idle()
  w <- as.numeric(app$get_value(input = "figWidthVolcano"))
  h <- as.numeric(app$get_value(input = "figHeightVolcano"))

  volcano <- app$get_download("dlPlot_volcano")
  expect_equal(dim(png::readPNG(volcano))[1:2], c(h, w))
  ma <- app$get_download("dlPlot_MA")
  expect_equal(dim(png::readPNG(ma))[1:2], round(c(h / 1.5, w * 1.2)))

  # For a look by eye: The screen's image beside the download
  dir <- Sys.getenv("EXPLOREDE_UI_ARTIFACTS")
  if (nzchar(dir)) {
    src <- app$get_js("document.querySelector('#volcanoStatic img').src")
    writeBin(jsonlite::base64_dec(sub("^data:image/png;base64,", "", src)), file.path(dir, "volcano-labels-screen.png"))
    file.copy(volcano, file.path(dir, "volcano-labels-file.png"), overwrite = TRUE)
  }
  expect_identical(app_output_errors(app), character(0))
})
