# -----------------------------------------------------------------------------
# Multi DE Bubble plot on an uploaded .h5ad whose two contrasts carry ORA and
# GSEA results without the geneName, GeneRatio or qvalue columns of SUSHI's
# clusterProfiler objects (helper-app.R, helper-h5ad.R).
# -----------------------------------------------------------------------------

test_that("the Multi DE Bubble table shows pathway results without optional columns", {
  skip_if_not_installed("anndataR")
  skip_if_not_installed("DOSE")
  dds <- make_toy_dds(n_genes = 80)
  h5ad <- withr::local_tempfile(fileext = ".h5ad")
  enrichment <- list(
    ora = list(BP = list(upGenes = .mini_cp("enrichResult", 3))),
    gsea = list(BP = .mini_cp("gseaResult", 3))
  )
  build_explore_h5ad(
    dds,
    out = h5ad,
    omics = "rnaseq",
    de = list(
      control_vs_treated = DESeq2::results(dds, contrast = c("condition", "control", "treated")),
      treated_vs_control = DESeq2::results(dds, contrast = c("condition", "treated", "control"))
    ),
    pathways = list(control_vs_treated = enrichment, treated_vs_control = enrichment),
    organism = "Homo sapiens"
  )

  app <- app_session("multi-bubble")
  app$upload_file(uploadH5ad = h5ad)
  app$wait_for_value(output = "settingsTable", timeout = 180e3)
  app$wait_for_idle()
  app_open_tab(app, "multiUpsetPlotTab")
  app_open_tab(app, "multiBubbleTab")
  rows <- function() app$get_js("document.querySelectorAll('#BubbleTable tbody tr').length")

  app$set_inputs(dataToBubble = "ORA")
  app$wait_for_idle(duration = 1500)
  expect_gt(rows(), 0)

  app$set_inputs(dataToBubble = "GSEA")
  app$wait_for_idle(duration = 1500)
  expect_gt(rows(), 0)
  expect_identical(app_output_errors(app), character(0))
  expect_true(app$get_js("Shiny.shinyapp.isConnected()"))
})
