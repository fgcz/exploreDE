# -----------------------------------------------------------------------------
# "Search by" and the bucket (helper-app.R) on a toy peptide dataset with gene
# symbols (two peptides per protein, one gene per protein): The pickers search
# by gene symbol by default and list the symbols, a symbol stands for all its
# peptides, and the bucket shows them in the app-wide label mode, keeping its
# order when the mode changes.
# -----------------------------------------------------------------------------

# The bucket's entries on the Boxplot tab: their text and their feature ids
bucket_chips <- function(app, what = c("text", "id")) {
  js <- if (match.arg(what) == "text") "e.querySelector('span').textContent" else "e.getAttribute('data-rank-id')"
  unlist(app$get_js(sprintf(
    "Array.from(document.querySelectorAll('#fb_keep_boxplot .rank-list-item')).map(e => %s)",
    js
  )))
}

test_that("a peptide dataset is searched by gene symbol, and the bucket follows the label mode", {
  skip_if_not_installed("anndataR")
  pr <- make_toy_prot("peptide")
  set.seed(3)
  n <- nrow(pr$intensities)
  de <- data.frame(row.names = rownames(pr$intensities), log2FC = stats::rnorm(n), pvalue = stats::runif(n), FDR = 0.5)
  path <- file.path(withr::local_tempdir(), "peptides.h5ad")
  build_explore_h5ad(
    pr$intensities,
    out = path,
    omics = "proteomics",
    coldata = pr$coldata,
    rowdata = pr$rowdata,
    de = list(B_vs_A = de),
    feature_level = "peptide"
  )

  app <- app_session("feature-search")
  app$upload_file(uploadH5ad = path, timeout_ = 180e3)
  app$wait_for_value(output = "settingsTable", timeout = 180e3)
  app$wait_for_idle()
  app_open_tab(app, "boxplotTab")
  app$wait_for_js("$('#fb_search_by_boxplot input').length > 0")
  expect_identical(app$get_value(input = "fb_search_by_boxplot"), "gene_name")

  # The picker lists gene symbols
  app$run_js(
    "var s = $('#fb_select_boxplot')[0].selectize; s.focus(); s.setTextboxValue('Gene00'); s.onSearchChange('Gene00');"
  )
  app$wait_for_js("Object.keys($('#fb_select_boxplot')[0].selectize.options).length > 0")
  offered <- unlist(app$get_js("Object.keys($('#fb_select_boxplot')[0].selectize.options)"))
  expect_true(all(grepl("^Gene0[0-9]{2}$", offered)))

  # A gene symbol adds both its peptides, shown by gene symbol and peptide
  app$set_inputs(fb_text_boxplot = "Gene001")
  app$wait_for_idle(duration = 1500)
  ids <- bucket_chips(app, "id")
  expect_length(ids, 2L)
  expect_true(all(startsWith(bucket_chips(app), "Gene001 ")))

  # A new label mode relabels the bucket in place, its order kept
  app$set_inputs(fb_label_by_boxplot = "protein_Id")
  app$wait_for_idle(duration = 1000)
  expect_true(all(startsWith(bucket_chips(app), "P001 ")))
  expect_identical(bucket_chips(app, "id"), ids)
  app$set_inputs(fb_label_by_boxplot = "feature_id")
  app$wait_for_idle(duration = 1000)
  expect_identical(bucket_chips(app), ids)
  expect_identical(app_output_errors(app), character(0))
})

test_that("the demo (RNA-seq genes) is searched by feature, with no Search by radio", {
  app <- app_session("feature-search-demo")
  app_load_demo(app)
  app_open_tab(app, "boxplotTab")
  expect_null(app$get_value(input = "fb_search_by_boxplot"))
  expect_identical(app_output_errors(app), character(0))
})
