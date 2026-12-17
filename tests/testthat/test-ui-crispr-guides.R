# -----------------------------------------------------------------------------
# CRISPR guide counts (helper-app.R), shaped as ezRun writes a MAGeCK count
# table: gene_name repeats the guide id, and the ids carry strand and locus.
# The Boxplot's "Feature level" picks guides, genes summed, or all guides of a
# gene (as Search by Gene Symbol picks all sites of a protein).
# -----------------------------------------------------------------------------

crispr_guides_file <- function() {
  # Enough guides, with varied means, for DESeq2's VST (the app computes it on
  # load): seven guides of equal mean broke its dispersion fit.
  set.seed(1)
  filler <- sprintf(
    "Gene%02d_%s_%d.23-P1P2_%s",
    rep(1:40, each = 4),
    rep(c("+", "-"), 80),
    seq_len(160) * 100,
    vapply(seq_len(160), function(i) paste(sample(c("A", "C", "G", "T"), 20, TRUE), collapse = ""), "")
  )
  guides <- c(
    "Actb_+_142903100.23-P1P2_GATCCCAGGCTACTGATCTG",
    "Actb_-_142903200.23-ENSMUST00000100497.4_ENSMUST00000031564.9_GAAAGTGCAGGCGTACTTCT",
    "Actb_+_142903300.23-P1P2_GGGGTTAATGTGTAAGAGTG",
    "Gapdh_-_125041100.23-P1P2_GGTGACGGCTGGCCAATGAA",
    "Gapdh_+_125041200.23-P1P2_GGCCCTGCATTCAGACCAGT",
    "non-targeting_00382_GGGAGAAGGCATGAGAGTCG",
    "non-targeting_00466_GCGAGCGGATACCGGTCCAT",
    filler
  )
  means <- round(exp(stats::runif(length(guides), log(20), log(5000))))
  counts <- matrix(
    stats::rnbinom(length(guides) * 6, mu = rep(means, 6), size = 10),
    nrow = length(guides),
    dimnames = list(guides, paste0("S", 1:6))
  )
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = counts),
    rowData = S4Vectors::DataFrame(gene_id = guides, gene_name = guides, row.names = guides),
    colData = S4Vectors::DataFrame(
      `Condition [Factor]` = rep(c("T0", "T14"), each = 3),
      row.names = colnames(counts),
      check.names = FALSE
    )
  )
  f <- file.path(tempdir(), "crispr_guides.rds")
  saveRDS(se, f)
  f
}

test_that("Boxplot picks a gene's guides, or the gene summed", {
  app <- app_session("crispr-all-guides", options = list(exploreDE.file = crispr_guides_file()))
  app$wait_for_value(output = "settingsTable", timeout = 180e3)
  app$wait_for_idle()
  app_open_tab(app, "boxplotTab")
  keep <- function() unlist(app$get_value(input = "fb_keep_boxplot")) %||% character(0)
  actb <- grep("^Actb_", rownames(readRDS(crispr_guides_file())), value = TRUE)

  # All guides: the gene adds each of its guides, plotted one by one
  app$set_inputs(boxplotCollapseGuides = "gene_guides")
  app$wait_for_idle()
  app$set_inputs(fb_select_boxplot = "Actb")
  app_wait_for(app, function() setequal(keep(), actb))
  app$wait_for_js("!!document.querySelector('#boxplotStatic img')", timeout = 60e3)
  expect_identical(app_output_errors(app), character(0))

  # Summed: the gene is one feature
  app$set_inputs(boxplotCollapseGuides = "gene")
  app$wait_for_idle()
  app$set_inputs(fb_select_boxplot = "Actb")
  app_wait_for(app, function() identical(keep(), "Actb"))
  expect_identical(app_output_errors(app), character(0))
})
