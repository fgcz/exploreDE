counts <- matrix(c(1, 2, 3, 4), nrow = 2, dimnames = list(c("g1", "g2"), c("s1", "s2")))
de <- data.frame(
  feature_id = c("g2", "g1", "g3"),
  log2Ratio = c(1, -1, 0),
  pValue = c(0.01, 0.2, 1),
  fdr = c(0.05, 0.4, 1)
)

test_that("heatmap_export_table gives the plotted values without DE statistics unless asked", {
  out <- heatmap_export_table(counts, de, FALSE)
  expect_identical(colnames(out), c("feature_id", "s1", "s2"))
  expect_identical(out$feature_id, c("g1", "g2"))
  expect_identical(colnames(heatmap_export_table(counts, de, NULL)), c("feature_id", "s1", "s2"))
})

test_that("heatmap_export_table adds the DE statistics by feature id", {
  out <- heatmap_export_table(counts, de, TRUE)
  expect_identical(colnames(out), c("feature_id", "s1", "s2", "log2Ratio", "pValue", "fdr"))
  expect_identical(out$feature_id, c("g1", "g2"))
  expect_identical(out$log2Ratio, c(-1, 1))
})

test_that("heatmap_export_table adds only the statistics the DE table has, and none without one", {
  expect_identical(
    colnames(heatmap_export_table(counts, de[, c("feature_id", "fdr")], TRUE)),
    c("feature_id", "s1", "s2", "fdr")
  )
  expect_identical(colnames(heatmap_export_table(counts, NULL, TRUE)), c("feature_id", "s1", "s2"))
})

test_that("heatmap_export_table names the features next to their ids", {
  proteins <- matrix(1:4, nrow = 2, dimnames = list(c("P1;P2", "P3"), c("s1", "s2")))
  labels <- feature_label_table(c("P3", "P1;P2"), "protein", symbol = c("GENE3", NA))
  out <- heatmap_export_table(proteins, NULL, FALSE, labels)
  expect_identical(colnames(out), c("feature_id", "label", "gene_symbol", "s1", "s2"))
  expect_identical(out$feature_id, c("P1;P2", "P3"))
  expect_identical(out$label, c("P1 +1", "GENE3"))
  expect_identical(out$gene_symbol, c(NA, "GENE3"))
  expect_identical(heatmap_export_table(proteins, NULL, FALSE, labels, "protein_Id")$label, c("P1 +1", "P3"))

  stats <- data.frame(feature_id = c("P3", "P1;P2"), log2Ratio = c(1, -1))
  expect_identical(
    colnames(heatmap_export_table(proteins, stats, TRUE, labels)),
    c("feature_id", "label", "gene_symbol", "s1", "s2", "log2Ratio")
  )
  # genes are their own labels: nothing to add
  genes <- feature_label_table(c("g1", "g2"), "gene")
  expect_identical(colnames(heatmap_export_table(counts, de, FALSE, genes)), c("feature_id", "s1", "s2"))
})
