# -----------------------------------------------------------------------------
# ExploreDatasetSE_CountQC + ExploreDatasetSE_CrisprCountQC tests
# -----------------------------------------------------------------------------

test_that("CountQC: subclass + no DE", {
  fx <- fx_countqc()
  eds <- new_explore_dataset(fx$se)

  expect_s3_class(eds, "ExploreDatasetSE_CountQC")
  expect_identical(eds$omics_class(), "genomics")
  expect_identical(eds$data_type(), "CountQC")
  expect_false(eds$has_de())
  expect_identical(length(eds$contrasts()), 0L)
  expect_silent(validate_explore_dataset(eds))
})

test_that("CountQC: assay accessor returns counts", {
  fx <- fx_countqc()
  eds <- new_explore_dataset(fx$se)
  expect_true("counts" %in% eds$assay_names())
  m <- eds$assay("counts")
  expect_identical(ncol(m), eds$n_samples())
  expect_identical(nrow(m), eds$n_features())
})

test_that("CountQC isoform-level: feature_id keyed on transcript_id, no duplicates", {
  # Isoform CountQC (e.g. Kallisto) has several rows per gene. Keying on
  # gene_id gave duplicate feature_ids and new_explore_dataset() errored with
  # "duplicate 'row.names' are not allowed" (p38719 o38990, 2026-11-04).
  fx <- fx_countqc()
  se <- fx$se[1:3, ]
  se <- se[rep(seq_len(nrow(se)), each = 2), ] # 2 transcripts per gene
  tx <- paste0("ENST", sprintf("%011d", seq_len(nrow(se))))
  SummarizedExperiment::rowData(se)$transcript_id <- tx
  rownames(se) <- tx
  md <- S4Vectors::metadata(se)
  md$param$featureLevel <- "isoform"
  S4Vectors::metadata(se) <- md

  eds <- new_explore_dataset(se)
  expect_s3_class(eds, "ExploreDatasetSE_CountQC")
  expect_identical(eds$feature_id_kind(), "isoform")
  fid <- eds$feature_ids()
  expect_identical(length(fid), nrow(se))
  expect_false(anyDuplicated(fid) > 0)
  expect_true(all(grepl("_ENST", fid))) # every gene here has 2 transcripts
  expect_identical(sort(rownames(eds$assay("counts"))), sort(fid))
  expect_silent(validate_explore_dataset(eds))

  # Gene Symbol search (the default): each gene resolves to all of its transcripts.
  tab <- eds$feature_labels()
  expect_identical(feature_search_modes(tab), c(Feature = "feature_id", "Gene Symbol" = "gene_name"))
  expect_identical(feature_search_default(tab), "gene_name")
  genes <- unique(SummarizedExperiment::rowData(se)$gene_name)
  expect_setequal(feature_search_names(tab, "gene_name"), genes)
  for (g in genes) {
    expect_setequal(resolve_features(g, tab), eds$features()$feature_id[eds$features()$gene_name == g])
    expect_length(resolve_features(g, tab), 2L)
  }
  expect_null(feature_search_names(tab, "protein_Id"))
})

test_that("CountQC gene-level: searched by feature only (search radio stays hidden)", {
  tab <- new_explore_dataset(fx_countqc()$se)$feature_labels()
  expect_identical(feature_search_modes(tab), c(Feature = "feature_id"))
  expect_identical(feature_search_default(tab), "feature_id")
})

test_that("CrisprCountQC: subclass + sgrna_to_gene populated", {
  fx <- fx_crispr_countqc()
  eds <- new_explore_dataset(fx$se)

  expect_s3_class(eds, "ExploreDatasetSE_CrisprCountQC")
  expect_s3_class(eds, "ExploreDatasetSE_CountQC") # inherits
  expect_identical(eds$omics_class(), "genomics")
  expect_identical(eds$data_type(), "CrisprCountQC")
  expect_identical(eds$feature_id_kind(), "guide")

  sg <- eds$sgrna_to_gene()
  expect_false(is.null(sg))
  expect_identical(length(sg), eds$n_features())
  expect_identical(names(sg), eds$feature_ids())
})

test_that("CrisprCountQC: guides map to genes when gene_name repeats the guide id", {
  # As ezRun writes a MAGeCK count table: gene_name is the feature id
  guides <- c(
    "Ptplad2_-_88439147.23-P1P2_GATCCCAGGCTACTGATCTG",
    "Ptplad2_+_88439200.23-P1P2_GAAAGTGCAGGCGTACTTCT",
    "Chd9_-_90828565.23-ENSMUST00000109614.2_ENSMUST00000048665.6_GCCCTGCCAGGAAAATCCCA",
    "Chd9_+_90828600.23-ENSMUST00000109614.2_ENSMUST00000048665.6_GGGGTTAATGTGTAAGAGTG",
    "non-targeting_00382_GGGAGAAGGCATGAGAGTCG",
    "non-targeting_00466_GCGAGCGGATACCGGTCCAT"
  )
  counts <- matrix(rpois(length(guides) * 4, 50), nrow = length(guides), dimnames = list(guides, paste0("S", 1:4)))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = counts),
    rowData = S4Vectors::DataFrame(gene_id = guides, gene_name = guides, row.names = guides),
    colData = S4Vectors::DataFrame(
      `Condition [Factor]` = rep(c("a", "b"), 2),
      row.names = colnames(counts),
      check.names = FALSE
    )
  )
  eds <- new_explore_dataset(se)
  expect_identical(eds$data_type(), "CrisprCountQC")
  expect_identical(
    unname(eds$sgrna_to_gene()),
    rep(c("Ptplad2", "Chd9", "non-targeting"), each = 2)
  )
})

test_that("CrisprCountQC: validator passes", {
  fx <- fx_crispr_countqc()
  eds <- new_explore_dataset(fx$se)
  expect_silent(validate_explore_dataset(eds))
})
