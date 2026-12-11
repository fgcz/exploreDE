# -----------------------------------------------------------------------------
# ExploreDatasetH5AD + build_explore_h5ad (source-agnostic constructor) tests
#
# Covers the finalised contract (plans/jambon/byo_data_import_plan.md §0c):
#   - rich object (DESeqDataSet) route
#   - loose-pieces route (matrix + colData + omics, no rich object)
#   - counts as a named collection of matrices
#   - DE with non-canonical columns via explicit de_columns mapping
#   - rowData pathway annotation (A) -> tile/heatmap capability
#   - pathway statistics (B) keyed by contrast
#   - cross-API equivalence vs ExploreDatasetSE_RNASeq (real data)
# -----------------------------------------------------------------------------

skip_if_no_anndataR <- function() testthat::skip_if_not_installed("anndataR")

# ---- 1. rich object (DESeqDataSet) route ------------------------------------

test_that("rich object: DESeqDataSet round-trips into a valid eds", {
  skip_if_no_anndataR()
  dds <- make_toy_dds()
  res <- DESeq2::results(dds, contrast = c("condition", "treated", "control"))
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(dds, out = out, omics = "rnaseq", de = list(treated_vs_control = res), organism = "Homo sapiens")

  eds <- new_explore_dataset(out)
  expect_s3_class(eds, "ExploreDatasetH5AD")
  expect_identical(eds$data_type(), "RNASeq")
  expect_silent(validate_explore_dataset(eds))
  expect_identical(eds$factor_names(), "condition") # not sizeFactor
  expect_true("treated_vs_control" %in% eds$contrasts())
  expect_true(eds$has_assay("normalised"))

  de <- eds$de("treated_vs_control")
  ref <- setNames(res$log2FoldChange, rownames(dds))
  common <- intersect(rownames(de), names(ref))
  expect_lt(max(abs(de[common, "effect_log2fc"] - ref[common]), na.rm = TRUE), 1e-6)
})

test_that("omics is required", {
  skip_if_no_anndataR()
  dds <- make_toy_dds()
  out <- withr::local_tempfile(fileext = ".h5ad")
  expect_error(build_explore_h5ad(dds, out = out), "omics")
})

# ---- 2. loose-pieces route (no rich object) ---------------------------------

test_that("loose pieces: counts + colData + omics, no DE, builds a valid eds", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(p$counts, out = out, omics = "rnaseq", coldata = p$coldata)

  eds <- new_explore_dataset(out)
  expect_silent(validate_explore_dataset(eds))
  expect_identical(eds$data_type(), "RNASeq")
  expect_false(eds$has_de()) # counts-only degrades gracefully
  expect_identical(eds$factor_names(), "condition")
  expect_identical(dim(eds$assay("counts")), dim(p$counts))
})

test_that("a file without uns$de loads as counts-only (no partial match to uns$design)", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(p$counts, out = out, omics = "rnaseq", coldata = p$coldata)

  adata <- anndataR::read_h5ad(out, as = "InMemoryAnnData")
  u <- adata$uns
  u[["de"]] <- NULL
  u$design <- list(grouping = "factor_condition")
  adata$uns <- u
  expect_null(adata$uns[["de"]])

  eds <- new_explore_dataset(adata)
  expect_false(eds$has_de())
  expect_length(eds$contrasts(), 0L)
  expect_identical(eds$factor_names(), "condition")
})

test_that("counts as a named collection of matrices exposes each assay", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  tpm <- p$normalised * 1.5 # stand-in tpm matrix
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(
    list(counts = p$counts, normalised = p$normalised, tpm = tpm),
    out = out,
    omics = "rnaseq",
    coldata = p$coldata
  )

  eds <- new_explore_dataset(out)
  an <- eds$assay_names()
  expect_true(all(c("counts", "normalised", "normalised_log2", "vst", "tpm") %in% an))
  a <- eds$assay("tpm") # features x samples
  expect_lt(max(abs(a - tpm[rownames(a), colnames(a)]), na.rm = TRUE), 1e-6)
})

test_that("a second matrix with its samples in another order is stored aligned by sample name", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  tpm <- p$normalised * 1.5
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    list(counts = p$counts, tpm = tpm[, rev(colnames(tpm))]),
    out = out,
    omics = "rnaseq",
    coldata = p$coldata
  )
  a <- new_explore_dataset(out)$assay("tpm")
  s1 <- colnames(p$counts)[1]
  expect_equal(unname(a[, s1]), unname(tpm[rownames(a), s1]))
})

test_that("a matrix that lacks a sample is an error, not a misaligned layer", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  out <- withr::local_tempfile(fileext = ".h5ad")
  expect_error(
    build_explore_h5ad(
      list(counts = p$counts, tpm = p$normalised[, -1]),
      out = out,
      omics = "rnaseq",
      coldata = p$coldata
    ),
    "same samples"
  )
})

test_that("duplicated feature ids keep their values in every layer", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  cts <- p$counts
  rownames(cts)[2] <- rownames(cts)[1]
  out <- withr::local_tempfile(fileext = ".h5ad")
  expect_warning(
    build_explore_h5ad(cts, out = out, omics = "rnaseq", coldata = p$coldata),
    "made unique"
  )
  raw <- new_explore_dataset(out)$raw_assay()
  expect_false(anyNA(raw))
  dup_id <- make.unique(rownames(cts))[2]
  expect_equal(unname(raw[dup_id, colnames(cts)]), unname(cts[2, ]))
})

test_that("count matrices that map to the same layer name are an error", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  out <- withr::local_tempfile(fileext = ".h5ad")
  expect_error(
    build_explore_h5ad(list(raw = p$counts, counts = p$counts), out = out, omics = "rnaseq", coldata = p$coldata),
    "same|layer name"
  )
})

test_that("contrast names that map to the same storage key are an error", {
  skip_if_no_anndataR()
  dds <- make_toy_dds()
  res <- DESeq2::results(dds, contrast = c("condition", "treated", "control"))
  out <- withr::local_tempfile(fileext = ".h5ad")
  expect_error(
    build_explore_h5ad(dds, out = out, omics = "rnaseq", de = list("B_vs_A" = res, "b-vs-a" = res)),
    "same storage key"
  )
})

# ---- 3. DE with non-canonical columns via explicit mapping ------------------

test_that("de_columns maps non-standard DE column names", {
  skip_if_no_anndataR()
  p <- make_toy_pieces() # de_df has LFC / P / Q
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(
    p$counts,
    out = out,
    omics = "rnaseq",
    coldata = p$coldata,
    de = list(treated_vs_control = p$de_df),
    de_columns = list(effect_log2fc = "LFC", score_pvalue = "P", score_fdr = "Q")
  )

  eds <- new_explore_dataset(out)
  expect_true(eds$has_de())
  de <- eds$de("treated_vs_control")
  ref <- setNames(p$de_df$LFC, rownames(p$de_df))
  common <- intersect(rownames(de), names(ref))
  expect_gt(length(common), 0L)
  expect_lt(max(abs(de[common, "effect_log2fc"] - ref[common]), na.rm = TRUE), 1e-6)
})

test_that("de() carries a description even when the features have none", {
  skip_if_no_anndataR()
  p <- make_toy_pieces() # rowdata has gene_name, no description
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(
    p$counts,
    out = out,
    omics = "rnaseq",
    coldata = p$coldata,
    rowdata = p$rowdata,
    de = list(treated_vs_control = p$de_df),
    de_columns = list(effect_log2fc = "LFC", score_pvalue = "P", score_fdr = "Q")
  )

  de <- new_explore_dataset(out)$de("treated_vs_control")
  expect_true("description" %in% colnames(de))
  expect_equal(de$description, de$gene_name)
})

test_that("the missing description falls back to the gene name, not the protein id", {
  skip_if_no_anndataR()
  # In RNA-seq the feature id is the gene name; proteomics ids (P001) differ from gene names (Gene001).
  p <- make_toy_prot("protein")
  de_df <- data.frame(
    row.names = rownames(p$intensities),
    LFC = seq(-2, 2, length.out = nrow(p$intensities)),
    P = seq(0.001, 0.5, length.out = nrow(p$intensities)),
    Q = seq(0.01, 0.9, length.out = nrow(p$intensities))
  )
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(
    p$intensities,
    out = out,
    omics = "proteomics",
    coldata = p$coldata,
    rowdata = p$rowdata,
    de = list(B_vs_A = de_df),
    de_columns = list(effect_log2fc = "LFC", score_pvalue = "P", score_fdr = "Q")
  )

  de <- new_explore_dataset(out)$de("B_vs_A")
  expect_equal(de$description, de$gene_name)
  expect_false(any(de$description == de$feature_id))
})

# ---- 4. pathway ANNOTATION (A) in rowData -----------------------------------

test_that("rowData pathway annotation surfaces as GO columns (tile/heatmap capability)", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(p$counts, out = out, omics = "rnaseq", coldata = p$coldata, rowdata = p$rowdata)

  eds <- new_explore_dataset(out)
  expect_true("GO BP" %in% colnames(eds$features()))
  expect_true(any(!is.na(eds$features()[["GO BP"]])))
})

# ---- 5. pathway STATISTICS (B), contrast-keyed ------------------------------

test_that("pathway stats (data.frame) are stored under their contrast", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  ora_df <- data.frame(
    ID = c("GO:1", "GO:2"),
    Description = c("a", "b"),
    pvalue = c(0.01, 0.2),
    stringsAsFactors = FALSE
  )
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(
    p$counts,
    out = out,
    omics = "rnaseq",
    coldata = p$coldata,
    de = list(treated_vs_control = p$de_df),
    de_columns = list(effect_log2fc = "LFC", score_pvalue = "P", score_fdr = "Q"),
    pathways = list(treated_vs_control = list(my_ora = ora_df))
  )

  eds <- new_explore_dataset(out)
  enr <- eds$backend()$uns$enrichment
  expect_true("treated_vs_control" %in% names(enr) || "treated_vs_control" %in% names(eds$backend()$uns$enrichment))
})

test_that("nested SUSHI-shaped pathway stats round-trip and flatten", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  # Minimal real clusterProfiler objects (rebuilt from the stored tidy table +
  # support block on read, so they must carry a real `result` slot).
  er <- function(n) .mini_cp("enrichResult", n)
  gr <- function(n) .mini_cp("gseaResult", n)
  # SUSHI shapes: ORA nested ontology x direction; GSEA nested by ontology.
  ora <- list(
    BP = list(upGenes = er(3), downGenes = er(2), bothGenes = er(5)),
    MF = list(upGenes = er(1), downGenes = er(1), bothGenes = er(2)),
    CC = list(upGenes = er(4), downGenes = er(1), bothGenes = er(6))
  )
  gsea <- list(BP = gr(4), MF = gr(2), CC = gr(6))
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(
    p$counts,
    out = out,
    omics = "rnaseq",
    coldata = p$coldata,
    de = list(treated_vs_control = p$de_df),
    de_columns = list(effect_log2fc = "LFC", score_pvalue = "P", score_fdr = "Q"),
    pathways = list(treated_vs_control = list(ora = ora, gsea = gsea))
  )

  eds <- new_explore_dataset(out)
  expect_setequal(eds$enrichment_kinds(), c("ora", "gsea"))

  ora_flat <- eds$enrichment("treated_vs_control", "ora")
  expect_length(ora_flat, 9L) # 3 ontologies x 3 directions
  expect_true("ora/BP/upGenes" %in% names(ora_flat))
  expect_true(methods::is(ora_flat[["ora/BP/upGenes"]], "enrichResult"))

  gsea_flat <- eds$enrichment("treated_vs_control", "gsea")
  expect_length(gsea_flat, 3L) # BP / MF / CC
  expect_true("gsea/CC" %in% names(gsea_flat))
  expect_true(methods::is(gsea_flat[["gsea/BP"]], "gseaResult"))
})

test_that("pathway stats for a non-existent contrast warn", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  out <- withr::local_tempfile(fileext = ".h5ad")
  expect_warning(
    build_explore_h5ad(
      p$counts,
      out = out,
      omics = "rnaseq",
      coldata = p$coldata,
      de = list(treated_vs_control = p$de_df),
      de_columns = list(effect_log2fc = "LFC", score_pvalue = "P", score_fdr = "Q"),
      pathways = list(nonexistent_contrast = list(x = data.frame(ID = "GO:1")))
    ),
    "non-existent contrast"
  )
})

test_that("a .h5ad whose symbols are in a plain gene_name column shows them as feature labels", {
  skip_if_no_anndataR()
  p <- make_toy_prot("protein")
  rd <- p$rowdata
  rd$protein_Id <- sprintf("P%03d", seq_len(nrow(rd)))
  rd$gene_name <- sprintf("SYM%03d", seq_len(nrow(rd)))
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    list(intensities = p$intensities),
    out = out,
    omics = "proteomics",
    coldata = p$coldata,
    rowdata = rd
  )
  # Another writer's file: the symbol column is gene_name, not label_gene_symbol.
  ad <- anndataR::read_h5ad(out, as = "InMemoryAnnData")
  var <- ad$var
  colnames(var)[colnames(var) == "label_gene_symbol"] <- "gene_name"
  ad$var <- var
  anndataR::write_h5ad(ad, out, mode = "w")

  f <- new_explore_dataset(out)$features()
  expect_false(identical(f$feature_id, f$gene_name))
  expect_identical(f$display_name, f$gene_name)
})

test_that("feature length and GC content from build_explore_h5ad() reach de() for the DE QC plots", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  n <- nrow(p$rowdata)
  p$rowdata$featWidth <- seq(500, by = 10, length.out = n)
  p$rowdata$gc <- seq(0.3, 0.6, length.out = n)
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    p$counts,
    out = out,
    omics = "rnaseq",
    coldata = p$coldata,
    rowdata = p$rowdata,
    de = list(treated_vs_control = p$de_df),
    de_columns = list(effect_log2fc = "LFC", score_pvalue = "P", score_fdr = "Q")
  )
  d <- new_explore_dataset(out)$de("treated_vs_control")
  expect_equal(d$featWidth, p$rowdata[d$feature_id, "featWidth"])
  expect_equal(d$gc, p$rowdata[d$feature_id, "gc"])
})

# ---- 5b. Multi-DE per-contrast fan-out (legacy_multi_contrast_from_eds) ------

test_that("legacy_multi_contrast_from_eds fans a multi-contrast h5ad out per contrast", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  # Two contrasts against the same reference so both test/reference groups are
  # real levels of the grouping factor.
  de2 <- p$de_df
  de2$LFC <- -de2$LFC
  er <- function(n) .mini_cp("enrichResult", n)
  gr <- function(n) .mini_cp("gseaResult", n)
  ora <- list(
    BP = list(upGenes = er(3), downGenes = er(2), bothGenes = er(5)),
    MF = list(upGenes = er(1), downGenes = er(1), bothGenes = er(2))
  )
  gsea <- list(BP = gr(4), MF = gr(2))
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(
    p$counts,
    out = out,
    omics = "rnaseq",
    coldata = p$coldata,
    de = list(treated_vs_control = p$de_df, control_vs_treated = de2),
    de_columns = list(effect_log2fc = "LFC", score_pvalue = "P", score_fdr = "Q"),
    pathways = list(treated_vs_control = list(ora = ora, gsea = gsea))
  )

  eds <- new_explore_dataset(out)
  expect_setequal(eds$contrasts(), c("treated_vs_control", "control_vs_treated"))

  o <- legacy_multi_contrast_from_eds(eds, "treated_vs_control")

  # Legacy per-contrast gStoreList shape the Multi-DE modules consume.
  expect_identical(o$dataType, "RNASeq")
  expect_identical(o$design, "treated--over--control")
  expect_identical(o$designLevels, c("treated", "control"))
  expect_identical(o$param$sampleGroup, "treated")
  expect_identical(o$param$refGroup, "control")
  expect_true(o$groupingName %in% colnames(o$dataset))
  expect_true("Name" %in% colnames(o$dataset))

  # seqAnno carries feature_id + DE stats, sorted by p-value, aligned to genes.
  expect_true(all(c("feature_id", "log2Ratio", "pValue", "fdr") %in% colnames(o$seqAnno)))
  expect_false(is.unsorted(o$seqAnno$pValue, na.rm = TRUE))
  expect_identical(o$genes, o$seqAnno$feature_id)

  # countList uses the legacy display names and feature_id rownames.
  expect_true("Raw" %in% names(o$countList))
  expect_setequal(rownames(o$countList[["Raw"]]), o$seqAnno$feature_id)

  # Enrichment reshaped back to nested ont -> sig (ORA) / ont (GSEA), as real
  # clusterProfiler objects rebuilt from the file.
  expect_setequal(names(o$ora), c("BP", "MF"))
  expect_setequal(names(o$ora$BP), c("upGenes", "downGenes", "bothGenes"))
  expect_true(methods::is(o$ora$BP$upGenes, "enrichResult"))
  expect_setequal(names(o$gsea), c("BP", "MF"))
  expect_true(methods::is(o$gsea$BP, "gseaResult"))

  # The second contrast has no enrichment attached (pathways only for the first).
  o2 <- legacy_multi_contrast_from_eds(eds, "control_vs_treated")
  expect_null(o2$ora)
  expect_null(o2$gsea)
  expect_identical(o2$param$sampleGroup, "control")
})

# ---- 6. feature_level: detection-with-override ------------------------------

test_that("rnaseq isoform is detected from a transcript_id column", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  rd <- p$rowdata
  rd$transcript_id <- paste0("ENST", seq_len(nrow(rd)))
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(p$counts, out = out, omics = "rnaseq", coldata = p$coldata, rowdata = rd)
  eds <- new_explore_dataset(out)
  expect_identical(eds$feature_id_kind(), "isoform")
  expect_identical(eds$data_type(), "RNASeq")
})

test_that("rnaseq isoform h5ad: Gene Symbol lookup groups a gene's transcripts", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  rd <- p$rowdata
  rd$transcript_id <- paste0("ENST", seq_len(nrow(rd)))
  rd$gene_name <- paste0("G", ceiling(seq_len(nrow(rd)) / 2)) # 2 transcripts per gene
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(p$counts, out = out, omics = "rnaseq", coldata = p$coldata, rowdata = rd)
  eds <- new_explore_dataset(out)
  tab <- eds$feature_labels()
  genes <- feature_search_names(tab, "gene_name")
  expect_setequal(genes, unique(rd$gene_name))
  expect_length(resolve_features("G1", tab), 2L)
  expect_true(all(resolve_features("G1", tab) %in% eds$feature_ids()))
  expect_setequal(resolve_features(genes, tab), eds$feature_ids())
})

test_that("a gene-level transcript_id list (SUSHI style) does not flip rnaseq to isoform", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  rd <- p$rowdata
  rd$transcript_id <- paste0("ENST", seq_len(nrow(rd)), "; ENST", seq_len(nrow(rd)) + 1e5)
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(p$counts, out = out, omics = "rnaseq", coldata = p$coldata, rowdata = rd)
  expect_identical(new_explore_dataset(out)$feature_id_kind(), "gene")
})

test_that("proteomics flavour: protein & phospho detected, peptide via override", {
  skip_if_no_anndataR()
  build_prot <- function(pr, ...) {
    out <- withr::local_tempfile(fileext = ".h5ad", .local_envir = parent.frame())
    build_explore_h5ad(pr$intensities, out = out, omics = "proteomics", coldata = pr$coldata, rowdata = pr$rowdata, ...)
    new_explore_dataset(out)
  }

  e_prot <- build_prot(make_toy_prot("protein"))
  expect_identical(e_prot$omics_class(), "proteomics")
  expect_identical(e_prot$feature_id_kind(), "protein")
  expect_identical(e_prot$data_type(), "proteomics")
  expect_silent(validate_explore_dataset(e_prot))

  e_ph <- build_prot(make_toy_prot("phospho"))
  expect_identical(e_ph$feature_id_kind(), "phospho")
  expect_identical(e_ph$data_type(), "phosphoproteomics")
  expect_true(all(grepl("_S[0-9]+$", e_ph$feature_ids()))) # protein_Id_site, unique

  e_pep <- build_prot(make_toy_prot("peptide"), feature_level = "peptide")
  expect_identical(e_pep$feature_id_kind(), "peptide")
  expect_identical(e_pep$data_type(), "peptidomics")

  # Intensity layers surface as intensities (not RNA-seq "counts") and no
  # RNA-seq-only derived assays (vst/tpm/fpkm) are synthesised.
  expect_true("intensities" %in% e_prot$assay_names())
  expect_false(any(c("counts", "vst", "tpm", "fpkm") %in% e_prot$assay_names()))
  expect_identical(e_prot$primary_assay_name(), "intensities")

  # "Search by": Gene Symbol (from gene_name) at every level; Protein ID only
  # where the protein id differs from the feature id, i.e. at peptide/phospho
  # level, NOT at protein level (as for the SE backend).
  tp <- e_prot$feature_labels()
  expect_identical(feature_search_modes(tp), c(Feature = "feature_id", "Gene Symbol" = "gene_name"))
  expect_true(all(resolve_features(feature_search_names(tp, "gene_name"), tp) %in% e_prot$feature_ids()))
  # At peptide level feature_id = protein_Id_peptide, so protein ids are
  # offered and each resolves to real features (two peptides per protein).
  tpep <- e_pep$feature_labels()
  expect_identical(
    feature_search_modes(tpep),
    c(Feature = "feature_id", "Protein ID" = "protein_Id", "Gene Symbol" = "gene_name")
  )
  proteins <- feature_search_names(tpep, "protein_Id")
  expect_length(proteins, 20L)
  expect_setequal(resolve_features(proteins, tpep), e_pep$feature_ids())

  # Grouping falls back to a real sample-annotation column (no SUSHI "G_").
  expect_true(e_prot$primary_grouping() %in% colnames(e_prot$samples()))
})

# Build an eds for a proteomics flavour (peptide needs the level override).
prot_eds <- function(flavour, coldata = NULL, ...) {
  pr <- make_toy_prot(flavour)
  lvl <- if (flavour == "peptide") "peptide" else NULL
  out <- withr::local_tempfile(fileext = ".h5ad", .local_envir = parent.frame())
  build_explore_h5ad(
    pr$intensities,
    out = out,
    omics = "proteomics",
    coldata = coldata %||% pr$coldata,
    rowdata = pr$rowdata,
    feature_level = lvl,
    ...
  )
  new_explore_dataset(out)
}

test_that("proteomics samples() always carries a Name column (ordination join)", {
  skip_if_no_anndataR()
  # server-ordination.R left_joins scores against samples() by "Name"; the H5AD
  # backend previously only added Name for genomics, hard-crashing proteomics.
  for (flav in c("protein", "phospho", "peptide")) {
    sm <- prot_eds(flav)$samples()
    expect_true("Name" %in% colnames(sm), info = paste("Name missing for", flav))
    expect_identical(as.character(sm$Name), rownames(sm))
  }
})

test_that("every proteomics flavour is a proteomics data_type, never an SD-based one", {
  skip_if_no_anndataR()
  # The heatmap feature-selection panel and DE gating rely on this contract:
  # proteomics subtypes report omics_class == "proteomics" and must never
  # collide with the CountQC/CrisprCountQC types that gate the SD-based UI
  # branch (ui-tab-heatmap.R). A subtype leaking into that set silently hides
  # the feature-selection UI, as peptidomics/phosphoproteomics once did.
  for (flav in c("protein", "phospho", "peptide")) {
    dt <- prot_eds(flav)$data_type()
    eds <- prot_eds(flav)
    expect_identical(eds$omics_class(), "proteomics", info = flav)
    expect_true(
      eds$data_type() %in%
        c("proteomics", "peptidomics", "phosphoproteomics"),
      info = flav
    )
    expect_false(eds$data_type() %in% c("CountQC", "CrisprCountQC"), info = flav)
  }
})

# ---- metabolomics: own omics_type, read through the proteomics path --------

metab_h5ad <- function() {
  mt <- make_toy_metab()
  out <- withr::local_tempfile(fileext = ".h5ad", .local_envir = parent.frame())
  build_explore_h5ad(
    mt$intensities,
    out = out,
    omics = "metabolomics",
    coldata = mt$coldata,
    rowdata = mt$rowdata,
    de = mt$de
  )
  out
}

test_that("build_explore_h5ad(omics = \"metabolomics\") writes the metabolomics identity", {
  skip_if_no_anndataR()
  uns <- anndataR::read_h5ad(metab_h5ad(), as = "InMemoryAnnData")$uns
  expect_identical(as.character(uns$omics_type), "metabolomics")
  expect_identical(as.character(uns$feature_id_kind), "feature")
  expect_identical(as.character(unlist(uns$hierarchy$levels)), "feature")
  expect_identical(as.character(uns$hierarchy$unit), "feature")
})

test_that("a metabolomics .h5ad loads as intensity data of data_type metabolomics", {
  skip_if_no_anndataR()
  mt <- make_toy_metab()
  eds <- new_explore_dataset(metab_h5ad())
  expect_silent(validate_explore_dataset(eds))
  expect_identical(eds$omics_class(), "proteomics")
  expect_identical(eds$data_type(), "metabolomics")
  expect_identical(eds$feature_id_kind(), "feature")
  expect_identical(eds$background_expression(), 1)

  expect_identical(eds$primary_assay_name(), "intensities")
  expect_false(any(c("counts", "vst", "tpm", "fpkm") %in% eds$assay_names()))
  ints <- eds$assay("intensities")
  expect_equal(ints[rownames(mt$intensities), colnames(mt$intensities)], mt$intensities)
  expect_true(all(is.na(ints[1:3, 1])))

  # The Name column labels the features; unannotated ones show their feature_id.
  f <- eds$features()
  expect_identical(f["CD0001", "display_name"], "Metabolite 1")
  expect_identical(f["CD0030", "display_name"], "CD0030")
  # Searched by feature only: no gene symbol or protein pickers
  expect_identical(feature_search_modes(eds$feature_labels()), c(Feature = "feature_id"))
})

test_that("a metabolomics .h5ad carries its contrast and the volcano's DE columns", {
  skip_if_no_anndataR()
  mt <- make_toy_metab()
  eds <- new_explore_dataset(metab_h5ad())
  expect_identical(eds$contrasts(), "B_vs_A")
  d <- eds$de("B_vs_A")
  expect_true(all(c("log2Ratio", "pValue", "fdr") %in% colnames(d)))
  expect_equal(d[rownames(mt$de$B_vs_A), "log2Ratio"], mt$de$B_vs_A$log2FC)
  expect_equal(d[rownames(mt$de$B_vs_A), "pValue"], mt$de$B_vs_A$pvalue)
  expect_false(eds$has_enrichment())
  # Multi DE keeps it as metabolomics, with its intensities and contrast.
  rec <- legacy_multi_contrast_from_eds(eds, "B_vs_A")
  expect_identical(rec$dataType, "metabolomics")
  expect_true("intensities" %in% names(rec$countList))
  expect_identical(rec$designLevels, c("B", "A"))
})

test_that("Multi DE does not compare metabolomics with proteomics", {
  skip_if_no_anndataR()
  metab <- new_explore_dataset(metab_h5ad())
  prot <- prot_eds("protein")
  expect_identical(multi_de_kind(metab), "metabolomics")
  expect_identical(multi_de_kind(prot), "proteomics")
  expect_identical(multi_de_kind(prot_eds("phospho")), "proteomics")
})

test_that("telemetry names metabolomics on its own", {
  expect_identical(telemetry_name("metabolomics"), "exploreDE_metabolomics")
  expect_identical(telemetry_name("proteomics"), "exploreDE_proteomics")
  expect_identical(telemetry_name("gStore"), "exploreDE_genomics")
  expect_identical(telemetry_name(NULL), "exploreDE_genomics")
})

test_that("an unknown omics_type names metabolomics among the accepted ones", {
  skip_if_no_anndataR()
  adata <- anndataR::read_h5ad(metab_h5ad(), as = "InMemoryAnnData")
  u <- adata$uns
  u$omics_type <- "lipidomics"
  adata$uns <- u
  expect_error(new_explore_dataset(adata), "not proteomics, metabolomics")
})

test_that("constant / identifier colData columns are not treated as factors (batch)", {
  skip_if_no_anndataR()
  # isotope.label = "light" (constant) must not surface as an experimental
  # factor — it was wrongly auto-selected as the heatmap batch correction.
  # Per-sample-unique columns are identifiers, likewise excluded. The genuine
  # two-level grouping factor must survive.
  cd <- make_toy_prot("protein")$coldata
  cd$isotope_label <- "light" # constant across all samples
  cd$replicate <- rownames(cd) # unique per sample (identifier-like)
  fn <- prot_eds("protein", coldata = cd)$factor_names()
  expect_false("isotope_label" %in% fn)
  expect_false("replicate" %in% fn)
  expect_true("group" %in% fn)
})

test_that("an invalid feature_level for the omics errors", {
  skip_if_no_anndataR()
  pr <- make_toy_prot("protein")
  out <- withr::local_tempfile(fileext = ".h5ad")
  expect_error(
    build_explore_h5ad(
      pr$intensities,
      out = out,
      omics = "proteomics",
      coldata = pr$coldata,
      rowdata = pr$rowdata,
      feature_level = "isoform"
    ),
    "invalid"
  )
})

# ---- 6b. S4 DataFrame colData with a "[Factor]" column doesn't mangle -------

test_that("S4 DataFrame colData preserves '[Factor]' column names and factors cleanly", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  # colData as an S4 DataFrame with a SUSHI-style "[Factor]" tag + a junk col.
  cd <- S4Vectors::DataFrame(
    "Condition [Factor]" = rep(c("ctrl", "trt"), each = 3),
    "Count [File]" = paste0("f", 1:6, ".txt"),
    row.names = colnames(p$counts),
    check.names = FALSE
  )
  out <- withr::local_tempfile(fileext = ".h5ad")

  build_explore_h5ad(p$counts, out = out, omics = "rnaseq", coldata = cd, factors = "Condition [Factor]") # name must survive to match

  eds <- new_explore_dataset(out)
  expect_silent(validate_explore_dataset(eds))
  # [Factor] stripped, not mangled; the case kept, as the SUSHI route shows it
  expect_identical(eds$factor_names(), "Condition")
  expect_false(is.na(eds$primary_grouping()))
  expect_setequal(as.character(eds$samples()$Condition), c("ctrl", "trt"))
  expect_true("Count" %in% colnames(eds$samples())) # [File] stripped too
})

# ---- 7. cross-API equivalence vs the SE backend (real data) -----------------

test_that("ExploreDatasetH5AD matches ExploreDatasetSE_RNASeq accessor-for-accessor", {
  skip_if_no_anndataR()
  fx <- fx_rnaseq_gene()
  eds_se <- new_explore_dataset(fx$se)

  out <- withr::local_tempfile(fileext = ".h5ad")
  se_to_canonical_h5ad(fx$se, out)
  eds_h5 <- new_explore_dataset(out)

  expect_silent(validate_explore_dataset(eds_h5))
  expect_identical(eds_se$data_type(), eds_h5$data_type())
  expect_identical(eds_se$n_features(), eds_h5$n_features())
  expect_setequal(eds_se$feature_ids(), eds_h5$feature_ids())
  expect_setequal(tolower(eds_se$factor_names()), tolower(eds_h5$factor_names()))
  expect_setequal(eds_se$contrasts(), eds_h5$contrasts())

  c1 <- eds_se$primary_contrast()
  dse <- eds_se$de(c1)
  dh5 <- eds_h5$de(c1)
  common <- intersect(rownames(dse), rownames(dh5))
  expect_gt(length(common), 0L)
  for (col in c("effect_log2fc", "score_pvalue", "score_fdr")) {
    expect_lt(max(abs(dse[common, col] - dh5[common, col]), na.rm = TRUE), 1e-6)
  }

  # incl. fpkm/tpm — h5ad computes from featWidth, SE from ezRun::getRpkm/getTpm.
  for (nm in c("counts", "normalised", "normalised_log2", "vst", "fpkm", "tpm")) {
    expect_true(eds_se$has_assay(nm) && eds_h5$has_assay(nm))
    a <- eds_se$assay(nm)
    b <- eds_h5$assay(nm)
    fs <- intersect(rownames(a), rownames(b))
    ss <- intersect(colnames(a), colnames(b))
    expect_lt(max(abs(a[fs, ss] - b[fs, ss]), na.rm = TRUE), 1e-6)
  }
})

test_that("computed TPM/FPKM from a generic (non-SUSHI) gene-length column", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  rd <- p$rowdata
  rd$gene_length <- sample(500:5000, nrow(rd), replace = TRUE) # NOT 'featWidth'
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(p$counts, out = out, omics = "rnaseq", coldata = p$coldata, rowdata = rd)

  eds <- new_explore_dataset(out)
  expect_true(all(c("tpm", "fpkm") %in% eds$assay_names())) # detected despite generic name
  expect_equal(unname(colSums(eds$assay("tpm"))), rep(1e6, eds$n_samples()), tolerance = 1e-6)
  # FPKM matches the closed form counts*1e9 / length / libSize
  cts <- eds$assay("counts")
  fw <- setNames(rd$gene_length, rownames(rd))[rownames(cts)]
  ref <- sweep(sweep(cts * 1e9, 1, fw, "/"), 2, colSums(cts), "/")
  expect_lt(max(abs(eds$assay("fpkm") - ref)), 1e-6)
})

test_that("no gene-length column -> FPKM/TPM gracefully absent (no ezRun needed)", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(p$counts, out = out, omics = "rnaseq", coldata = p$coldata) # no lengths
  eds <- new_explore_dataset(out)
  expect_false(any(c("tpm", "fpkm") %in% eds$assay_names()))
})

# --- SAINTexpress-shaped producer (the p42111 / wu_349205 case) --------------
# Novel DE stats (log2_EFCs / SaintScore / BFDR), NO raw p-value, and a
# protein_Id column with a gap. Exercises the declared uns$exploreDE$mapping
# block, the display-only extra score, FDR-only degradation, and NA-id safety.
make_saint_like <- function() {
  n <- 20L
  ns <- 6L
  m <- matrix(seq_len(n * ns) + 0.5, nrow = n, ncol = ns)
  rownames(m) <- sprintf("ACC%03d", seq_len(n))
  colnames(m) <- sprintf("S%02d", seq_len(ns))
  pid <- sprintf("ACC%03d", seq_len(n))
  pid[5] <- NA # SAINT-style gap in protein_Id
  rowdata <- data.frame(
    row.names = rownames(m),
    protein_Id = pid,
    gene_name = sprintf("Gene%03d", seq_len(n)),
    stringsAsFactors = FALSE
  )
  coldata <- data.frame(
    row.names = colnames(m),
    Bait_ = rep(c("baitA", "baitB", "eGFP"), each = ns / 3L),
    isotopeLabel = "light"
  ) # constant — must NOT become a factor
  mk_de <- function(seed) {
    bfdr <- seq(0, 0.99, length.out = n) # two features < 0.05
    data.frame(
      row.names = rownames(m),
      log2_EFCs = seq(-2, 3, length.out = n) + seed,
      SaintScore = rev(seq(0, 1, length.out = n)), # high = significant
      BFDR = bfdr,
      nrPeptides = rep(3L, n),
      stringsAsFactors = FALSE
    )
  }
  de <- list(baitA_vs_eGFP = mk_de(0), baitB_vs_eGFP = mk_de(0.1))
  list(intensities = m, coldata = coldata, rowdata = rowdata, de = de)
}

build_saint <- function(env = parent.frame()) {
  s <- make_saint_like()
  out <- withr::local_tempfile(fileext = ".h5ad", .local_envir = env)
  build_explore_h5ad(
    list(intensities = s$intensities),
    out = out,
    omics = "proteomics",
    feature_level = "protein",
    coldata = s$coldata,
    rowdata = s$rowdata,
    de = s$de,
    de_columns = list(effect_log2fc = "log2_EFCs", score_fdr = "BFDR")
  )
  new_explore_dataset(out)
}

test_that("SAINT-shaped producer: NA protein_Id never yields an NA feature_id", {
  skip_if_no_anndataR()
  eds <- build_saint()
  expect_false(anyNA(eds$feature_ids()))
  expect_false(any(!nzchar(eds$feature_ids())))
  expect_equal(length(eds$feature_ids()), 20L)
})

test_that("SAINT-shaped producer: FDR-only, no raw p-value", {
  skip_if_no_anndataR()
  eds <- build_saint()
  expect_false(eds$has_pvalue())
  d <- eds$de(eds$primary_contrast())
  expect_true(all(is.na(d$pValue)))
  # usedInTest must fall back to fdr — NOT be emptied to all-FALSE.
  expect_true(any(d$usedInTest))
  expect_equal(d$usedInTest, !is.na(d$fdr))
})

test_that("SAINT-shaped producer: the DE table is ordered by FDR", {
  skip_if_no_anndataR()
  s <- make_saint_like()
  s$de <- lapply(s$de, function(d) {
    d$BFDR <- rev(d$BFDR)
    d
  })
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    list(intensities = s$intensities),
    out = out,
    omics = "proteomics",
    feature_level = "protein",
    coldata = s$coldata,
    rowdata = s$rowdata,
    de = s$de,
    de_columns = list(effect_log2fc = "log2_EFCs", score_fdr = "BFDR")
  )
  d <- new_explore_dataset(out)$de("baitA_vs_eGFP")
  expect_false(is.unsorted(d$fdr))
})

test_that("SAINT-shaped producer: SaintScore surfaces as a display-only extra", {
  skip_if_no_anndataR()
  eds <- build_saint()
  expect_identical(eds$de_display_extras(), "SaintScore")
  d <- eds$de(eds$primary_contrast())
  expect_true("SaintScore" %in% colnames(d))
  # It is display-only: never mapped onto the fdr/threshold columns.
  expect_false(isTRUE(all.equal(d$SaintScore, d$fdr)))
})

test_that("SAINT-shaped producer: declared mapping round-trips", {
  skip_if_no_anndataR()
  eds <- build_saint()
  cm <- eds$contrast_meta(eds$primary_contrast())
  expect_identical(cm$score_label, "SaintScore")
  expect_null(cm$score_kind) # retired token
  # The mapping lives under the distinct uns$exploreDE$mapping key: the
  # overrides in the shared default, the dictionary-detected score's source
  # column (its display label) per contrast.
  mp <- eds$backend()$uns$exploreDE$mapping$de
  expect_identical(mp$default$effect_log2fc_col, "log2_EFCs")
  expect_identical(mp$default$score_fdr_col, "BFDR")
  expect_null(mp$default$score_kind)
  expect_identical(mp$contrasts$baita_vs_egfp$score_label, "SaintScore")
  expect_identical(mp$contrasts$baita_vs_egfp$score_col, "SaintScore")
})

test_that("SAINT-shaped producer: enrichment selections threshold on FDR", {
  skip_if_no_anndataR()
  eds <- build_saint()
  ei <- eds$enrichment_input(eds$primary_contrast())
  d <- eds$de(eds$primary_contrast())
  sig_up <- d$feature_id[!is.na(d$fdr) & d$fdr < 0.05 & d$log2Ratio > 0]
  expect_setequal(ei$selections$upGenes, sig_up)
})

test_that("SAINT-shaped producer with a correct explicit de_columns mapping: no unresolved-column warning", {
  skip_if_no_anndataR()
  warnings_seen <- character()
  withCallingHandlers(
    build_saint(),
    warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("could not resolve", warnings_seen, fixed = TRUE)))
})

test_that("SAINT-shaped producer with NO de_columns at all now auto-resolves via the broadened pattern dictionary", {
  # The flagship motivating case: log2_EFCs/BFDR/SaintScore all carry their
  # concept as a SUBSTRING ("log2", "fdr", "score"), which the broadened
  # patterns in column_patterns.json now catch with zero explicit mapping.
  skip_if_no_anndataR()
  s <- make_saint_like()
  out <- withr::local_tempfile(fileext = ".h5ad")
  warnings_seen <- character()
  withCallingHandlers(
    build_explore_h5ad(
      list(intensities = s$intensities),
      out = out,
      omics = "proteomics",
      feature_level = "protein",
      coldata = s$coldata,
      rowdata = s$rowdata,
      de = s$de
    ), # NO de_columns
    warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("could not resolve", warnings_seen, fixed = TRUE)))
  eds <- new_explore_dataset(out)
  d <- eds$de(eds$primary_contrast())
  expect_false(all(is.na(d$effect_log2fc)))
  expect_false(all(is.na(d$score_fdr)))
  expect_false(all(is.na(d$SaintScore)))
  expect_false(eds$has_pvalue()) # SAINT genuinely has no p-value column
  # Regression: a dictionary-detected score used to reach varm but carried no
  # display label, so the app never surfaced it (no DE-table column, no
  # volcano score axis).
  expect_identical(eds$de_display_extras(), "SaintScore")
})

test_that("a DE table whose columns carry NO textual signal at all still warns loudly instead of going silently all-NA", {
  skip_if_no_anndataR()
  s <- make_saint_like()
  opaque_de <- lapply(s$de, function(d) {
    setNames(d, c("xq7_metric", "zzflag", "weird_col", "nrPeptides"))
  })
  out <- withr::local_tempfile(fileext = ".h5ad")
  # NO de_columns, and NO recognisable names: one warning per DE table
  warnings <- capture_warnings(
    build_explore_h5ad(
      list(intensities = s$intensities),
      out = out,
      omics = "proteomics",
      feature_level = "protein",
      coldata = s$coldata,
      rowdata = s$rowdata,
      de = opaque_de
    )
  )
  expect_length(warnings, length(opaque_de))
  expect_match(warnings, "could not resolve effect_log2fc and score_fdr", all = TRUE)
  eds <- new_explore_dataset(out)
  d <- eds$de(eds$primary_contrast())
  expect_true(all(is.na(d$effect_log2fc)))
  expect_true(all(is.na(d$score_fdr)))
})

# ---- factor level ORDER (regression) ----------------------------------------

test_that("an explicit factor level order is not alphabetised by the constructor", {
  skip_if_no_anndataR()
  # Regression: the constructor used to do factor(as.character(x)), which
  # discards the levels of a column that is ALREADY a factor and re-derives
  # them alphabetically. Level order drives boxplot x-axis order, legend order
  # and group colours, so a "0h, 6h, 24h" time course silently plotted as
  # "0h, 24h, 6h" -- no error, just a wrong picture.
  for (lv in list(
    c("0h", "6h", "24h"), # alphabetical != intended
    c("low", "mid", "high"), # semantic: no sort can recover it
    c("WT", "KO")
  )) {
    n <- 2L * length(lv)
    cd <- data.frame(g = factor(rep(lv, each = 2), levels = lv))
    m <- matrix(
      stats::rpois(50 * n, 100),
      nrow = 50,
      dimnames = list(sprintf("G%02d", 1:50), sprintf("S%d", seq_len(n)))
    )
    rownames(cd) <- colnames(m)
    out <- withr::local_tempfile(fileext = ".h5ad")
    build_explore_h5ad(m, out = out, omics = "rnaseq", coldata = cd, organism = "Homo sapiens")
    expect_identical(new_explore_dataset(out)$factor_levels("g"), lv, info = paste(lv, collapse = ","))
  }
})

test_that("levels derived from a character column use mixedsort, not sort", {
  skip_if_no_anndataR()
  # No explicit levels to honour, so the order has to be derived. mixedsort
  # reads the embedded numbers the way a human does; sort() would give
  # "0h, 24h, 6h". Matches ExploreDatasetSE_Proteomics's samples(), so the
  # h5ad and SE backends agree rather than diverge.
  cd <- data.frame(g = rep(c("0h", "6h", "24h"), each = 2), stringsAsFactors = FALSE)
  m <- matrix(stats::rpois(300, 100), nrow = 50, dimnames = list(sprintf("G%02d", 1:50), sprintf("S%d", 1:6)))
  rownames(cd) <- colnames(m)
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(m, out = out, omics = "rnaseq", coldata = cd, organism = "Homo sapiens")
  expect_identical(new_explore_dataset(out)$factor_levels("g"), c("0h", "6h", "24h"))
})

test_that("unused levels are dropped even when the order is honoured", {
  skip_if_no_anndataR()
  # Keeping the declared order must not resurrect levels no sample uses, or
  # plots gain empty groups.
  cd <- data.frame(g = factor(rep(c("zeta", "beta"), each = 3), levels = c("zeta", "beta", "never_used")))
  m <- matrix(stats::rpois(300, 100), nrow = 50, dimnames = list(sprintf("G%02d", 1:50), sprintf("S%d", 1:6)))
  rownames(cd) <- colnames(m)
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(m, out = out, omics = "rnaseq", coldata = cd, organism = "Homo sapiens")
  expect_identical(new_explore_dataset(out)$factor_levels("g"), c("zeta", "beta"))
})

# ---- tidy enrichment mirror (plans/exploredelight/enrichment_detach_plan.md) ---------------

# Minimal real clusterProfiler S4 objects. Constructed rather than fixtured
# because the point under test is the S4 -> tidy derivation, not the contents.
.fake_enrich <- function(cls = "enrichResult", padj = c(.001, .09, .6)) {
  testthat::skip_if_not_installed("DOSE") # loads the class definitions
  methods::new(
    cls,
    result = data.frame(
      ID = sprintf("GO:%04d", seq_along(padj)),
      Description = sprintf("term %d", seq_along(padj)),
      pvalue = padj / 10,
      p.adjust = padj,
      Count = seq_along(padj),
      stringsAsFactors = FALSE
    )
  )
}

# GSEA-shaped stand-in, exercising the columns hypergeo2/gsea2 UI migration
# actually reads (enrichmentScore/NES/qvalue/core_enrichment/setSize) — the
# existing .fake_enrich() only covers ORA columns.
.fake_gsea_enrich <- function(cls = "gseaResult", n = 3, padj = c(.001, .02, .4)) {
  testthat::skip_if_not_installed("DOSE") # loads the class definitions
  methods::new(
    cls,
    result = data.frame(
      ID = sprintf("GS%04d", seq_len(n)),
      Description = sprintf("gene set %d", seq_len(n)),
      enrichmentScore = seq(0.3, 0.7, length.out = n),
      NES = seq(-2, 2, length.out = n),
      pvalue = padj[seq_len(n)] / 10,
      p.adjust = padj[seq_len(n)],
      qvalue = padj[seq_len(n)],
      setSize = 10 * seq_len(n),
      core_enrichment = sprintf("Gene%03d/Gene%03d", seq_len(n), seq_len(n) + 1),
      stringsAsFactors = FALSE
    )
  )
}

.toy_with_pathways <- function(pathways, env = parent.frame(), ...) {
  dds <- make_toy_dds(n_genes = 80)
  res <- DESeq2::results(dds, contrast = c("condition", "treated", "control"))
  out <- withr::local_tempfile(fileext = ".h5ad", .local_envir = env)
  build_explore_h5ad(
    dds,
    out = out,
    omics = "rnaseq",
    de = list(treated_vs_control = res),
    pathways = list(treated_vs_control = pathways),
    organism = "Homo sapiens",
    ...
  )
  out
}

test_that("S4 enrichment is mirrored to a tidy table, native kept alongside", {
  skip_if_no_anndataR()
  out <- .toy_with_pathways(list(ora = .fake_enrich()))
  e <- new_explore_dataset(out)

  d <- e$enrichment_table("treated_vs_control", "ora")
  expect_s3_class(d, "data.frame")
  expect_true(all(c("ID", "Description", "pvalue", "p.adjust", "method", "ontology") %in% colnames(d)))
  # enrichment() must be untouched -- consumers still on the S4 path keep working
  # while the migration proceeds tab by tab.
  expect_length(e$enrichment("treated_vs_control", "ora"), 1L)
})

test_that("column names stay clusterProfiler's, not the spec's snake_case", {
  skip_if_no_anndataR()
  # DECISION (2026-08-28): the 2026-04-17 AnnData spec proposed p_adjust /
  # gene_ratio; we keep p.adjust / GeneRatio because every consuming module
  # already reads those and the goal is dropping the dependency, not renaming
  # the vocabulary. Pinned here so a future "tidy-up" cannot silently break the
  # four tabs that read them.
  out <- .toy_with_pathways(list(ora = .fake_enrich()))
  d <- new_explore_dataset(out)$enrichment_table("treated_vs_control", "ora")
  expect_true("p.adjust" %in% colnames(d))
  expect_false("p_adjust" %in% colnames(d))
})

test_that("every term is stored by default, and none is called significant above 0.05", {
  skip_if_no_anndataR()
  out <- .toy_with_pathways(list(ora = .fake_enrich(padj = c(.001, .09, .6))))
  e <- new_explore_dataset(out)
  expect_equal(nrow(e$enrichment_table("treated_vs_control", "ora")), 3L)
  expect_true(is.na(e$enrichment_filter()))
  expect_equal(.enr_fdr_thresh(e, "ora"), 0.05)
})

test_that("the tidy mirror is filtered at enrichment_padj_max and says so", {
  skip_if_no_anndataR()
  out <- .toy_with_pathways(list(ora = .fake_enrich(padj = c(.001, .09, .6))), enrichment_padj_max = 0.1)
  e <- new_explore_dataset(out)
  d <- e$enrichment_table("treated_vs_control", "ora")
  expect_equal(nrow(d), 2L) # 0.6 dropped
  expect_lte(max(d$p.adjust), 0.1)
  # Recording the threshold is not decoration: without it an absent row is
  # ambiguous between "cut by the writer", "not significant" and "never run".
  expect_equal(e$enrichment_filter(), 0.1)
})

test_that("enrichment_fdr sets the significance thresholds without dropping terms", {
  skip_if_no_anndataR()
  out <- .toy_with_pathways(
    list(ora = .fake_enrich(padj = c(.001, .09, .6)), gsea = .fake_gsea_enrich()),
    enrichment_fdr = list(ora = 0.01, gsea = 0.1)
  )
  e <- new_explore_dataset(out)
  expect_equal(nrow(e$enrichment_table("treated_vs_control", "ora")), 3L)
  expect_equal(.enr_fdr_thresh(e, "ora"), 0.01)
  expect_equal(.enr_fdr_thresh(e, "gsea"), 0.1)
})

test_that("the filter threshold is caller-controllable", {
  skip_if_no_anndataR()
  out <- .toy_with_pathways(list(ora = .fake_enrich(padj = c(.001, .09, .6))), enrichment_padj_max = 1)
  e <- new_explore_dataset(out)
  expect_equal(nrow(e$enrichment_table("treated_vs_control", "ora")), 3L)
  expect_equal(e$enrichment_filter(), 1)
})

test_that("ORA and GSEA can each have their own threshold, and both are recorded", {
  skip_if_no_anndataR()
  # ezRun passes list(ora = fdrThreshORA, gsea = fdrThreshGSEA); the app reads
  # the per-method value back as its significance threshold.
  out <- .toy_with_pathways(
    list(ora = .fake_enrich(padj = c(.001, .03, .6)), gsea = .fake_gsea_enrich(padj = c(.001, .02, .4))),
    enrichment_padj_max = list(ora = 0.01, gsea = 0.05)
  )
  e <- new_explore_dataset(out)
  expect_equal(nrow(e$enrichment_table("treated_vs_control", "ora")), 1L)
  expect_equal(nrow(e$enrichment_table("treated_vs_control", "gsea")), 2L)
  f <- e$enrichment_filter()
  expect_equal(f$ora, 0.01)
  expect_equal(f$gsea, 0.05)
})

test_that("nested ORA/GSEA structure survives as an `ontology` column", {
  skip_if_no_anndataR()
  # The SUSHI shape is BP/MF/CC x up/down/both. That nesting used to live in
  # the list structure eds_flatten_cp_results() walked; in the tidy form it has
  # to become data or it is lost.
  out <- .toy_with_pathways(list(
    ora = list(
      BP = list(upGenes = .fake_enrich(), downGenes = .fake_enrich()),
      MF = list(upGenes = .fake_enrich())
    )
  ))
  d <- new_explore_dataset(out)$enrichment_table("treated_vs_control", "ora")
  # No "ora/" prefix: `method` already carries the kind, and the stored and
  # derived paths must agree on this string or the same dataset would report
  # different ontologies depending on whether it has a tidy block.
  expect_setequal(unique(d$ontology), c("BP/upGenes", "BP/downGenes", "MF/upGenes"))
  expect_identical(unique(d$method), "ora")
})

test_that("enrichment_table() round-trips GSEA columns end to end", {
  skip_if_no_anndataR()
  # The existing GSEA coverage above only asserts row count / ontology / method
  # -- nothing previously checked that the columns the migrated GSEA tab
  # actually reads (enrichmentScore/NES/qvalue/core_enrichment/setSize) survive
  # the S4 -> tidy round trip.
  out <- .toy_with_pathways(list(gsea = .fake_gsea_enrich()), enrichment_padj_max = 1)
  e <- new_explore_dataset(out)
  d <- e$enrichment_table("treated_vs_control", "gsea")
  expect_s3_class(d, "data.frame")
  expect_equal(nrow(d), 3L)
  for (col in c("enrichmentScore", "NES", "qvalue", "core_enrichment", "setSize")) {
    expect_true(col %in% colnames(d), info = col)
  }
  expect_identical(unique(d$method), "gsea")
})

test_that("a nested tree of PLAIN data.frames (no clusterProfiler object anywhere) flattens and never touches enrichment_native", {
  skip_if_no_anndataR()
  # A BYO producer's own tidy ORA table, nested the same BP/MF/CC x up/down
  # shape a SUSHI producer would use -- but with plain data.frame leaves, not
  # clusterProfiler objects. eds_flatten_cp_results() used to recurse INTO a
  # data.frame leaf (a data.frame is itself a list-of-columns in R) instead of
  # treating it as a leaf, so this data silently vanished. Regression test for
  # that fix (R/utils_explore_dataset.R, R/build_explore_h5ad.R).
  leaf <- function(n) {
    data.frame(
      ID = paste0("GO:", seq_len(n)),
      Description = paste0("term", seq_len(n)),
      p.adjust = seq_len(n) / (n + 1),
      stringsAsFactors = FALSE
    )
  }
  ora <- list(BP = list(upGenes = leaf(3), downGenes = leaf(2)), MF = list(upGenes = leaf(1)))
  out <- .toy_with_pathways(list(ora = ora))
  e <- new_explore_dataset(out)

  d <- e$enrichment_table("treated_vs_control", "ora")
  expect_setequal(unique(d$ontology), c("BP/upGenes", "BP/downGenes", "MF/upGenes"))
  expect_equal(nrow(d), 3 + 2 + 1)

  # No clusterProfiler object anywhere in the tree -> nothing to serialise, so
  # the native-only accessor stays empty and the file carries no native blob.
  expect_length(e$enrichment("treated_vs_control", "ora"), 0L)
  expect_length(e$backend()$uns$enrichment_native, 0L)
})

test_that("serialised objects in older files (enrichment_native) are never unserialised", {
  skip_if_no_anndataR()
  # Files written before 2026-09-25 carry the clusterProfiler objects
  # themselves (gzip + base64 serialise) and, the oldest, no tidy block.
  # unserialize() on file content can run code, so the reader ignores them:
  # such a file shows no enrichment. Rebuild one by hand: the writer no longer
  # produces this format.
  obj <- .fake_enrich(padj = c(.001, .09, .6))
  out <- .toy_with_pathways(list(ora = obj))
  ad <- anndataR::read_h5ad(out, as = "InMemoryAnnData")
  ad$uns$enrichment <- list()
  ad$uns$enrichment_filter <- NULL
  ad$uns$enrichment_support <- NULL
  ad$uns$enrichment_native <- list(
    treated_vs_control = list(
      ora = jsonlite::base64_enc(memCompress(serialize(obj, NULL), "gzip"))
    )
  )
  old <- withr::local_tempfile(fileext = ".h5ad")
  anndataR::write_h5ad(ad, old, mode = "w")

  e <- new_explore_dataset(old)
  expect_false(e$has_enrichment())
  expect_identical(e$enrichment_kinds(), character(0))
  expect_length(e$enrichment("treated_vs_control", "ora"), 0L)
  # Decoding the payload would give 3 rows.
  expect_equal(NROW(e$enrichment_table("treated_vs_control", "ora")), 0L)
})

test_that("new files store no serialised objects; enrichment() rebuilds them from table + support block", {
  skip_if_no_anndataR()
  gs <- .mini_cp("gseaResult", 3)
  out <- .toy_with_pathways(list(
    ora = list(BP = list(upGenes = .mini_cp("enrichResult", 2))),
    gsea = list(BP = gs, MF = gs)
  ))
  e <- new_explore_dataset(out)
  u <- e$backend()$uns
  expect_length(u$enrichment_native, 0L)
  expect_identical(u$enrichment_support$treated_vs_control$ora$class, "enrichResult")
  sup <- u$enrichment_support$treated_vs_control$gsea
  expect_identical(sup$class, "gseaResult")
  expect_identical(unique(sup$gene_list$ontology), "*") # one shared ranked list, stored once
  expect_setequal(unique(sup$gene_sets$ID), gs@result$ID) # stored terms only

  g <- e$enrichment("treated_vs_control", "gsea")
  expect_setequal(names(g), c("gsea/BP", "gsea/MF"))
  expect_identical(g[["gsea/BP"]]@geneList, gs@geneList)
  expect_identical(g[["gsea/BP"]]@geneSets[gs@result$ID], gs@geneSets[gs@result$ID])
  expect_identical(g[["gsea/BP"]]@params$exponent, 1)
  expect_equal(g[["gsea/BP"]]@result[, colnames(gs@result)], gs@result, ignore_attr = TRUE)
  o <- e$enrichment("treated_vs_control", "ora")
  expect_identical(names(o), "ora/BP/upGenes")
  expect_true(methods::is(o[[1]], "enrichResult"))
})

test_that("enrichment_table() is empty, not an error, when nothing was run", {
  skip_if_no_anndataR()
  dds <- make_toy_dds(n_genes = 60)
  res <- DESeq2::results(dds, contrast = c("condition", "treated", "control"))
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(dds, out = out, omics = "rnaseq", de = list(treated_vs_control = res), organism = "Homo sapiens")
  e <- new_explore_dataset(out)
  expect_false(e$has_enrichment())
  expect_equal(nrow(e$enrichment_table("treated_vs_control", "ora")), 0L)
})

test_that("enrichment kinds count every contrast, not only the first", {
  skip_if_no_anndataR()
  dds <- make_toy_dds(n_genes = 80)
  out <- withr::local_tempfile(fileext = ".h5ad")
  # The ORA goes on the contrast that comes second both as written and
  # alphabetically (the order the contrasts are read back in), so the primary
  # contrast has none whichever order the reader uses.
  build_explore_h5ad(
    dds,
    out = out,
    omics = "rnaseq",
    de = list(
      control_vs_treated = DESeq2::results(dds, contrast = c("condition", "control", "treated")),
      treated_vs_control = DESeq2::results(dds, contrast = c("condition", "treated", "control"))
    ),
    pathways = list(treated_vs_control = list(ora = list(BP = list(upGenes = .mini_cp("enrichResult", 2))))),
    organism = "Homo sapiens"
  )
  e <- new_explore_dataset(out)
  expect_identical(e$primary_contrast(), "control_vs_treated")
  expect_identical(e$enrichment_kinds(), "ora")
  expect_true(e$has_enrichment())
  expect_length(e$enrichment("control_vs_treated", "ora"), 0L)
  expect_identical(names(e$enrichment("treated_vs_control", "ora")), "ora/BP/upGenes")
  expect_true(enrichment_available(e, "ora"))
  expect_false(enrichment_available(e, "gsea"))
})

test_that("enrichment_available() also sees results stored as tables only", {
  skip_if_no_anndataR()
  # Plain data.frame leaves get no support block, so enrichment_kinds() is
  # empty; the ORA tab reads them through enrichment_table() all the same.
  leaf <- data.frame(ID = "GO:1", Description = "term", p.adjust = 0.01, stringsAsFactors = FALSE)
  e <- new_explore_dataset(.toy_with_pathways(list(ora = list(BP = list(upGenes = leaf)))))
  expect_identical(e$enrichment_kinds(), character(0))
  expect_true(enrichment_available(e, "ora"))
  expect_false(enrichment_available(e, "gsea"))

  demo <- new_explore_dataset(fx_rnaseq_gene()$se)
  expect_true(enrichment_available(demo, "ora"))
  expect_true(enrichment_available(demo, "gsea"))
})

test_that("a counts-only file gets computed normalised + normalised_log2 assays", {
  # Regression: an h5ad with raw counts + DE but no normalised layer crashed the
  # DE QC tab ("Unknown computed assay: normalised").
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(p$counts, out = out, omics = "rnaseq", coldata = p$coldata)
  eds <- new_explore_dataset(out)
  expect_true(all(c("normalised", "normalised_log2") %in% eds$assay_names()))
  cts <- eds$assay("counts")
  norm <- eds$assay("normalised")
  expect_identical(dim(norm), dim(cts))
  sf <- DESeq2::estimateSizeFactorsForMatrix(cts)
  expect_equal(norm, sweep(cts, 2, sf, "/"))
  expect_equal(eds$assay("normalised_log2"), log2(norm + eds$background_expression()))
})

# ---- used_in_test: which features entered the test (spec §5) ----------------

test_that("eds_as_flag reads logical, 0/1, and text flags; unknown is not tested", {
  expect_identical(eds_as_flag(c(TRUE, FALSE, NA)), c(TRUE, FALSE, FALSE))
  expect_identical(eds_as_flag(c(1L, 0L, NA)), c(TRUE, FALSE, FALSE))
  expect_identical(eds_as_flag(c(1, 0)), c(TRUE, FALSE))
  expect_identical(eds_as_flag(c("TRUE", "false", "1", "0", "", NA)), c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(eds_as_flag(factor(c("TRUE", "FALSE"))), c(TRUE, FALSE))
})

test_that("SUSHI's usedInTest survives into the .h5ad and matches the SE backend", {
  skip_if_no_anndataR()
  se <- readRDS(system.file("examples/genomics/deResult.rds", package = "exploreDE"))
  rd <- SummarizedExperiment::rowData(se)
  out <- withr::local_tempfile(fileext = ".h5ad")
  suppressWarnings(build_explore_h5ad(
    x = list(counts = SummarizedExperiment::assay(se, "counts")),
    out = out,
    omics = "rnaseq",
    coldata = SummarizedExperiment::colData(se),
    rowdata = rd,
    factors = "Condition [Factor]",
    de = list(diff_vs_undiff = rd)
  ))

  eds_h5 <- new_explore_dataset(out)
  eds_se <- new_explore_dataset(se)
  d_h5 <- eds_h5$de(eds_h5$primary_contrast())
  d_se <- eds_se$de(eds_se$primary_contrast())
  expect_true("used_in_test" %in% colnames(d_h5))
  expect_type(d_h5$usedInTest, "logical")
  tested_h5 <- d_h5$feature_id[d_h5$usedInTest]
  tested_se <- d_se$feature_id[d_se$usedInTest %in% TRUE]
  expect_setequal(tested_h5, tested_se)
  # SUSHI gives untested genes a p-value, so the old p-value rule overcounted.
  expect_lt(length(tested_h5), sum(!is.na(d_h5$pValue)))
})

test_that("without used_in_test, a feature is tested when its p-value isn't NA", {
  skip_if_no_anndataR()
  dds <- make_toy_dds()
  res <- DESeq2::results(dds, contrast = c("condition", "treated", "control"))
  res$pvalue[1:5] <- NA # e.g. all-zero / outlier genes
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(dds, out = out, omics = "rnaseq", de = list(treated_vs_control = res))
  d <- new_explore_dataset(out)$de("treated_vs_control")
  expect_false("used_in_test" %in% colnames(d))
  expect_identical(d$usedInTest, !is.na(d$pValue))
})

test_that("a 0/1 used_in_test column (as some writers store booleans) reads as logical", {
  skip_if_no_anndataR()
  dds <- make_toy_dds()
  res <- as.data.frame(DESeq2::results(dds, contrast = c("condition", "treated", "control")))
  res$used_in_test <- rep(c(1L, 0L), length.out = nrow(res))
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(dds, out = out, omics = "rnaseq", de = list(treated_vs_control = res))

  adata <- anndataR::read_h5ad(out, as = "InMemoryAnnData")
  vm <- adata$varm
  vm$de_treated_vs_control$used_in_test <- as.integer(vm$de_treated_vs_control$used_in_test)
  adata$varm <- vm
  d <- new_explore_dataset(adata)$de("treated_vs_control")
  expect_type(d$usedInTest, "logical")
  expect_identical(sum(d$usedInTest), sum(res$used_in_test))
})

# ---- spec conformance: identity keys (reader) and on-disk layout (writer) ----

test_that("an AnnData without the exploreDE identity keys is refused, not read as RNA-seq", {
  skip_if_no_anndataR()
  p <- make_toy_pieces()
  ad <- anndataR::AnnData(
    X = t(p$counts),
    obs = p$coldata,
    var = data.frame(row.names = rownames(p$counts))
  )
  expect_error(new_explore_dataset(ad), "not an exploreDE/1.0 .h5ad.*schema_version")
})

test_that("a missing or unknown omics_type is refused", {
  skip_if_no_anndataR()
  pr <- make_toy_prot("protein")
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(pr$intensities, out = out, omics = "proteomics", coldata = pr$coldata, rowdata = pr$rowdata)
  ad <- anndataR::read_h5ad(out, as = "InMemoryAnnData")
  u <- ad$uns
  u$omics_type <- NULL
  ad$uns <- u
  expect_error(new_explore_dataset(ad), "omics_type")
  u$omics_type <- "Proteomics"
  ad$uns <- u
  expect_error(new_explore_dataset(ad), "omics_type")
})

test_that("proteomics files carry the spec's layer names: intensities, intensities_raw", {
  skip_if_no_anndataR()
  pr <- make_toy_prot("protein")
  one <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(pr$intensities, out = one, omics = "proteomics", coldata = pr$coldata, rowdata = pr$rowdata)
  expect_identical(names(anndataR::read_h5ad(one, as = "InMemoryAnnData")$layers), "intensities")

  two <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    list(raw = 2^pr$intensities, transformed = pr$intensities),
    out = two,
    omics = "proteomics",
    coldata = pr$coldata,
    rowdata = pr$rowdata
  )
  expect_setequal(names(anndataR::read_h5ad(two, as = "InMemoryAnnData")$layers), c("intensities_raw", "intensities"))
  e <- new_explore_dataset(two)
  expect_equal(sort(as.vector(e$assay("intensities"))), sort(as.vector(pr$intensities)))
})

test_that("a SummarizedExperiment builds with every assay under its layer name", {
  skip_if_no_anndataR()
  pr <- make_toy_prot("protein")
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(rawData = 2^pr$intensities, transformedData = pr$intensities),
    colData = pr$coldata,
    rowData = pr$rowdata
  )
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(se, out = out, omics = "proteomics")
  expect_setequal(names(anndataR::read_h5ad(out, as = "InMemoryAnnData")$layers), c("intensities_raw", "intensities"))
  e <- new_explore_dataset(out)
  expect_equal(sort(as.vector(e$assay("intensities"))), sort(as.vector(pr$intensities)))
  expect_setequal(e$samples()$group, c("A", "B"))
})

test_that("a SummarizedExperiment needs named assays unless it has only one", {
  skip_if_no_anndataR()
  pr <- make_toy_prot("protein")
  out <- withr::local_tempfile(fileext = ".h5ad")
  two <- SummarizedExperiment::SummarizedExperiment(
    assays = list(2^pr$intensities, pr$intensities),
    colData = pr$coldata
  )
  expect_error(build_explore_h5ad(two, out = out, omics = "proteomics"), "name the assays")

  one <- SummarizedExperiment::SummarizedExperiment(assays = list(pr$intensities), colData = pr$coldata)
  build_explore_h5ad(one, out = out, omics = "proteomics")
  expect_identical(names(anndataR::read_h5ad(out, as = "InMemoryAnnData")$layers), "intensities")
})

test_that("contrast groups must be levels of a factor; model is written only for DESeq2 results", {
  skip_if_no_anndataR()
  dds <- make_toy_dds()
  res <- DESeq2::results(dds, contrast = c("condition", "treated", "control"))
  out <- withr::local_tempfile(fileext = ".h5ad")
  expect_error(
    build_explore_h5ad(dds, out = out, omics = "rnaseq", de = list(contrast1 = res)),
    "<test>_vs_<reference>"
  )
  expect_error(
    build_explore_h5ad(dds, out = out, omics = "rnaseq", de = list(Treat_vs_Ctrl = res)),
    "condition: "
  )

  build_explore_h5ad(dds, out = out, omics = "rnaseq", de = list(treated_vs_control = res))
  d <- anndataR::read_h5ad(out, as = "InMemoryAnnData")$uns$de$treated_vs_control
  expect_identical(c(d$test_group, d$reference_group, d$factor_used), c("treated", "control", "factor_condition"))
  expect_identical(d$model, "DESeq2")

  build_explore_h5ad(dds, out = out, omics = "rnaseq", de = list(treated_vs_control = as.data.frame(res)))
  d <- anndataR::read_h5ad(out, as = "InMemoryAnnData")$uns$de$treated_vs_control
  expect_null(d$model)
  expect_null(d$assay_used)
})

test_that("enrichment_filter records padj_max only for tables that were filtered", {
  skip_if_no_anndataR()
  tab <- data.frame(ID = c("GO:1", "GO:2"), Description = c("a", "b"), p.adjust = c(0.01, 0.9))
  out <- .toy_with_pathways(list(ora = tab))
  u <- anndataR::read_h5ad(out, as = "InMemoryAnnData")$uns
  expect_null(u$enrichment_filter$padj_max)
  expect_equal(nrow(u$enrichment$treated_vs_control$ora), 2L) # stored as given
})

test_that("build_explore_h5ad has no gene_symbol argument", {
  expect_false("gene_symbol" %in% names(formals(build_explore_h5ad)))
})

test_that("an obs column 'organism part' is not taken for the organism", {
  p <- make_toy_pieces()
  coldata <- p$coldata
  coldata[["organism part"]] <- "liver"
  f <- tempfile(fileext = ".h5ad")
  build_explore_h5ad(p$counts, out = f, omics = "rnaseq", coldata = coldata, factors = "condition")
  eds <- new_explore_dataset(f)
  expect_true(is.na(eds$organism()))
})

test_that("a file written without ref_build has no reference build, not the text 'NA'", {
  p <- make_toy_pieces()
  f <- tempfile(fileext = ".h5ad")
  build_explore_h5ad(p$counts, out = f, omics = "rnaseq", coldata = p$coldata)
  expect_true(is.na(new_explore_dataset(f)$ref_build()))
  g <- tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    p$counts,
    out = g,
    omics = "rnaseq",
    coldata = p$coldata,
    ref_build = "Homo_sapiens/GENCODE/GRCh38.p13"
  )
  expect_identical(new_explore_dataset(g)$ref_build(), "Homo_sapiens/GENCODE/GRCh38.p13")
})

test_that("format() says (none) for a dataset without contrasts", {
  p <- make_toy_pieces()
  f <- tempfile(fileext = ".h5ad")
  build_explore_h5ad(p$counts, out = f, omics = "rnaseq", coldata = p$coldata)
  expect_true(any(grepl("primary_contrast: (none)", format(new_explore_dataset(f)), fixed = TRUE)))
})

test_that("enrichment_input() fails on an unknown contrast, as de() does", {
  p <- make_toy_pieces()
  f <- tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    p$counts,
    out = f,
    omics = "rnaseq",
    coldata = p$coldata,
    de = list(treated_vs_control = p$de_df),
    de_columns = list(effect_log2fc = "LFC", score_pvalue = "P", score_fdr = "Q")
  )
  eds <- new_explore_dataset(f)
  expect_error(eds$enrichment_input("no_such_contrast"))
  expect_error(eds$de("no_such_contrast"))
})

test_that("every enrichment method other than gsea counts as ORA, as the reader treats it", {
  p <- make_toy_pieces()
  f <- tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    p$counts,
    out = f,
    omics = "rnaseq",
    coldata = p$coldata,
    de = list(treated_vs_control = p$de_df),
    de_columns = list(effect_log2fc = "LFC", score_pvalue = "P", score_fdr = "Q"),
    pathways = list(treated_vs_control = list(enricher = list(BP = .mini_cp("enrichResult", 3))))
  )
  expect_identical(new_explore_dataset(f)$enrichment_kinds(), "ora")
})

test_that("metabolomics values are intensities, not counts", {
  expect_identical(values_word("metabolomics"), "Intensities")
  expect_identical(values_word("proteomics"), "Counts")
  expect_identical(values_word("RNASeq"), "Counts")
  expect_identical(values_word("metabolomics", "count method"), "intensity type")
  expect_identical(values_word("RNASeq", "count method"), "count method")
  expect_match(as.character(values_span("count method")), 'class="values-word-count-method"', fixed = TRUE)
})
