# -----------------------------------------------------------------------------
# ExploreDataset$feature_labels(): one label table per dataset, whatever the
# backend and feature kind. The rules themselves: test-feature_labels.R.
# -----------------------------------------------------------------------------

# A label table that names every feature of `eds` once.
expect_label_table <- function(eds) {
  tab <- eds$feature_labels()
  expect_setequal(tab$feature_id, eds$feature_ids())
  expect_identical(rownames(tab), tab$feature_id)
  expect_false(anyNA(tab$label) || anyNA(tab$label_protein))
  expect_false(anyDuplicated(tab$label) > 0)
  expect_false(anyDuplicated(tab$label_protein) > 0)
  expect_true(all(eds$feature_label_modes() %in% c("gene_name", "protein_Id", "feature_id")))
  invisible(tab)
}

prot_h5ad_eds <- function(flavour, env = parent.frame()) {
  pr <- make_toy_prot(flavour)
  out <- withr::local_tempfile(fileext = ".h5ad", .local_envir = env)
  build_explore_h5ad(
    pr$intensities,
    out = out,
    omics = "proteomics",
    coldata = pr$coldata,
    rowdata = pr$rowdata,
    feature_level = if (flavour == "peptide") "peptide"
  )
  new_explore_dataset(out)
}

test_that("RNA-seq, count QC and CRISPR features are their own labels", {
  for (fx in list(fx_rnaseq_gene(), fx_rnaseq_isoform(), fx_countqc(), fx_crispr_countqc())) {
    eds <- new_explore_dataset(fx$se)
    tab <- expect_label_table(eds)
    expect_identical(tab$label, tab$feature_id, label = fx$key)
    expect_identical(unname(eds$feature_label_modes()), "feature_id", label = fx$key)
  }
})

test_that("the proteomics example (no gene symbols) is labelled by accession", {
  se <- readRDS(system.file("examples", "proteomics", "SummarizedExperiment.rds", package = "exploreDE"))
  eds <- new_explore_dataset(se)
  tab <- expect_label_table(eds)
  expect_identical(unique(tab$kind), "protein")
  expect_true(all(is.na(tab$symbol)))
  expect_identical(tab$label, tab$label_protein)
  groups <- grepl(";", tab$feature_id, fixed = TRUE)
  expect_true(all(grepl(" \\+[0-9]+", tab$label[groups])))
  expect_identical(tab$label[!groups], tab$feature_id[!groups])
})

test_that("a prolfquapp >= 2.10 result without contrasts keeps its gene symbols", {
  se <- readRDS(system.file("examples", "proteomics", "SummarizedExperiment.rds", package = "exploreDE"))
  frame <- as.data.frame(SummarizedExperiment::rowData(se)$constrast_B_vs_A)
  annotation <- frame[, c("protein_Id", "IDcolumn", "description", "nrPeptides")]
  annotation$gene_name <- sprintf("GENE%04d", seq_len(nrow(annotation)))
  annotation$gene_name[1:2] <- c(NA, "")
  rownames(annotation) <- rownames(se)
  SummarizedExperiment::rowData(se)$constrast_B_vs_A <- NULL
  SummarizedExperiment::rowData(se)$annotation <- S4Vectors::DataFrame(annotation, check.names = FALSE)

  eds <- new_explore_dataset(se)
  expect_identical(eds$omics_class(), "proteomics")
  expect_length(eds$contrasts(), 0)
  f <- eds$features()
  expect_identical(f$feature_id, annotation$protein_Id)
  expect_identical(f$gene_name, annotation$gene_name)
  expect_identical(f$display_name[1:3], c(f$feature_id[1:2], "GENE0003"))
  tab <- expect_label_table(eds)
  expect_identical(tab$label[3], "GENE0003")
  expect_identical(names(eds$feature_label_modes())[1], "Gene Symbol")
  expect_identical(feature_search_default(tab), "gene_name")
  expect_true("GENE0003" %in% feature_search_names(tab, "gene_name"))
  expect_identical(resolve_features("GENE0003", tab), f$feature_id[3])
  expect_identical(rownames(eds$assay(eds$primary_assay_name())), f$feature_id)
  expect_true(validate_explore_dataset(eds, strict = FALSE)$ok)
})

test_that("real prolfquapp results: proteins, peptides and sites get unique, readable labels", {
  # workunit 355373: 47 proteins share their gene symbol with another
  eds <- new_explore_dataset(fx_proteomics_saint_pooled()$se)
  tab <- expect_label_table(eds)
  shared <- tab[tab$symbol %in% "glnA", ]
  expect_gt(nrow(shared), 1)
  expect_identical(shared$label, paste0("glnA (", shared$accession, ")"))
  expect_true("Gene Symbol" %in% names(eds$feature_label_modes()))

  pep <- new_explore_dataset(fx_proteomics_peptide()$se)
  tab <- expect_label_table(pep)
  expect_identical(unique(tab$kind), "peptide")
  named <- tab[!is.na(tab$symbol) & !is.na(tab$peptide) & nchar(tab$peptide) <= 20, ]
  expect_true(all(startsWith(named$label, paste0(named$symbol, " "))))
  expect_lt(stats::median(nchar(tab$label)), 30)

  ph <- new_explore_dataset(fx_proteomics_phospho()$se)
  tab <- expect_label_table(ph)
  expect_identical(unique(tab$kind), "phospho")
  known <- tab[!is.na(tab$site), ]
  expect_true(all(grepl("^[A-Z][0-9]+(/[A-Z][0-9]+)*$", known$site)))
  expect_lt(max(nchar(known$label)), 40)
})

test_that(".h5ad proteomics of every flavour is labelled from its var columns", {
  testthat::skip_if_not_installed("anndataR")
  prot <- expect_label_table(prot_h5ad_eds("protein"))
  # the toy has two features per protein and gene: told apart by accession,
  # then by number
  expect_identical(prot$label[1:2], c("Gene001 (P001)", "Gene001 (P001) #2"))
  expect_identical(prot$label_protein[1:2], c("P001", "P001 #2"))

  ph <- expect_label_table(prot_h5ad_eds("phospho"))
  expect_identical(unique(ph$kind), "phospho")
  expect_identical(ph["P001_S1", "label"], "Gene001 S1")
  expect_identical(ph["P001_S1", "label_protein"], "P001_S1")

  pep <- expect_label_table(prot_h5ad_eds("peptide"))
  expect_identical(unique(pep$kind), "peptide")
  expect_identical(pep["P001_PEP1", "label"], "Gene001 PEP1")
  expect_identical(pep["P001_PEP1", "label_protein"], "P001 PEP1")
  expect_identical(pep["P001_PEP1", "peptide"], "PEP1")
})

test_that("metabolomics features are labelled by name, the unnamed by id", {
  testthat::skip_if_not_installed("anndataR")
  mt <- make_toy_metab()
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    mt$intensities,
    out = out,
    omics = "metabolomics",
    coldata = mt$coldata,
    rowdata = mt$rowdata,
    de = mt$de
  )
  eds <- new_explore_dataset(out)
  tab <- expect_label_table(eds)
  expect_identical(tab["CD0001", "label"], "Metabolite 1")
  expect_identical(tab["CD0030", "label"], "CD0030")
  expect_identical(eds$feature_label_modes(), c(Name = "gene_name", "Feature ID" = "feature_id"))
})

test_that("a Multi DE record carries its dataset's label table", {
  se <- readRDS(system.file("examples", "proteomics", "SummarizedExperiment.rds", package = "exploreDE"))
  eds <- new_explore_dataset(se)
  rec <- legacy_multi_contrast_from_eds(eds, eds$primary_contrast())
  expect_identical(rec$featureLabels, eds$feature_labels())
  recs <- multi_records_from_dataset(eds)
  expect_identical(recs[[1]]$featureLabels, eds$feature_labels())
})

test_that("eds_display_name takes the first name a feature has, else its id", {
  expect_identical(
    eds_display_name(c("f1", "f2", "f3", "f4"), c("G1", NA, "", NA), c("P1", "P2", NA, "")),
    c("G1", "P2", "f3", "f4")
  )
  expect_identical(eds_display_name(c("f1", "f2"), NULL), c("f1", "f2"))
  expect_identical(eds_display_name(c("f1", "f2")), c("f1", "f2"))
  expect_identical(eds_display_name(character(0), NULL), character(0))
})
