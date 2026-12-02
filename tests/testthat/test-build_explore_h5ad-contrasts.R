# -----------------------------------------------------------------------------
# Several methods for the same group pair in one file: build_explore_h5ad(
# contrasts = ...) states each contrast's groups, model, and thresholds, so
# its name is free text (R/build_explore_h5ad.R; reader R/ExploreDatasetH5AD.R)
# -----------------------------------------------------------------------------

# Toy AP-MS order: Three groups of three samples, intensities, and the five
# analyses of WT_tuft vs cKO_tuft that o43844 has: prolfquapp's lm and limma,
# each unpaired and paired, and SAINTexpress (its own columns).
apms_pieces <- function() {
  set.seed(11)
  n <- 30L
  m <- matrix(stats::rnorm(n * 9L, 20, 2), nrow = n)
  rownames(m) <- sprintf("P%03d", seq_len(n))
  colnames(m) <- sprintf("S%02d", 1:9)
  coldata <- data.frame(
    row.names = colnames(m),
    G_ = rep(c("WT_tuft", "cKO_tuft", "cKO_crypt"), each = 3L),
    subject = rep(c("m1", "m2", "m3"), 3L)
  )
  rowdata <- data.frame(row.names = rownames(m), gene_name = sprintf("Gene%03d", seq_len(n)))
  prolfqua <- function() {
    data.frame(row.names = rownames(m), diff = stats::rnorm(n), p.value = stats::runif(n), FDR = stats::runif(n))
  }
  saint <- data.frame(
    row.names = rownames(m),
    Bait = "WT_tuft",
    avgAbd = stats::runif(n, 1, 100),
    log2_EFCs = stats::rnorm(n, 2),
    SaintScore = stats::runif(n),
    BFDR = stats::runif(n)
  )
  de <- list(
    WT_tuft_vs_cKO_tuft_lm = prolfqua(),
    WT_tuft_vs_cKO_tuft_paired_lm = prolfqua(),
    WT_tuft_vs_cKO_tuft_limma = prolfqua(),
    WT_tuft_vs_cKO_tuft_paired_limma = prolfqua(),
    WT_tuft_vs_cKO_tuft_SAINT = saint
  )
  pair <- function(model, thresholds = NULL) {
    c(list(factor = "G_", test = "WT_tuft", reference = "cKO_tuft", model = model), list(thresholds = thresholds))
  }
  contrasts <- list(
    WT_tuft_vs_cKO_tuft_lm = pair("lm_impute", list(fdr = 0.05, log2fc = 1)),
    WT_tuft_vs_cKO_tuft_paired_lm = pair("lm_impute paired"),
    WT_tuft_vs_cKO_tuft_limma = pair("limma", list(fdr = 0.05, log2fc = 1)),
    WT_tuft_vs_cKO_tuft_paired_limma = pair("limma paired"),
    WT_tuft_vs_cKO_tuft_SAINT = pair("SAINTexpress", list(fdr = 0.01))
  )
  list(m = m, coldata = coldata, rowdata = rowdata, de = de, contrasts = contrasts)
}

build_apms <- function(p = apms_pieces(), ..., env = parent.frame()) {
  out <- withr::local_tempfile(fileext = ".h5ad", .local_envir = env)
  build_explore_h5ad(
    list(intensities = p$m),
    out = out,
    omics = "proteomics",
    coldata = p$coldata,
    rowdata = p$rowdata,
    de = p$de,
    ...
  )
  out
}

test_that("five methods of one group pair build into one file and read back with their groups and models", {
  testthat::skip_if_not_installed("anndataR")
  p <- apms_pieces()
  eds <- new_explore_dataset(build_apms(p, contrasts = p$contrasts))
  expect_setequal(eds$contrasts(), names(p$de)) # the file lists them alphabetically
  for (cn in names(p$de)) {
    cm <- eds$contrast_meta(cn)
    expect_identical(cm$test_group, "WT_tuft", info = cn)
    expect_identical(cm$reference_group, "cKO_tuft", info = cn)
    expect_identical(cm$reference_groups, "cKO_tuft", info = cn)
    expect_identical(cm$method, p$contrasts[[cn]]$model, info = cn)
  }
  uns <- eds$backend()$uns$de
  expect_identical(uns$wt_tuft_vs_cko_tuft_saint$model, "SAINTexpress")
  expect_identical(uns$wt_tuft_vs_cko_tuft_saint$factor_used, "factor_G_")
  expect_identical(uns$wt_tuft_vs_cko_tuft_saint$contrast_formula, "WT_tuft_vs_cKO_tuft_SAINT")
})

test_that("each contrast's thresholds are stored and used, falling back to today's values", {
  testthat::skip_if_not_installed("anndataR")
  p <- apms_pieces()
  eds <- new_explore_dataset(build_apms(p, contrasts = p$contrasts))
  expect_equal(eds$contrast_meta("WT_tuft_vs_cKO_tuft_lm")$thresholds$log2fc, 1)
  expect_equal(eds$contrast_meta("WT_tuft_vs_cKO_tuft_lm")$thresholds$fdr, 0.05)
  expect_equal(eds$contrast_meta("WT_tuft_vs_cKO_tuft_SAINT")$thresholds$fdr, 0.01)
  expect_equal(eds$contrast_meta("WT_tuft_vs_cKO_tuft_SAINT")$thresholds$log2fc, 0) # not stated
  expect_equal(eds$contrast_meta("WT_tuft_vs_cKO_tuft_paired_lm")$thresholds, list(fdr = 0.05, log2fc = 0, go_p = 0.01))
  # enrichment_input() selects at the contrast's own thresholds
  de <- eds$de("WT_tuft_vs_cKO_tuft_lm")
  up <- de$feature_id[!is.na(de$score_fdr) & de$score_fdr < 0.05 & de$effect_log2fc > 1]
  expect_setequal(eds$enrichment_input("WT_tuft_vs_cKO_tuft_lm")$selections$upGenes, up)
})

test_that("SAINT's log2_EFCs, BFDR, and SaintScore map through the dictionary, with no p-value", {
  testthat::skip_if_not_installed("anndataR")
  p <- apms_pieces()
  eds <- new_explore_dataset(build_apms(p, contrasts = p$contrasts))
  de <- eds$de("WT_tuft_vs_cKO_tuft_SAINT")
  src <- p$de$WT_tuft_vs_cKO_tuft_SAINT[de$feature_id, ]
  expect_equal(de$effect_log2fc, src$log2_EFCs)
  expect_equal(de$score_fdr, src$BFDR)
  expect_true(all(is.na(de$score_pvalue)))
  expect_identical(eds$contrast_meta("WT_tuft_vs_cKO_tuft_SAINT")$score_label, "SaintScore")
  expect_equal(de$SaintScore, src$SaintScore)
  # The prolfquapp tables map as usual
  lm <- eds$de("WT_tuft_vs_cKO_tuft_lm")
  expect_equal(lm$effect_log2fc, p$de$WT_tuft_vs_cKO_tuft_lm[lm$feature_id, "diff"])
})

test_that("pickers show the groups and the method, and the key stays the contrast name", {
  testthat::skip_if_not_installed("anndataR")
  p <- apms_pieces()
  eds <- new_explore_dataset(build_apms(p, contrasts = p$contrasts))
  expect_identical(eds$contrast_display("WT_tuft_vs_cKO_tuft_SAINT"), "WT_tuft vs cKO_tuft (SAINTexpress)")
  expect_identical(eds$contrast_display("WT_tuft_vs_cKO_tuft_paired_limma"), "WT_tuft vs cKO_tuft (limma paired)")
  # Titles and file names keep using the name
  expect_identical(eds$contrast_label("WT_tuft_vs_cKO_tuft_SAINT"), "WT_tuft_vs_cKO_tuft_SAINT")
  # Two contrasts that would read the same keep their names
  p$contrasts$WT_tuft_vs_cKO_tuft_paired_lm$model <- "lm_impute"
  eds2 <- new_explore_dataset(build_apms(p, contrasts = p$contrasts))
  expect_identical(eds2$contrast_display("WT_tuft_vs_cKO_tuft_lm"), "WT_tuft_vs_cKO_tuft_lm")
  expect_identical(eds2$contrast_display("WT_tuft_vs_cKO_tuft_paired_lm"), "WT_tuft_vs_cKO_tuft_paired_lm")
  expect_identical(eds2$contrast_display("WT_tuft_vs_cKO_tuft_SAINT"), "WT_tuft vs cKO_tuft (SAINTexpress)")
})

test_that("SAINT against pooled controls keeps every control level, and no single reference", {
  testthat::skip_if_not_installed("anndataR")
  p <- apms_pieces()
  p$contrasts$WT_tuft_vs_cKO_tuft_SAINT$reference <- c("cKO_tuft", "cKO_crypt")
  eds <- new_explore_dataset(build_apms(p, contrasts = p$contrasts))
  cm <- eds$contrast_meta("WT_tuft_vs_cKO_tuft_SAINT")
  expect_identical(cm$reference_group, NA_character_)
  expect_identical(cm$reference_groups, c("cKO_tuft", "cKO_crypt"))
  expect_identical(eds$contrast_display("WT_tuft_vs_cKO_tuft_SAINT"), "WT_tuft vs pooled controls (SAINTexpress)")
  rec <- legacy_multi_contrast_from_eds(eds, "WT_tuft_vs_cKO_tuft_SAINT")
  expect_identical(rec$designLevels, c("WT_tuft", NA_character_))
  expect_identical(rec$method, "SAINTexpress")
})

test_that("stated groups are checked against the factor's levels, with a clear error", {
  testthat::skip_if_not_installed("anndataR")
  p <- apms_pieces()
  bad <- p$contrasts
  bad$WT_tuft_vs_cKO_tuft_lm$reference <- "cKO_tuff"
  expect_error(
    build_apms(p, contrasts = bad),
    "'cKO_tuff'.*not a level of factor 'G_' \\(levels: WT_tuft, cKO_tuft, cKO_crypt\\)"
  )
  bad <- p$contrasts
  bad$WT_tuft_vs_cKO_tuft_lm$factor <- "Genotype"
  expect_error(build_apms(p, contrasts = bad), "no factor 'Genotype'")
  bad <- p$contrasts
  bad$WT_tuft_vs_cKO_tuft_lm$reference <- c("cKO_tuft", "WT_tuft")
  expect_error(build_apms(p, contrasts = bad), "both test and reference")
  bad <- p$contrasts
  names(bad)[1] <- "not_a_de_table"
  expect_error(build_apms(p, contrasts = bad), "no DE table named 'not_a_de_table'")
  for (th in list(list(p = 0.05), list(0.05), list(fdr = "0.05"), list(log2fc = c(1, 2)))) {
    bad <- p$contrasts
    bad$WT_tuft_vs_cKO_tuft_lm$thresholds <- th
    expect_error(build_apms(p, contrasts = bad), "thresholds must be list\\(fdr = <number>")
  }
  # Without `factor`, the factor holding both groups is found, as for a name
  auto <- p$contrasts
  auto$WT_tuft_vs_cKO_tuft_lm$factor <- NULL
  eds <- new_explore_dataset(build_apms(p, contrasts = auto))
  expect_identical(eds$backend()$uns$de$wt_tuft_vs_cko_tuft_lm$factor_used, "factor_G_")
})

test_that("without `contrasts`, names are split as before, with the same error", {
  testthat::skip_if_not_installed("anndataR")
  p <- apms_pieces()
  expect_error(
    build_apms(p),
    "name contrast 'WT_tuft_vs_cKO_tuft_lm' as '<test>_vs_<reference>', both groups levels of one factor"
  )
  p$de <- list(WT_tuft_vs_cKO_tuft = p$de$WT_tuft_vs_cKO_tuft_lm)
  eds <- new_explore_dataset(build_apms(p))
  cm <- eds$contrast_meta("WT_tuft_vs_cKO_tuft")
  expect_identical(c(cm$test_group, cm$reference_group), c("WT_tuft", "cKO_tuft"))
  expect_identical(eds$contrast_display("WT_tuft_vs_cKO_tuft"), "WT_tuft_vs_cKO_tuft")
  expect_equal(cm$thresholds, list(fdr = 0.05, log2fc = 0, go_p = 0.01))
})

test_that("an older file that recorded DESeq2 for every proteomics table reads no method, not DESeq2", {
  testthat::skip_if_not_installed("anndataR")
  p <- apms_pieces()
  p$de <- list(WT_tuft_vs_cKO_tuft_SAINT = p$de$WT_tuft_vs_cKO_tuft_SAINT)
  out <- build_apms(p, contrasts = p$contrasts["WT_tuft_vs_cKO_tuft_SAINT"])
  # As the o43844 files were written: The name split at its first _vs_, DESeq2
  ad <- anndataR::read_h5ad(out, as = "InMemoryAnnData")
  uns <- ad$uns
  uns$de$wt_tuft_vs_cko_tuft_saint$reference_group <- "cKO_tuft_SAINT"
  uns$de$wt_tuft_vs_cko_tuft_saint$model <- "DESeq2"
  uns$de$wt_tuft_vs_cko_tuft_saint$reference_groups <- NULL
  ad$uns <- uns
  anndataR::write_h5ad(ad, out, mode = "w")
  eds <- new_explore_dataset(out)
  cm <- eds$contrast_meta("WT_tuft_vs_cKO_tuft_SAINT")
  expect_true(is.na(cm$method))
  expect_identical(cm$reference_group, "cKO_tuft_SAINT") # as stored
  expect_identical(eds$contrast_display("WT_tuft_vs_cKO_tuft_SAINT"), "WT_tuft_vs_cKO_tuft_SAINT")
})

test_that("pathways of one method stay with it", {
  testthat::skip_if_not_installed("anndataR")
  p <- apms_pieces()
  ora <- data.frame(
    ID = c("GO:1", "GO:2"),
    Description = c("a", "b"),
    p.adjust = c(0.01, 0.02),
    pvalue = c(0.001, 0.002),
    ontology = "BP/upGenes",
    stringsAsFactors = FALSE
  )
  eds <- new_explore_dataset(build_apms(
    p,
    contrasts = p$contrasts,
    pathways = list(WT_tuft_vs_cKO_tuft_limma = list(ora = ora))
  ))
  enr <- eds$backend()$uns$enrichment
  expect_identical(names(enr), "wt_tuft_vs_cko_tuft_limma")
  expect_equal(nrow(eds$enrichment_table("WT_tuft_vs_cKO_tuft_limma", "ora")), 2L)
  for (cn in setdiff(names(p$de), "WT_tuft_vs_cKO_tuft_limma")) {
    tab <- eds$enrichment_table(cn, "ora")
    expect_true(is.null(tab) || !nrow(tab), info = cn)
  }
})

test_that("Multi DE records and a saved session keep each method apart", {
  testthat::skip_if_not_installed("anndataR")
  p <- apms_pieces()
  eds <- new_explore_dataset(build_apms(p, contrasts = p$contrasts))
  recs <- multi_records_from_dataset(eds, label = "search1", uploaded = TRUE)
  expect_setequal(names(recs), paste0("search1_", names(p$de)))
  expect_identical(
    vapply(recs, `[[`, "", "method")[paste0("search1_", names(p$de))],
    stats::setNames(vapply(p$contrasts, `[[`, "", "model"), paste0("search1_", names(p$de)))
  )
  expect_identical(recs[["search1_WT_tuft_vs_cKO_tuft_SAINT"]]$designLevels, c("WT_tuft", "cKO_tuft"))
  expect_identical(recs[["search1_WT_tuft_vs_cKO_tuft_SAINT"]]$contrastLabel, "WT_tuft vs cKO_tuft (SAINTexpress)")
  # Session: the selected contrast and the Multi DE datasets, by name
  saved <- save_state_multi_datasets(recs)
  bundle <- list(
    meta = list(app = "exploreDE", version = 1L, saved_at = Sys.time(), dataUrl = ""),
    inputs = list(contrastSelected = "WT_tuft_vs_cKO_tuft_paired_limma"),
    rv = list(),
    multi = list(datasets = saved, inputs = list())
  )
  f <- withr::local_tempfile(fileext = ".json")
  writeLines(save_state_to_json(bundle), f)
  back <- save_state_from_json(f)
  expect_identical(unlist(back$inputs$contrastSelected), "WT_tuft_vs_cKO_tuft_paired_limma")
  expect_identical(back$multi$datasets, saved)
  expect_true("WT_tuft_vs_cKO_tuft_paired_limma" %in% eds$contrasts())
})
