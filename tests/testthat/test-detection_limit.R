# -----------------------------------------------------------------------------
# Imputed estimates and the detection limit (prolfqua lm_impute):
# R/detection_limit.R, ExploreDataset$has_imputed() / $detection_limit(), and
# the estimate_type / detection_limit the .h5ad writer stores.
# -----------------------------------------------------------------------------

# The package's example prolfqua SE (older prolfqua: modelName per row), and
# the same as prolfquapp >= 2.11 writes it: modelName "lm_impute" on every
# row, estimate_type saying which rows are imputed.
example_prot_se <- function() {
  readRDS(system.file("examples", "proteomics", "SummarizedExperiment.rds", package = "exploreDE"))
}
lm_impute_se <- function() {
  se <- example_prot_se()
  rd <- SummarizedExperiment::rowData(se)
  for (name in grep("^constrast_", names(rd), value = TRUE)) {
    frame <- rd[[name]]
    frame$estimate_type <- ifelse(grepl("^Imputed", frame$modelName), "lod_imputed", "observed")
    frame$modelName <- "lm_impute"
    SummarizedExperiment::rowData(se)[[name]] <- frame
  }
  se
}

test_that("de_is_imputed() reads estimate_type, else the older modelName rule", {
  new <- data.frame(estimate_type = c("observed", "lod_imputed", NA), modelName = "lm_impute")
  expect_identical(de_is_imputed(new), c(FALSE, TRUE, FALSE))
  old <- data.frame(modelName = c("Linear_Model_moderated", "Imputed_Mean_moderated"))
  expect_identical(de_is_imputed(old), c(FALSE, TRUE))
  expect_identical(de_is_imputed(data.frame(log2Ratio = 1:2)), c(FALSE, FALSE))
  expect_true(de_has_imputation_flag(new))
  expect_true(de_has_imputation_flag(old))
  expect_false(de_has_imputation_flag(data.frame(log2Ratio = 1)))
})

test_that("an older prolfqua file and its lm_impute form mark the same features", {
  old <- new_explore_dataset(example_prot_se())
  new <- new_explore_dataset(lm_impute_se())
  cn <- old$primary_contrast()
  expect_true(any(de_is_imputed(old$de(cn))))
  expect_identical(de_is_imputed(new$de(cn)), de_is_imputed(old$de(cn)))
  expect_true(old$has_imputed())
  expect_true(new$has_imputed(cn))
})

test_that("de_estimate_label() reads 'Measured' / 'Imputed at detection limit'", {
  expect_identical(
    de_estimate_label(c("observed", "lod_imputed", NA, "other")),
    c("Measured", "Imputed at detection limit", NA, "other")
  )
})

test_that("detection_limit_lod() follows prolfqua's rule", {
  groups <- rep(c("A", "B"), each = 3)
  values <- rbind(
    p1 = c(10, 10, 10, 2, NA, NA), # B measured in one run: mean 2
    p2 = c(3, NA, NA, NA, NA, NA), # A measured in one run: mean 3; B not at all
    p3 = c(5, 6, NA, 7, 7, 7) # A in two of three runs: not among the fewest
  )
  # The cells measured in the fewest runs (one): means 2 and 3, median 2.5
  expect_equal(detection_limit_lod(values, groups), 2.5)
  expect_equal(detection_limit_lod(values, groups, prob = 0), 2)

  # A group of one run measured counts as partly measured (prolfqua's
  # nrMeasured == 1), so its mean is the LOD, not the smallest mean (5).
  expect_equal(detection_limit_lod(rbind(c(4, 6, 8)), c("A", "A", "C")), 8)
  # Every cell fully measured: the smallest mean
  expect_equal(detection_limit_lod(rbind(c(4, 6, 8, 8)), c("A", "A", "C", "C")), 5)
  expect_true(is.na(detection_limit_lod(rbind(c(NA_real_, NA)), c("A", "B"))))
  # Samples without a group are left out
  expect_equal(detection_limit_lod(rbind(c(4, 6, 1)), c("A", "A", NA)), 5)
})

test_that("an ExploreDataset computes the LOD on its intensities over the contrast's factor, once", {
  eds <- new_explore_dataset(lm_impute_se())
  cn <- eds$primary_contrast()
  values <- eds$assay("intensities")
  expected <- detection_limit_lod(values, eds$samples()[colnames(values), "G_"])
  expect_equal(eds$detection_limit(cn), expected)
  expect_equal(eds_detection_limit(eds), expected)
  expect_equal(eds_detection_limit(eds, cn), expected)
  # A dataset without imputed estimates has none
  se <- lm_impute_se()
  rd <- SummarizedExperiment::rowData(se)
  name <- grep("^constrast_", names(rd), value = TRUE)
  frame <- rd[[name]]
  frame$estimate_type <- "observed"
  SummarizedExperiment::rowData(se)[[name]] <- frame
  plain <- new_explore_dataset(se)
  expect_false(plain$has_imputed())
  expect_true(is.na(plain$detection_limit(cn)))
  expect_true(is.na(eds_detection_limit(plain)))
})

test_that("RNA-seq data has no imputed estimates and no detection limit", {
  skip_if_not_installed("anndataR")
  dds <- make_toy_dds(n_genes = 60, seed = 3)
  f <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    dds,
    out = f,
    omics = "rnaseq",
    de = list(treated_vs_control = DESeq2::results(dds, contrast = c("condition", "treated", "control")))
  )
  eds <- new_explore_dataset(f)
  expect_false(eds$has_imputed())
  expect_true(is.na(eds_detection_limit(eds)))
})

# The example SE written as an .h5ad; `contrasts` passed to build_explore_h5ad().
build_lm_impute_h5ad <- function(contrasts = NULL) {
  se <- lm_impute_se()
  rd <- SummarizedExperiment::rowData(se)
  name <- grep("^constrast_", names(rd), value = TRUE)
  de_table <- as.data.frame(rd[[name]])
  f <- withr::local_tempfile(fileext = ".h5ad", .local_envir = parent.frame())
  build_explore_h5ad(
    list(
      intensities = SummarizedExperiment::assay(se, "transformedData"),
      intensities_raw = SummarizedExperiment::assay(se, "rawData")
    ),
    out = f,
    omics = "proteomics",
    coldata = as.data.frame(SummarizedExperiment::colData(se))[, c("Name", "G_")],
    rowdata = de_table[, c("protein_Id", "description")],
    de = stats::setNames(list(de_table), sub("^constrast_", "", name)),
    factors = "G_",
    contrasts = contrasts
  )
  f
}

test_that("build_explore_h5ad() keeps estimate_type and stores the detection limit it computed", {
  skip_if_not_installed("anndataR")
  ref <- new_explore_dataset(lm_impute_se())
  f <- build_lm_impute_h5ad()
  adata <- anndataR::read_h5ad(f, as = "InMemoryAnnData")
  slot <- names(adata$uns$de)[1]
  expect_equal(as.numeric(adata$uns$de[[slot]]$detection_limit), ref$detection_limit(ref$primary_contrast()))
  expect_identical(as.character(adata$uns$de[[slot]]$detection_limit_source), "computed (prolfqua 1.8 rule)")

  eds <- new_explore_dataset(f)
  cn <- eds$primary_contrast()
  expect_identical(sum(de_is_imputed(eds$de(cn))), sum(de_is_imputed(ref$de(ref$primary_contrast()))))
  # The stored value is the one read, not recomputed
  expect_equal(eds$contrast_meta(cn)$detection_limit, eds$detection_limit(cn))
  expect_equal(eds$detection_limit(cn), ref$detection_limit(ref$primary_contrast()))
  expect_identical(eds$detection_limit_source(cn), "computed (prolfqua 1.8 rule)")
})

test_that("a detection limit supplied in `contrasts` is stored as given, not computed", {
  skip_if_not_installed("anndataR")
  f <- build_lm_impute_h5ad(list(B_vs_A = list(factor = "G_", test = "B", reference = "A", detection_limit = 0.416)))
  adata <- anndataR::read_h5ad(f, as = "InMemoryAnnData")
  slot <- names(adata$uns$de)[1]
  expect_equal(as.numeric(adata$uns$de[[slot]]$detection_limit), 0.416)
  expect_identical(as.character(adata$uns$de[[slot]]$detection_limit_source), "supplied")

  eds <- new_explore_dataset(f)
  cn <- eds$primary_contrast()
  expect_equal(eds$detection_limit(cn), 0.416)
  expect_identical(eds$detection_limit_source(cn), "supplied")
  expect_equal(eds_detection_limit(eds), 0.416)
  expect_identical(eds_detection_limit_source(eds), "supplied")
  expect_false(isTRUE(all.equal(eds$detection_limit(cn), new_explore_dataset(lm_impute_se())$detection_limit(cn))))
})

test_that("`contrasts` detection_limit must be one finite number", {
  skip_if_not_installed("anndataR")
  entry <- function(lod) list(B_vs_A = list(factor = "G_", test = "B", reference = "A", detection_limit = lod))
  for (bad in list("0.4", c(0.4, 0.5), NA_real_, Inf, list(0.4))) {
    expect_error(build_lm_impute_h5ad(entry(bad)), "detection_limit must be one finite number")
  }
  expect_error(
    build_lm_impute_h5ad(list(B_vs_A = list(test = "B", reference = "A", lod = 0.4))),
    "unknown: lod"
  )
})

test_that("a file written before the source was recorded reads its LOD as computed", {
  skip_if_not_installed("anndataR")
  f <- build_lm_impute_h5ad()
  adata <- anndataR::read_h5ad(f, as = "InMemoryAnnData")
  slot <- names(adata$uns$de)[1]
  uns <- adata$uns
  uns$de[[slot]]$detection_limit_source <- NULL
  adata$uns <- uns
  anndataR::write_h5ad(adata, f, mode = "w")

  eds <- new_explore_dataset(f)
  cn <- eds$primary_contrast()
  expect_true(is.finite(eds$detection_limit(cn)))
  expect_identical(eds$detection_limit_source(cn), "computed (prolfqua 1.8 rule)")
})

# ---- the prolfquapp analysis record (prolfquapp >= 2.13) ------------------------

write_record <- function(dir, steps, name = "DE_WUtest_analysis_record.json") {
  jsonlite::write_json(
    list(schema_version = "1.0.0", steps = steps),
    file.path(dir, name),
    auto_unbox = TRUE,
    null = "null",
    digits = NA
  )
}
build_model_step <- function(lod, spread = NULL) {
  list(call = "build_model", args = list(model_name = "ModelImputed", lod = lod, lod_spread = spread))
}

test_that("prolfquapp_record_lod() reads the build_model step's lod", {
  dir <- withr::local_tempdir()
  expect_null(prolfquapp_record_lod(dir))
  write_record(dir, list(list(call = "build_lfqdata", args = list()), build_model_step(0.415578130923648, 1.943)))
  rec <- prolfquapp_record_lod(dir)
  expect_equal(rec$value, 0.415578130923648)
  expect_equal(rec$lod_spread, 1.943)
  expect_identical(rec$file, "DE_WUtest_analysis_record.json")

  # A null lod (no imputation model) is no LOD; the last build_model step wins
  write_record(dir, list(build_model_step(NULL)))
  expect_null(prolfquapp_record_lod(dir))
  write_record(dir, list(build_model_step(1), build_model_step(0.5)))
  expect_equal(prolfquapp_record_lod(dir)$value, 0.5)
  expect_true(is.na(prolfquapp_record_lod(dir)$lod_spread))

  # Two records in one directory: Which one is meant is unknown
  write_record(dir, list(build_model_step(0.7)), name = "DE_WUother_analysis_record.json")
  expect_null(prolfquapp_record_lod(dir))
})

test_that("a prolfquapp SE read from a path takes the recorded LOD as supplied", {
  dir <- withr::local_tempdir()
  path <- file.path(dir, "SummarizedExperiment.rds")
  saveRDS(lm_impute_se(), path)
  computed <- new_explore_dataset(path)
  expect_identical(eds_detection_limit_source(computed), "computed (prolfqua 1.8 rule)")

  write_record(dir, list(build_model_step(0.416, 1.9)))
  eds <- new_explore_dataset(path)
  expect_equal(eds_detection_limit(eds), 0.416)
  expect_identical(eds_detection_limit_source(eds), "supplied")
  # Without a path (an SE object) there is no record to read
  expect_identical(eds_detection_limit_source(new_explore_dataset(lm_impute_se())), "computed (prolfqua 1.8 rule)")
  # Not a prolfquapp SE: left as it is
  expect_null(
    S4Vectors::metadata(se_with_prolfquapp_record_lod(
      make_toy_dds(n_genes = 60, seed = 3),
      path
    ))$exploreDE_detection_limit
  )
  # Links are not looked up
  expect_null(
    S4Vectors::metadata(se_with_prolfquapp_record_lod(
      lm_impute_se(),
      "https://example.org/x.rds"
    ))$exploreDE_detection_limit
  )
})

test_that("the toggle's tooltip says where the LOD came from", {
  expect_match(lod_tooltip(0.415578, "supplied"), "^Detection limit 0.416, as the analysis recorded it: ")
  expect_match(lod_tooltip(2.247, "computed (prolfqua 1.8 rule)"), "computed by exploreDE with prolfqua 1.8's rule")
  expect_match(lod_tooltip(2.247, NA_character_), "^Detection limit 2.247: The value the model used")
  expect_match(lod_tooltip(NA_real_, NA_character_), "could not be computed")
})

test_that("a Multi DE record carries its dataset's detection limit", {
  eds <- new_explore_dataset(lm_impute_se())
  rec <- legacy_multi_contrast_from_eds(eds, eds$primary_contrast())
  expect_equal(rec$detectionLimit, eds_detection_limit(eds))
  expect_identical(rec$detectionLimitSource, "computed (prolfqua 1.8 rule)")
  expect_true("estimate_type" %in% colnames(rec$seqAnno))
})

# ---- boxplot layers ------------------------------------------------------------

lod_melt <- function() {
  data.frame(
    Name = paste0("s", 1:10),
    G_ = factor(rep(c("WT_naive", "WT_infected", "KO"), c(4, 4, 2)), c("WT_naive", "WT_infected", "KO")),
    Feature = factor("Alox5"),
    Counts = c(1.817, 2.550, 2.453, 2.207, NA, NA, NA, NA, 2.387, NA)
  )
}

test_that("lod_plot_data() places runs not quantified at the LOD and marks those below it", {
  pts <- lod_plot_data(lod_melt(), 2.247)
  expect_identical(
    pts$.lod_state,
    c("below", "measured", "measured", "below", rep("missing", 4), "measured", "missing")
  )
  expect_equal(pts$Counts[pts$.lod_state == "missing"], rep(2.247, 5))
  expect_identical(pts$.lod_missing, as.numeric(pts$.lod_state == "missing"))
  expect_identical(pts$.lod_below, as.numeric(pts$.lod_state == "below"))
})

test_that("lod_quantified_labels() counts runs quantified per group, below every value", {
  pts <- lod_plot_data(lod_melt(), 2.247)
  lab <- lod_quantified_labels(pts, "G_", 2.247)
  expect_identical(lab$.lod_label[match(c("WT_naive", "WT_infected", "KO"), lab$G_)], c("4/4", "0/4", "1/2"))
  expect_true(all(lab$.lod_y < min(pts$Counts)))
})

test_that("the LOD point layers take the same positions as the plot's points", {
  pts <- lod_plot_data(lod_melt(), 2.247)
  p <- ggplot2::ggplot(lod_melt(), ggplot2::aes(x = G_, y = Counts)) +
    ggbeeswarm::geom_beeswarm(
      data = pts,
      ggplot2::aes(fill = G_),
      size = 4,
      shape = 21,
      cex = 3,
      method = "swarm",
      corral = "none",
      corral.width = 0.9
    ) +
    lod_layers(pts, 2.247, "G_", size = 4, cex = 3)
  built <- ggplot2::ggplot_build(p)$data
  is_points <- vapply(built, function(d) "alpha" %in% colnames(d) && nrow(d) == nrow(pts), logical(1))
  pts_layers <- built[is_points]
  expect_length(pts_layers, 3L) # the plot's points, the hollow ones, the crosses
  for (d in pts_layers[-1]) {
    expect_equal(d$x, pts_layers[[1]]$x)
    expect_equal(d$y, pts_layers[[1]]$y)
  }
  # Only runs not quantified are drawn hollow, only those below the LOD crossed
  expect_identical(pts_layers[[2]]$alpha, pts$.lod_missing)
  expect_identical(pts_layers[[3]]$alpha, pts$.lod_below)
})

test_that("the caption does not say what the model did with runs below the LOD", {
  pts <- lod_plot_data(lod_melt(), 2.247)
  caption <- lod_layers(pts, 2.247, "G_")[[length(lod_layers(pts, 2.247, "G_"))]]$caption
  expect_match(caption, "The value the model used\nfor runs without a measurement")
  expect_no_match(caption, "raised|instead", perl = TRUE)
})

test_that("runs below the LOD are crossed only for a limit computed with prolfqua 1.8's rule", {
  expect_true(lod_marks_below(LOD_SOURCE_COMPUTED))
  expect_false(lod_marks_below(LOD_SOURCE_SUPPLIED))
  expect_false(lod_marks_below("prolfquapp analysis record"))
  expect_false(lod_marks_below(NA_character_))
  expect_false(lod_marks_below(NULL))

  pts <- lod_plot_data(lod_melt(), 2.247)
  n_point_layers <- function(mark_below) {
    p <- ggplot2::ggplot(lod_melt(), ggplot2::aes(x = G_, y = Counts)) +
      lod_layers(pts, 2.247, "G_", mark_below = mark_below)
    built <- ggplot2::ggplot_build(p)$data
    sum(vapply(built, function(d) "alpha" %in% colnames(d) && nrow(d) == nrow(pts), logical(1)))
  }
  expect_identical(n_point_layers(TRUE), 2L) # hollow points and crosses
  expect_identical(n_point_layers(FALSE), 1L) # hollow points only
  caption <- function(mark_below) {
    l <- lod_layers(pts, 2.247, "G_", mark_below = mark_below)
    l[[length(l)]]$caption
  }
  expect_match(caption(TRUE), "Crosses: Measured below the limit.", fixed = TRUE)
  expect_no_match(caption(FALSE), "Crosses", fixed = TRUE)
  expect_match(caption(FALSE), "Hollow points: Not quantified, shown at the limit.\nBelow each group", fixed = TRUE)
})

test_that("the LOD is drawn only on its own scale", {
  expect_true(lod_applicable("intensities", "intensities"))
  expect_false(lod_applicable("intensities_raw", "intensities"))
  expect_false(lod_applicable("intensities", "intensities", z_score = TRUE))
  expect_false(lod_applicable("intensities", "intensities", batch = "G_"))
})
