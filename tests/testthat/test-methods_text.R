# ============================================================================
# build_citations_list
# ============================================================================
test_that("build_citations_list always includes SUSHI / FastQC / MultiQC / fastp / R / exploreDE", {
  cits <- build_citations_list(aligner = "STAR", de_method = "DESeq2")
  expect_true(all(c("SUSHI", "FastQC", "MultiQC", "fastp", "R", "exploreDE") %in% names(cits)))
})

test_that("build_citations_list adds aligner-specific citations", {
  expect_true("STAR" %in% names(build_citations_list("STAR", "DESeq2")))
  expect_true("Kallisto" %in% names(build_citations_list("Kallisto", "DESeq2")))
  # FeatureCounts pulls in both Rsubread and STAR
  fc <- build_citations_list("FeatureCounts", "DESeq2")
  expect_true(all(c("Rsubread", "STAR") %in% names(fc)))
})

test_that("build_citations_list adds DESeq2 / edgeR citations per DE method", {
  expect_true("DESeq2" %in% names(build_citations_list("STAR", "DESeq2")))
  expect_true("edgeR" %in% names(build_citations_list("STAR", "edgeR")))
})

test_that("build_citations_list adds clusterProfiler only when run_go = TRUE", {
  with_go <- build_citations_list("STAR", "DESeq2", run_go = TRUE)
  without_go <- build_citations_list("STAR", "DESeq2", run_go = FALSE)
  expect_true("clusterProfiler" %in% names(with_go))
  expect_false("clusterProfiler" %in% names(without_go))
})

test_that("build_citations_list adds GENCODE citation only when ref_build references GENCODE", {
  with_g <- build_citations_list("STAR", "DESeq2", ref_build = "Homo_sapiens/GENCODE/GRCh38")
  without_g <- build_citations_list("STAR", "DESeq2", ref_build = "Homo_sapiens/Ensembl/GRCh38")
  expect_true("GENCODE" %in% names(with_g))
  expect_false("GENCODE" %in% names(without_g))
})


# ============================================================================
# get_fastp_version
# ============================================================================
test_that("get_fastp_version returns NULL when no *_preprocessing.log exists", {
  td <- tempfile("fastp_empty_")
  dir.create(file.path(td, "sub"), recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE))
  expect_null(get_fastp_version(file.path(td, "sub")))
})

test_that("get_fastp_version extracts the version from a preprocessing log", {
  td <- tempfile("fastp_ok_")
  dir.create(file.path(td, "sub"), recursive = TRUE)
  on.exit(unlink(td, recursive = TRUE))
  writeLines(
    c("Running fastp v0.23.4 ...", "some other output"),
    file.path(td, "sample_preprocessing.log")
  )
  expect_equal(get_fastp_version(file.path(td, "sub")), "0.23.4")
})


# ============================================================================
# generate_methods_text — end-to-end on a synthetic param bundle
# ============================================================================
test_that("generate_methods_text produces the expected sections for RNASeq/STAR/DESeq2", {
  param <- list(
    refBuild = "Homo_sapiens/GENCODE/GRCh38.p13/Annotation/Release_42-2023-01-30",
    featureLevel = "gene",
    transcriptTypes = "protein-coding",
    runGO = TRUE,
    fdrThreshORA = 0.05,
    fdrThreshGSEA = 0.05
  )
  pkg_versions <- c(DESeq2 = "1.42.0", edgeR = "version unavailable", clusterProfiler = "4.10.0")

  sections <- generate_methods_text(
    param = param,
    aligner = "STAR",
    de_method = "DESeq2",
    fastp_version = "0.23.4",
    pkg_versions = pkg_versions,
    se = NULL,
    raw_reads_text = ""
  )
  expect_true(all(c("trimming", "mapping", "de_analysis", "go_analysis", "data_processing") %in% names(sections)))
  expect_match(sections$trimming, "fastp.*0\\.23\\.4")
  expect_match(sections$mapping, "STAR")
  expect_match(sections$mapping, "GENCODE human genome build GRCh38")
  expect_match(sections$de_analysis, "DESeq2")
  expect_match(sections$go_analysis, "clusterProfiler")
  expect_match(sections$data_processing, "SUSHI")
})

test_that("generate_methods_text omits go_analysis when runGO is FALSE", {
  param <- list(refBuild = "GRCh38", runGO = FALSE)
  sections <- generate_methods_text(
    param = param,
    aligner = "STAR",
    de_method = "DESeq2",
    fastp_version = NULL,
    pkg_versions = c(DESeq2 = "1.0", edgeR = "1.0", clusterProfiler = "1.0"),
    se = NULL
  )
  expect_false("go_analysis" %in% names(sections))
})

test_that("generate_methods_text picks the Kallisto / edgeR wording when configured that way", {
  param <- list(refBuild = "Mus_musculus/GENCODE/GRCm39", runGO = FALSE)
  sections <- generate_methods_text(
    param = param,
    aligner = "Kallisto",
    de_method = "edgeR",
    fastp_version = NULL,
    pkg_versions = c(DESeq2 = "version unavailable", edgeR = "4.0.0"),
    se = NULL
  )
  expect_match(sections$mapping, "Kallisto")
  expect_match(sections$de_analysis, "edgeR")
  expect_match(sections$de_analysis, "TMM")
})

test_that("methods helpers report what they cannot find without catching errors", {
  dir <- withr::local_tempdir()
  expect_identical(detect_aligner(file.path(dir, "result")), "Unknown")
  expect_null(get_fastp_version(file.path(dir, "result")))
  writeLines(c("some line", "fastp v0.23.4, time used"), file.path(dir, "s1_preprocessing.log"))
  expect_identical(get_fastp_version(file.path(dir, "result")), "0.23.4")
  expect_identical(
    get_package_versions(c("stats", "exploreDE.no.such.pkg")),
    c(stats = as.character(utils::packageVersion("stats")), exploreDE.no.such.pkg = "version unavailable")
  )
})
