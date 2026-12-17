# -----------------------------------------------------------------------------
# Multi-DE dataset links: multi_resolve_dataset(), ldap_allows_project(),
# multi_load_de_result() (R/utils_multi_de.R)
# -----------------------------------------------------------------------------

# Two fake data roots with SUSHI-shaped result directories.
fake_roots <- function(env = parent.frame()) {
  base <- withr::local_tempdir(.local_envir = env)
  gstore <- file.path(base, "gstore", "projects")
  course <- file.path(base, "course", "projects")
  mk <- function(dir, file = "deResult.rds") {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    if (!is.null(file)) file.create(file.path(dir, file))
  }
  mk(file.path(gstore, "p1234", "DESeq2_KO--over--WT_2024", "KO--over--WT"))
  mk(file.path(gstore, "p9999", "DESeq2_A--over--B_2024", "A--over--B"))
  mk(file.path(gstore, "p1234", "DESeq2_qs2_2024", "X--over--Y"), "deResult.qs2")
  mk(file.path(gstore, "p1234", "DESeq2_empty_2024", "E--over--F"), NULL)
  mk(file.path(gstore, "log", "DESeq2_x", "x"))
  mk(file.path(course, "p1000", "DESeq2_SDY--over--Control", "SDY--over--Control"))
  mk(file.path(base, "gstore", "projects_evil", "p1234", "DESeq2_z", "z"))
  list(base = base, gstore = gstore, course = course, roots = c(gstore, course))
}

test_that("a gStore-relative link resolves to its result directory and project", {
  r <- fake_roots()
  res <- multi_resolve_dataset("p1234/DESeq2_KO--over--WT_2024/KO--over--WT/", r$roots)
  expect_equal(res$path, file.path(r$gstore, "p1234/DESeq2_KO--over--WT_2024/KO--over--WT"))
  expect_equal(res$root, r$gstore)
  expect_equal(res$project, "p1234")
})

test_that("an exploreDE URL and stray spaces are reduced to the ?data= path", {
  r <- fake_roots()
  url <- "https://fgcz-shiny.uzh.ch/exploreDEG/?data=p1234/DESeq2_KO--over--WT_2024/KO--over--WT/"
  expect_equal(multi_resolve_dataset(url, r$roots)$project, "p1234")
  expect_equal(multi_resolve_dataset(" p1234/DESeq2_KO--over--WT_2024/ KO--over--WT ", r$roots)$project, "p1234")
})

test_that("'..' is refused, even when the target exists", {
  r <- fake_roots()
  expect_null(multi_resolve_dataset("p1234/../p9999/DESeq2_A--over--B_2024/A--over--B", r$roots))
  expect_null(multi_resolve_dataset("../projects/p9999/DESeq2_A--over--B_2024/A--over--B", r$roots))
  expect_null(multi_resolve_dataset(
    "https://x/?data=p1234/../p9999/DESeq2_A--over--B_2024/A--over--B",
    r$roots
  ))
})

test_that("absolute paths must lie under a root, not merely share its prefix", {
  r <- fake_roots()
  ok <- file.path(r$gstore, "p1234/DESeq2_KO--over--WT_2024/KO--over--WT")
  expect_equal(multi_resolve_dataset(ok, r$roots)$path, ok)
  expect_null(multi_resolve_dataset(file.path(r$base, "gstore/projects_evil/p1234/DESeq2_z/z"), r$roots))
  expect_null(multi_resolve_dataset("/etc", r$roots))
})

test_that("Windows paths: Backslashes, a drive letter, and 8.3 short names (string handling only)", {
  root <- "C:\\Users\\RUNNER~1\\AppData\\Local\\Temp\\RtmpAb\\gstore\\projects"
  long <- "C:/Users/runneradmin/AppData/Local/Temp/RtmpAb/gstore/projects"
  forms <- c(.slash_path(root), long)
  want <- c("p1234", "DESeq2_KO--over--WT_2024", "KO--over--WT")
  slash <- function(x) gsub("\\\\", "/", x) # as multi_resolve_dataset() passes links
  # Backslashes only, as tempdir() gives them, and mixed, as file.path() makes them
  expect_identical(
    .multi_link_parts(slash(paste0(root, "\\p1234\\DESeq2_KO--over--WT_2024\\KO--over--WT")), forms),
    want
  )
  expect_identical(
    .multi_link_parts(slash(file.path(root, "p1234/DESeq2_KO--over--WT_2024/KO--over--WT")), forms),
    want
  )
  # The long-name form of the root matches too
  expect_identical(.multi_link_parts(paste0(long, "/p1234/DESeq2_KO--over--WT_2024/KO--over--WT"), forms), want)
  # Sharing the root's prefix, another drive, or no root at all is not enough
  expect_null(.multi_link_parts(slash(paste0(root, "_evil\\p1234\\x")), forms))
  expect_null(.multi_link_parts("D:/Users/RUNNER~1/AppData/Local/Temp/RtmpAb/gstore/projects/p1234/x", forms))
  expect_null(.multi_link_parts("C:/p1234/x", forms))
  # A relative link stays relative
  expect_identical(.multi_link_parts(slash("p1234\\DESeq2_KO--over--WT_2024\\KO--over--WT"), forms), want)
  expect_identical(.slash_path("C:\\a\\b\\"), "C:/a/b")
})

test_that("backslashes count as slashes, so '..' written with them is refused too", {
  r <- fake_roots()
  expect_null(multi_resolve_dataset("p1234\\..\\p9999\\DESeq2_A--over--B_2024\\A--over--B", r$roots))
  expect_equal(
    multi_resolve_dataset("p1234\\DESeq2_KO--over--WT_2024\\KO--over--WT", r$roots)$link,
    "p1234/DESeq2_KO--over--WT_2024/KO--over--WT"
  )
})

test_that("an absolute path through the root's real location resolves under the root as given", {
  skip_on_os("windows")
  r <- fake_roots()
  alias <- file.path(r$base, "alias")
  skip_if_not(file.symlink(file.path(r$base, "gstore"), alias), "cannot make a symlink")
  roots <- file.path(alias, "projects")
  real <- file.path(normalizePath(r$gstore), "p1234/DESeq2_KO--over--WT_2024/KO--over--WT")
  res <- multi_resolve_dataset(real, roots)
  expect_identical(res$root, roots)
  expect_identical(res$path, file.path(roots, "p1234/DESeq2_KO--over--WT_2024/KO--over--WT"))
  expect_null(multi_resolve_dataset(file.path(normalizePath(r$base), "gstore/projects_evil/p1234/DESeq2_z/z"), roots))
})

test_that("the first component must be a project, and a DE result must be present", {
  r <- fake_roots()
  expect_null(multi_resolve_dataset("log/DESeq2_x/x", r$roots))
  expect_null(multi_resolve_dataset("p1234/DESeq2_empty_2024/E--over--F", r$roots))
  expect_null(multi_resolve_dataset("p1234/does/not/exist", r$roots))
  expect_equal(multi_resolve_dataset("p1234/DESeq2_qs2_2024/X--over--Y", r$roots)$project, "p1234")
})

test_that("the second root is tried when the first holds nothing", {
  r <- fake_roots()
  res <- multi_resolve_dataset("p1000/DESeq2_SDY--over--Control/SDY--over--Control", r$roots)
  expect_equal(res$root, r$course)
})

test_that("non-links are rejected", {
  r <- fake_roots()
  for (bad in list(NULL, NA_character_, "", "   ", 42, c("a", "b"))) {
    expect_null(multi_resolve_dataset(bad, r$roots))
  }
})

test_that("a SUSHI result directory resolves as kind 'sushi'", {
  r <- fake_roots()
  expect_identical(multi_resolve_dataset("p1234/DESeq2_KO--over--WT_2024/KO--over--WT", r$roots)$kind, "sushi")
})

# -----------------------------------------------------------------------------
# exploreDE .h5ad files on gStore
# -----------------------------------------------------------------------------

# fake_roots() plus .h5ad files (empty: the resolver only looks at the path).
fake_h5ad_roots <- function(env = parent.frame()) {
  r <- fake_roots(env)
  mk <- function(path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    file.create(path)
  }
  mk(file.path(r$gstore, "p28247", "o43844_exploreDE", "timsTOF_DIANN.h5ad"))
  mk(file.path(r$gstore, "p9999", "o1_exploreDE", "other.h5ad"))
  mk(file.path(r$course, "p1000", "o2_exploreDE", "course.h5ad"))
  mk(file.path(r$base, "gstore", "projects_evil", "p28247", "o43844_exploreDE", "evil.h5ad"))
  mk(file.path(r$base, "elsewhere", "p28247", "loose.h5ad"))
  mk(file.path(r$gstore, "log", "x.h5ad"))
  dir.create(file.path(r$gstore, "p28247", "o43844_exploreDE", "folder.h5ad"), recursive = TRUE)
  r
}

test_that("a gStore-relative .h5ad resolves to the file, as kind 'h5ad'", {
  r <- fake_h5ad_roots()
  res <- multi_resolve_dataset("p28247/o43844_exploreDE/timsTOF_DIANN.h5ad", r$roots)
  expect_identical(res$path, file.path(r$gstore, "p28247/o43844_exploreDE/timsTOF_DIANN.h5ad"))
  expect_identical(res$root, r$gstore)
  expect_identical(res$project, "p28247")
  expect_identical(res$link, "p28247/o43844_exploreDE/timsTOF_DIANN.h5ad")
  expect_identical(res$kind, "h5ad")
  # Absolute path under a root, and the second root
  expect_identical(multi_resolve_dataset(res$path, r$roots)$link, res$link)
  expect_identical(multi_resolve_dataset("p1000/o2_exploreDE/course.h5ad", r$roots)$root, r$course)
})

test_that("fgcz-sushi, fgcz-gstore and exploreDE links to an .h5ad resolve like its path", {
  r <- fake_h5ad_roots()
  rel <- "p28247/o43844_exploreDE/timsTOF_DIANN.h5ad"
  for (url in c(
    paste0("https://fgcz-sushi.uzh.ch/projects/", rel),
    paste0("https://fgcz-gstore.uzh.ch/projects/", rel),
    paste0("https://fgcz-gstore.uzh.ch/projects/", rel, "?download=1"),
    paste0("https://fgcz-shiny.uzh.ch/app/exploreDE/?data=", rel),
    paste0(" ", rel, " ")
  )) {
    expect_identical(multi_resolve_dataset(url, r$roots)$link, rel, info = url)
  }
  # Another host, or a gStore link to something that isn't an .h5ad
  expect_null(multi_resolve_dataset(paste0("https://example.org/projects/", rel), r$roots))
  expect_null(multi_resolve_dataset(
    "https://fgcz-sushi.uzh.ch/projects/p1234/DESeq2_KO--over--WT_2024/KO--over--WT",
    r$roots
  ))
})

test_that("an .h5ad outside the data roots is refused", {
  r <- fake_h5ad_roots()
  expect_null(multi_resolve_dataset(
    file.path(r$base, "gstore/projects_evil/p28247/o43844_exploreDE/evil.h5ad"),
    r$roots
  ))
  expect_null(multi_resolve_dataset(file.path(r$base, "elsewhere/p28247/loose.h5ad"), r$roots))
  expect_null(multi_resolve_dataset("/etc/passwd.h5ad", r$roots))
  expect_null(multi_resolve_dataset("log/x.h5ad", r$roots)) # not below a project
  expect_null(multi_resolve_dataset("p28247/o43844_exploreDE/missing.h5ad", r$roots))
  expect_null(multi_resolve_dataset("p28247/o43844_exploreDE/folder.h5ad", r$roots)) # a directory
})

test_that("'..' is refused in an .h5ad path or link, even when the target exists", {
  r <- fake_h5ad_roots()
  bad <- c(
    "p28247/../p9999/o1_exploreDE/other.h5ad",
    "../projects/p9999/o1_exploreDE/other.h5ad",
    "p28247/o43844_exploreDE/../../p9999/o1_exploreDE/other.h5ad",
    "https://fgcz-sushi.uzh.ch/projects/p28247/../p9999/o1_exploreDE/other.h5ad",
    "https://x/?data=p28247/../p9999/o1_exploreDE/other.h5ad",
    file.path(r$gstore, "p28247/../p9999/o1_exploreDE/other.h5ad")
  )
  for (b in bad) {
    expect_null(multi_resolve_dataset(b, r$roots), info = b)
  }
})

test_that("a resolved .h5ad of a project the user is not in is refused by the project check", {
  r <- fake_h5ad_roots()
  res <- multi_resolve_dataset("p9999/o1_exploreDE/other.h5ad", r$roots)
  expect_identical(res$project, "p9999")
  user <- list(roles = "R_3", projects = "p28247")
  expect_false(ldap_allows_project(user, res$project))
  expect_true(ldap_allows_project(
    user,
    multi_resolve_dataset("p28247/o43844_exploreDE/timsTOF_DIANN.h5ad", r$roots)$project
  ))
  # A saved session's link to it is not restored, and the file is never read
  never <- function(path) stop("read although access was refused")
  d <- list(name = "x", source = "link", link = res$link, contrast = "B_vs_A")
  expect_null(multi_restore_link(d, r$roots, function(x) ldap_allows_project(user, x$project), never))
})

test_that("ldap_allows_project mirrors the ?data= rule", {
  expect_true(ldap_allows_project(list(roles = c("R_2", "R_3"), projects = character()), "p1"))
  expect_true(ldap_allows_project(list(roles = "R_3", projects = c("p1", "p2")), "p2"))
  expect_false(ldap_allows_project(list(roles = "R_3", projects = c("p1", "p2")), "p3"))
  expect_false(ldap_allows_project(list(roles = character(), projects = "p1"), "p1"))
  expect_false(ldap_allows_project(list(), "p1"))
})

test_that("multi_load_de_result returns NULL without a DE result", {
  r <- fake_roots()
  expect_null(multi_load_de_result(file.path(r$gstore, "p1234/DESeq2_empty_2024/E--over--F")))
})

test_that("multi_load_de_result loads a real SUSHI DESeq2 result", {
  path <- "/srv/GT/analysis/course_sushi/public/gstore/projects/p1000/DESeq2_SDY--over--Control_2025-01-29--14-26-27/SDY--over--Control"
  skip_if_not(file.exists(file.path(path, "deResult.rds")), "course data not mounted")
  res <- multi_resolve_dataset(
    sub("^.*/projects/", "", path),
    c("/srv/gstore/projects", "/srv/GT/analysis/course_sushi/public/gstore/projects")
  )
  expect_equal(res$path, path)
  out <- multi_load_de_result(res$path)
  expect_true("log2Ratio" %in% colnames(out$seqAnno))
})

test_that("multi_load_de_result gives the demo result's record, samples included", {
  path <- system.file("examples/genomics", package = "exploreDE")
  rec <- multi_load_de_result(path)
  expect_identical(rec$dataType, "RNASeq")
  expect_true(all(c("feature_id", "log2Ratio", "pValue", "fdr", "usedInTest") %in% colnames(rec$seqAnno)))
  expect_equal(nrow(rec$dataset), 9L)
  expect_true(all(rec$factors %in% colnames(rec$dataset)))
  expect_match(rec$param$comparison, "--over--", fixed = TRUE)
  expect_true(all(c("Raw", "Normalised + Log2") %in% names(rec$countList)))
  expect_true("Label" %in% colnames(.res_df(rec$ora[[1]][[1]])))
})

# -----------------------------------------------------------------------------
# Uploaded files in Multi DE: multi_upload_label(), multi_records_from_dataset()
# -----------------------------------------------------------------------------

test_that("multi_upload_label is the file name made id-safe and unique", {
  expect_identical(multi_upload_label("/tmp/upload/GSE1234 condition.1.h5ad"), "GSE1234_condition_1")
  expect_identical(multi_upload_label("study-2.h5ad"), "study-2")
  expect_identical(multi_upload_label("study.h5ad", existing = c("study", "other")), "study_1")
  expect_identical(multi_upload_label("study.h5ad", existing = c("study", "study_1")), "study_2")
  expect_identical(multi_upload_label("(((.h5ad"), "upload")
  # One label per contrast record: a file already added with two contrasts
  expect_identical(multi_upload_label("B.h5ad", existing = c("B", "B")), "B_1")
})

test_that("multi_records_from_dataset gives one record per contrast, named and sourced by origin", {
  eds <- new_explore_dataset(readRDS(system.file("examples/genomics/deResult.rds", package = "exploreDE")))
  con <- eds$contrasts()
  own <- multi_records_from_dataset(eds)
  expect_identical(names(own), con)
  expect_identical(own[[1]]$source, list(kind = "contrast", contrast = con[1]))
  expect_match(own[[1]]$param$comparison, "--over--", fixed = TRUE)

  up <- multi_records_from_dataset(eds, label = "study2")
  expect_identical(names(up), paste0("study2_", con))
  expect_identical(up[[1]]$source, list(kind = "upload", file = "study2", contrast = con[1]))

  labelled <- multi_records_from_dataset(eds, label = "main", uploaded = FALSE)
  expect_identical(names(labelled), paste0("main_", con))
  expect_identical(labelled[[1]]$source, list(kind = "contrast", contrast = con[1]))
  expect_identical(attr(labelled, "failed"), character())
})

test_that("multi_records_from_dataset leaves out a contrast it cannot build and names it", {
  se <- readRDS(system.file("examples/genomics/deResult.rds", package = "exploreDE"))
  Broken <- R6::R6Class(
    "Broken",
    inherit = ExploreDatasetSE_RNASeq,
    public = list(
      contrasts = function() c(super$contrasts(), "nope"),
      contrast_meta = function(contrast) {
        if (contrast == "nope") {
          stop("no such contrast")
        }
        super$contrast_meta(contrast)
      }
    )
  )
  broken <- Broken$new(se)
  con <- setdiff(broken$contrasts(), "nope")
  recs <- multi_records_from_dataset(broken, label = "x")
  expect_identical(names(recs), paste0("x_", con))
  expect_identical(names(attr(recs, "failed")), "nope")
  expect_match(attr(recs, "failed")[["nope"]], "no such contrast")
})

test_that("multi_records_from_dataset reads the assays once for all contrasts", {
  skip_if_not_installed("anndataR")
  dds <- make_toy_dds(n_genes = 80)
  out <- withr::local_tempfile(fileext = ".h5ad")
  build_explore_h5ad(
    dds,
    out = out,
    omics = "rnaseq",
    de = list(
      control_vs_treated = DESeq2::results(dds, contrast = c("condition", "control", "treated")),
      treated_vs_control = DESeq2::results(dds, contrast = c("condition", "treated", "control"))
    )
  )
  Counting <- R6::R6Class(
    "Counting",
    inherit = ExploreDatasetH5AD,
    public = list(
      reads = 0L,
      assay = function(...) {
        self$reads <- self$reads + 1L
        super$assay(...)
      }
    )
  )
  eds <- Counting$new(out)
  legacy_multi_contrast_from_eds(eds, "treated_vs_control")
  one <- eds$reads
  eds$reads <- 0L
  recs <- multi_records_from_dataset(eds)
  expect_length(recs, 2L)
  expect_identical(eds$reads, one)
  expect_identical(recs[[1]]$countList, recs[[2]]$countList)
})
