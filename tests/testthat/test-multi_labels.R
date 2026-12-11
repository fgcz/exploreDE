# -----------------------------------------------------------------------------
# Multi DE labels and choosing contrasts (R/utils_multi_de.R): Records are kept
# under their keys; the app shows labels built from file, groups, and method.
# -----------------------------------------------------------------------------

toy_rec <- function(file, test, ref, method, kind = "link") {
  list(
    designLevels = c(test, ref),
    method = method,
    contrastKey = paste0(test, "_vs_", ref, "_", method),
    source = list(
      kind = kind,
      link = if (identical(kind, "link")) paste0("p1/o2_exploreDE/", file, ".h5ad"),
      file = file,
      contrast = paste0(test, "_vs_", ref, "_", method)
    )
  )
}

# Four files, as o43844: Two groups and two methods each.
toy_pool <- function() {
  files <- c(
    "o43844_timstof_diann_pep2",
    "o43844_timstof_spectronaut_pep2",
    "o43844_astral_diann_pep2",
    "o43844_astral_spectronaut_pep2"
  )
  recs <- list()
  for (f in files) {
    for (m in c("lm", "SAINT")) {
      for (g in list(c("WT_tuft", "cKO_tuft"), c("cKO_tuft", "cKO_crypt"))) {
        r <- toy_rec(f, g[[1]], g[[2]], m)
        recs[[paste0(f, "_", r$source$contrast)]] <- r
      }
    }
  }
  recs
}

test_that("file short names leave out the parts every file shares", {
  s <- multi_file_short_names(c(
    "o43844_timstof_diann_pep2",
    "o43844_astral_spectronaut_pep2",
    "o43844_timstof_diann_pep2"
  ))
  expect_identical(
    s,
    c(o43844_timstof_diann_pep2 = "timstof diann", o43844_astral_spectronaut_pep2 = "astral spectronaut")
  )
  # One file: Only spaced
  expect_identical(multi_file_short_names("o1_a_b"), c(o1_a_b = "o1 a b"))
  # A name that would be empty: All only spaced
  expect_identical(multi_file_short_names(c("a_b", "a_b_c")), c(a_b = "a b", a_b_c = "a b c"))
  expect_length(multi_file_short_names(c(NA, "")), 0L)
})

test_that("labels show file, groups, and method only where they differ", {
  pool <- toy_pool()
  tab <- multi_record_table(pool)
  expect_identical(tab$key, names(pool))
  expect_identical(tab$label[[1]], "timstof diann \u00b7 WT tuft vs cKO tuft \u00b7 lm")
  expect_identical(tab$pair[[1]], "WT_tuft vs cKO_tuft")
  expect_false(anyDuplicated(tab$label) > 0)

  # SAINT only, all four files: The method is the same, so it is left out
  saint <- pool[vapply(pool, function(r) r$method == "SAINT", logical(1))]
  expect_identical(multi_record_labels(saint)[[1]], "timstof diann \u00b7 WT tuft vs cKO tuft")

  # One file, every method: The file is left out
  one <- pool[vapply(pool, function(r) r$source$file == "o43844_astral_diann_pep2", logical(1))]
  expect_identical(
    unname(multi_record_labels(one))[1:2],
    c("WT tuft vs cKO tuft \u00b7 lm", "cKO tuft vs cKO crypt \u00b7 lm")
  )
})

test_that("a label the user gave is kept, and labels are unique", {
  pool <- toy_pool()[1:3]
  pool[[2]]$label <- "Mine"
  lab <- multi_record_labels(pool)
  expect_identical(names(lab), names(pool))
  expect_identical(lab[[2]], "Mine")
  pool[[3]]$label <- "Mine"
  expect_identical(unname(multi_record_labels(pool)[2:3]), c("Mine", "Mine 1"))
})

test_that("the loaded dataset's own contrasts take its file name", {
  own <- toy_rec(NULL, "A", "B", "lm", kind = "contrast")
  own$source$file <- NULL
  other <- toy_rec("o1_x_run", "A", "B", "lm")
  recs <- list(A_vs_B_lm = own, o1_x_run_A_vs_B_lm = other)
  expect_identical(multi_record_parts(own, "A_vs_B_lm", main_file = "o1_y_run")$file, "o1_y_run")
  expect_identical(unname(multi_record_labels(recs, main_file = "o1_y_run")), c("y \u00b7 A vs B", "x \u00b7 A vs B"))
  # Without a file name: No file part, and the groups still show
  expect_identical(multi_record_labels(recs)[[1]], "A vs B")
})

test_that("records without groups or method fall back to the contrast, then the key", {
  rec <- list(source = list(kind = "link", link = "p1/DESeq2/SDY--over--Control"))
  p <- multi_record_parts(rec, "SDY--over--Control")
  expect_identical(p$pair, "SDY--over--Control")
  expect_true(is.na(p$method) && is.na(p$file))
  tab <- multi_record_table(list())
  expect_identical(nrow(tab), 0L)
  expect_identical(tab$label, character())
})

test_that("contrasts are chosen by file, pair, and method, keeping the current order", {
  pool <- toy_pool()
  saint <- multi_choose_records(pool, list(), methods = "SAINT")
  expect_length(saint, 8L)
  expect_true(all(vapply(saint, function(r) r$method == "SAINT", logical(1))))

  one <- multi_choose_records(
    pool,
    list(),
    files = "o43844_timstof_spectronaut_pep2",
    pairs = "WT_tuft vs cKO_tuft"
  )
  expect_identical(
    names(one),
    c(
      "o43844_timstof_spectronaut_pep2_WT_tuft_vs_cKO_tuft_lm",
      "o43844_timstof_spectronaut_pep2_WT_tuft_vs_cKO_tuft_SAINT"
    )
  )

  # Nothing chosen: Everything, with the records shown now first, in their order
  current <- rev(pool[1:3])
  all <- multi_choose_records(pool, current)
  expect_identical(names(all)[1:3], names(current))
  expect_setequal(names(all), names(pool))
  expect_length(multi_choose_records(pool, list(), methods = "nope"), 0L)

  # Records without a method are chosen as "(none)"
  pool[[1]]$method <- NA_character_
  expect_identical(names(multi_choose_records(pool, list(), methods = "(none)")), names(pool)[1])
})

test_that("saved sessions keep labels, and old renamings show as labels", {
  pool <- toy_pool()[1:2]
  pool[[1]]$label <- "Mine"
  saved <- save_state_multi_datasets(pool)
  expect_identical(saved[[1]]$label, "Mine")
  expect_null(saved[[2]]$label)

  rec <- pool[[2]]
  d <- saved[[2]]
  expect_null(multi_restored_label(d, rec, has_labels = TRUE))
  expect_identical(multi_restored_label(saved[[1]], pool[[1]], has_labels = TRUE), "Mine")
  # A session from before labels: The usual name, or one made unique, is no label
  expect_null(multi_restored_label(d, rec, has_labels = FALSE))
  d$name <- paste0(d$name, "_1")
  expect_null(multi_restored_label(d, rec, has_labels = FALSE))
  # ... a renamed one is
  d$name <- "my contrast"
  expect_identical(multi_restored_label(d, rec, has_labels = FALSE), "my contrast")
  # A contrast of the loaded dataset, under its bare name or its file's
  own <- list(name = "A_vs_B", source = "contrast", contrast = "A_vs_B")
  own_rec <- list(source = list(kind = "contrast", contrast = "A_vs_B"))
  expect_null(multi_restored_label(own, own_rec, FALSE))
  own$name <- "main_A_vs_B"
  expect_null(multi_restored_label(own, own_rec, FALSE, main_file = "main"))
  expect_identical(multi_restored_label(own, own_rec, FALSE), "main_A_vs_B")
})

test_that("labels survive the session JSON", {
  pool <- toy_pool()[1:2]
  pool[[1]]$label <- "Mine \u00b7 too"
  bundle <- list(
    meta = list(app = "exploreDE"),
    inputs = list(),
    multi = list(datasets = save_state_multi_datasets(pool), inputs = list())
  )
  path <- withr::local_tempfile(fileext = ".json")
  writeLines(save_state_to_json(bundle), path)
  back <- save_state_from_json(path)$multi
  expect_identical(back$datasets[[1]]$label, "Mine \u00b7 too")
  expect_null(back$datasets[[2]]$label)
})

# SUSHI runs of the same name: Result folders with parameters.tsv
sushi_run <- function(root, stamp, samples, types, cores = "8") {
  dir <- file.path(root, paste0("o1_EdgeR_A--over--B_", stamp))
  dir.create(dir, recursive = TRUE)
  writeLines(
    c(
      paste("cores", cores, sep = "\t"),
      paste("samples", samples, sep = "\t"),
      paste("transcriptTypes", types, sep = "\t"),
      paste("expressionName", '""', sep = "\t"),
      paste("name", "A--over--B", sep = "\t")
    ),
    file.path(dir, "parameters.tsv")
  )
  dir
}

test_that("a SUSHI run is read as its name without the time stamp and its parameters", {
  root <- withr::local_tempdir()
  dir <- sushi_run(root, "2026-12-08--09-49-37", "A1cere,B2cere", "protein_coding")
  run <- multi_read_run(dir)
  expect_identical(run$name, "o1_EdgeR_A--over--B")
  expect_identical(run$params[["samples"]], "A1cere,B2cere")
  expect_identical(run$params[["expressionName"]], "")
  expect_identical(multi_read_run(file.path(root, "none"))$params, character())
})

test_that("runs of the same name get chips for what differs: tissue from the sample names, other values", {
  root <- withr::local_tempdir()
  dirs <- c(
    sushi_run(root, "2026-12-07--16-23-12", "8wksA2thal,A18thal,B16thal", "protein_coding", cores = "4"),
    sushi_run(root, "2026-12-08--09-49-37", "8wksA1cere,A17cere", "protein_coding"),
    sushi_run(root, "2026-12-08--15-48-04", "8wksA1cere,A17cere", "protein_coding,long_noncoding"),
    sushi_run(root, "2026-12-08--16-22-18", "8wksA1cere,A17cere", "long_noncoding")
  )
  runs <- lapply(dirs, multi_read_run)
  # A run of another name gets none
  runs[[5]] <- list(name = "o1_EdgeR_C--over--D", params = c(samples = "x"))
  chips <- multi_run_chips(runs)
  expect_identical(
    vapply(chips[1:4], paste, "", collapse = " | "),
    c("thal | protein_coding", "cere | protein_coding", "cere | protein_coding+long_noncoding", "cere | long_noncoding")
  )
  # cores says how, not what: never a chip
  expect_identical(names(chips[[1]]), c("samples", "transcriptTypes"))
  expect_identical(chips[[5]], character())
  expect_identical(multi_run_chips(list(NULL, NULL)), list(character(), character()))

  # Samples sharing no end or start: their number; a number or empty value: parameter=value
  runs <- list(
    list(name = "r", params = c(samples = "x1,y2,z3", pValThreshGO = "0.01", specialOptions = "")),
    list(name = "r", params = c(samples = "q1,w2", pValThreshGO = "0.05", specialOptions = "a"))
  )
  chips <- multi_run_chips(runs)
  expect_identical(
    chips[[1]],
    c(samples = "3 samples", pValThreshGO = "pValThreshGO=0.01", specialOptions = "specialOptions=none")
  )
  expect_identical(chips[[2]][["specialOptions"]], "a")
  # The start of the names when their ends are the same
  chips <- multi_run_chips(list(
    list(name = "r", params = c(samples = "liver_1,liver_2")),
    list(name = "r", params = c(samples = "brain_1,brain_2"))
  ))
  expect_identical(unlist(chips), c(samples = "liver", samples = "brain"))
})

test_that("labels of same-name runs carry their chips, or the user's tag instead", {
  rec <- function(samples, tag = NULL) {
    list(
      designLevels = c("A", "B"),
      method = "EdgeR",
      run = list(name = "o1_EdgeR_A--over--B", params = c(samples = samples)),
      tag = tag
    )
  }
  results <- list(r1 = rec("A1thal,B1thal"), r2 = rec("A1cere,B1cere"), r3 = rec("A1cere,B1cere"))
  tab <- multi_record_table(results)
  expect_identical(tab$chips, c("thal", "cere", "cere"))
  expect_identical(tab$label, c("A vs B · thal", "A vs B · cere", "A vs B · cere 1"))
  expect_identical(tab$name, tab$label)
  expect_true(all(is.na(tab$tag)))

  results$r3$tag <- "lncRNA only"
  results$r1$label <- "Thalamus"
  tab <- multi_record_table(results)
  expect_identical(tab$label, c("Thalamus", "A vs B · cere", "A vs B · lncRNA only"))
  expect_identical(tab$name, c("Thalamus", "A vs B · cere", "A vs B"))
  expect_identical(tab$tag, c(NA, NA, "lncRNA only"))
  expect_identical(tab$chips, c("thal", "cere", "cere"))
})

test_that("chips are tags with the parameter as tooltip", {
  html <- as.character(shiny::tagList(multi_chip_tags(c(samples = "cere", transcriptTypes = "long_noncoding"))))
  expect_match(html, '<span class="label label-info"[^>]*title="samples"[^>]*>cere</span>')
  expect_match(html, 'title="transcriptTypes"[^>]*>long_noncoding<')
  expect_null(multi_chip_tags(character()))
})
