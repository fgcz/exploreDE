# =============================================================================
# Multi-DE dataset links — helpers (unit-testable; no Shiny session)
# Used by inst/app/server-multi-data-selection.R. A link is a gStore-relative
# result directory ("p1000/DESeq2_.../SDY--over--Control/") or exploreDE .h5ad
# file ("p1000/o2000_exploreDE/study.h5ad"), an exploreDE URL carrying one
# (".../?data=p1000/..."), an fgcz-sushi / fgcz-gstore link to an .h5ad
# ("https://fgcz-sushi.uzh.ch/projects/p1000/..."), or an absolute path under
# one of the data roots (the project browser's checkbox values).
# =============================================================================

# The path a link names: Spaces removed, an exploreDE URL reduced to its
# ?data= value, and an fgcz-sushi / fgcz-gstore link to an .h5ad to the part
# after /projects/ (without a query or fragment). Other links stay as they are
# and are refused by the path checks.
.multi_link_path <- function(link) {
  link <- gsub("\\s+", "", link)
  if (!grepl("^https?://", link)) {
    return(link)
  }
  host <- "^https?://fgcz-(sushi|gstore)\\.uzh\\.ch/projects/"
  if (grepl(host, link)) {
    rel <- sub("[?#].*$", "", sub(host, "", link))
    if (grepl("\\.h5ad$", rel, ignore.case = TRUE)) {
      return(rel)
    }
  }
  sub(".*\\?data=", "", link)
}

# nolint start: cyclocomp_linter. Path checks in sequence.
#' Resolve a multi-DE dataset link to a result under a data root
#'
#' The check is lexical, so it never follows the link anywhere first: A link
#' may not contain a `..` component, and an absolute path must lie under one of
#' `roots`. The first component below the root must be a project (`p` followed
#' by digits). A link ending in `.h5ad` must name a file (an exploreDE `.h5ad`,
#' `kind = "h5ad"`); any other link a directory holding `deResult.rds` or
#' `deResult.qs2` (a SUSHI result, `kind = "sushi"`).
#'
#' @param link Character(1): A gStore-relative path, an exploreDE `?data=` URL,
#'   an fgcz-sushi / fgcz-gstore link to an `.h5ad`, or an absolute path under
#'   one of `roots`.
#' @param roots Character: The data roots, e.g. `"/srv/gstore/projects"`.
#' @return `list(path, root, project, link, kind)` (`link` is root-relative,
#'   the form a saved session stores), or `NULL` when the link is rejected or
#'   holds no DE result.
#' @noRd
multi_resolve_dataset <- function(link, roots) {
  if (!is.character(link) || length(link) != 1L || is.na(link)) {
    return(NULL)
  }
  link <- .multi_link_path(link)
  if (!nzchar(link) || any(strsplit(link, "/", fixed = TRUE)[[1]] == "..")) {
    return(NULL)
  }
  h5ad <- grepl("\\.h5ad$", link, ignore.case = TRUE)
  for (root in sub("/+$", "", roots)) {
    if (startsWith(link, "/")) {
      if (!startsWith(link, paste0(root, "/"))) {
        next
      }
      rel <- substring(link, nchar(root) + 2L)
    } else {
      rel <- link
    }
    parts <- strsplit(rel, "/", fixed = TRUE)[[1]]
    parts <- parts[nzchar(parts) & parts != "."]
    if (!length(parts) || !grepl("^p[0-9]+$", parts[[1]])) {
      next
    }
    path <- paste(c(root, parts), collapse = "/")
    found <- if (h5ad) {
      file.exists(path) && !dir.exists(path)
    } else {
      file.exists(file.path(path, "deResult.rds")) || file.exists(file.path(path, "deResult.qs2"))
    }
    if (found) {
      return(list(
        path = path,
        root = root,
        project = parts[[1]],
        link = paste(parts, collapse = "/"),
        kind = if (h5ad) "h5ad" else "sushi"
      ))
    }
  }
  NULL
}
# nolint end

#' Does an LDAP lookup allow access to a project?
#'
#' The same rule the `?data=` loader applies: Employees (role `R_2`) see every
#' project, users (`R_3`) only the projects they belong to, anyone else none.
#'
#' @param lookup `list(roles = character, projects = character)`, as returned
#'   by the app's `ldap_lookup()`.
#' @param project Character(1), e.g. `"p1000"`.
#' @return `TRUE` or `FALSE`.
#' @noRd
ldap_allows_project <- function(lookup, project) {
  roles <- lookup$roles %||% character()
  if ("R_2" %in% roles) {
    return(TRUE)
  }
  if ("R_3" %in% roles) {
    return(isTRUE(project %in% (lookup$projects %||% character())))
  }
  FALSE
}

#' Load one SUSHI DE result directory for the multi-DE tabs
#'
#' Reads `deResult.rds` (or `deResult.qs2`) and builds its Multi-DE record with
#' `legacy_multi_contrast_from_eds()`, the converter every dataset in the
#' Multi-DE tabs goes through. Only call it on a directory returned by
#' `multi_resolve_dataset()`.
#'
#' @param path A result directory holding `deResult.rds` or `deResult.qs2`.
#' @return The Multi-DE record, with `ora` / `gsea` when GO was run, or `NULL`
#'   when the directory holds no DE result.
#' @noRd
multi_load_de_result <- function(path) {
  se <- read_se_any(path, "deResult")
  if (is.null(se)) {
    return(NULL)
  }
  eds <- new_explore_dataset(se)
  legacy_multi_contrast_from_eds(eds, eds$primary_contrast())
}

#' Label of a dataset added from an uploaded file
#'
#' The file name without its extension, reduced to letters, digits, `_` and
#' `-` (the label becomes part of Multi DE input ids) and made unique against
#' the labels already in use.
#'
#' @param filename The uploaded file's name.
#' @param existing Labels already in use.
#' @return Character(1).
#' @noRd
multi_upload_label <- function(filename, existing = character()) {
  label <- tools::file_path_sans_ext(basename(filename))
  label <- gsub("[^A-Za-z0-9_-]+", "_", label)
  label <- gsub("^_+|_+$", "", label)
  if (!nzchar(label)) {
    label <- "upload"
  }
  existing <- unique(existing) # the records repeat a label once per contrast
  make.unique(c(existing, label), sep = "_")[length(existing) + 1L]
}

#' Multi DE records of every contrast of a dataset
#'
#' One record per contrast, built with `legacy_multi_contrast_from_eds()`.
#' With a `label` the records are named `<label>_<contrast>`, so contrasts of
#' several datasets can sit side by side; without one they carry the bare
#' contrast names. The source recorded for saved sessions is the file's gStore
#' link (`kind = "link"`, with the link, the file's label and the contrast)
#' when `link` is given, else the upload (`kind = "upload"`, with the file's
#' label) when `uploaded` is `TRUE`, else the loaded dataset's own contrast
#' (`kind = "contrast"`). A contrast whose record cannot be built is left out
#' and named, with the error message, in the `failed` attribute.
#'
#' @param eds An `ExploreDataset`.
#' @param label The dataset's label, or `NULL`.
#' @param uploaded Whether the dataset came from a file added for Multi DE.
#' @param link The root-relative gStore link the file was added from
#'   (`multi_resolve_dataset()$link`), or `NULL`.
#' @return A named list of Multi DE records (empty when the dataset has no
#'   contrasts), with attribute `failed`: a character vector of error messages
#'   named by contrast, empty when every record was built.
#' @noRd
multi_records_from_dataset <- function(eds, label = NULL, uploaded = !is.null(label), link = NULL) {
  out <- list()
  failed <- character()
  counts <- NULL # the count methods, read once for all contrasts
  for (con in eds$contrasts()) {
    obj <- tryCatch(
      {
        counts <- counts %||% multi_count_list(eds)
        legacy_multi_contrast_from_eds(eds, con, counts)
      },
      error = function(e) e
    )
    if (inherits(obj, "error")) {
      failed[[con]] <- conditionMessage(obj)
      next
    }
    obj$source <- if (!is.null(link)) {
      list(kind = "link", link = link, file = label, contrast = con)
    } else if (uploaded) {
      list(kind = "upload", file = label, contrast = con)
    } else {
      list(kind = "contrast", contrast = con)
    }
    out[[if (is.null(label)) con else paste0(label, "_", con)]] <- obj
  }
  structure(out, failed = failed)
}

#' Rebuild a saved session's Multi DE dataset from its gStore link
#'
#' A SUSHI result directory is read again with `multi_load_de_result()`; an
#' `.h5ad` file with `read_h5ad`, and the record of the saved contrast taken
#' from `multi_records_from_dataset()`, as when the file was added. Contrasts
#' of one file share a read through `cache`. The link passes the same checks
#' as a link typed into the Data Selection tab.
#'
#' @param d A saved dataset: `list(name, source = "link", link)`, plus
#'   `contrast` for an `.h5ad`.
#' @param roots The data roots.
#' @param access_ok Function of a `multi_resolve_dataset()` result: May the
#'   user read it?
#' @param read_h5ad Function of a path returning a validated `ExploreDataset`;
#'   stops when the file cannot be used.
#' @param cache An environment holding the records of the files read so far.
#' @return The Multi DE record, or `NULL` when the link is not found, not
#'   accessible, or the contrast is not in the file. Errors reading the data
#'   are passed on.
#' @noRd
multi_restore_link <- function(d, roots, access_ok, read_h5ad, cache = new.env()) {
  resolved <- multi_resolve_dataset(d[["link"]], roots)
  if (is.null(resolved) || !isTRUE(access_ok(resolved))) {
    return(NULL)
  }
  if (!identical(resolved$kind, "h5ad")) {
    obj <- multi_load_de_result(resolved$path)
    if (!is.null(obj)) {
      obj$source <- list(kind = "link", link = resolved$link)
    }
    return(obj)
  }
  if (is.null(d[["contrast"]])) {
    return(NULL)
  }
  recs <- cache[[resolved$link]]
  if (is.null(recs)) {
    recs <- tryCatch(
      multi_records_from_dataset(
        read_h5ad(resolved$path),
        label = multi_upload_label(resolved$path),
        link = resolved$link
      ),
      error = function(e) e
    )
    assign(resolved$link, recs, envir = cache)
  }
  if (inherits(recs, "error")) {
    stop(recs)
  }
  hit <- Filter(function(x) identical(x[["source"]][["contrast"]], d[["contrast"]]), recs)
  if (length(hit)) hit[[1]] else NULL
}

# ---- Labels and choosing contrasts -----------------------------------------------
# A Multi DE record is keyed by its name ("<file>_<contrast>"), which input ids,
# column names, and saved sessions use. What the app shows is a label built from
# the file, the pair of groups, and the method; the user may edit it
# (`record$label`). Keys never change when a label does.

#' Short names for the files in Multi DE
#'
#' The underscore-separated parts every file shares at the start and at the
#' end are left out, and underscores become spaces: `o43844_timstof_diann_pep2`
#' and `o43844_astral_diann_pep2` become "timstof diann" and "astral diann".
#' With fewer than two files, or when leaving the parts out would make a name
#' empty or two names the same, the names are only spaced.
#'
#' @param files File labels (`record$source$file`).
#' @return The short names, named by file label (one per unique file).
#' @noRd
multi_file_short_names <- function(files) {
  u <- unique(as.character(files[!is.na(files) & nzchar(files)]))
  spaced <- stats::setNames(gsub("_", " ", u), u)
  if (length(u) < 2L) {
    return(spaced)
  }
  tok <- strsplit(u, "_", fixed = TRUE)
  n_shared <- function(lists) {
    k <- 0L
    while (k < min(lengths(lists)) && length(unique(vapply(lists, `[`, "", k + 1L))) == 1L) {
      k <- k + 1L
    }
    k
  }
  pre <- n_shared(tok)
  suf <- n_shared(lapply(tok, rev))
  short <- vapply(
    tok,
    function(t) {
      keep <- if (length(t) > pre + suf) t[(pre + 1L):(length(t) - suf)] else character()
      paste(keep, collapse = " ")
    },
    ""
  )
  if (any(!nzchar(short)) || anyDuplicated(short)) {
    return(spaced)
  }
  stats::setNames(short, u)
}

#' The file, pair of groups, and method of a Multi DE record
#'
#' @param rec A Multi DE record.
#' @param key Its name.
#' @param main_file The label of the loaded dataset's file, for its own
#'   contrasts (`source$kind == "contrast"`), or `NULL`.
#' @return `list(file, pair, method)`, `NA` where unknown. `pair` is the
#'   test and reference groups ("WT_tuft vs cKO_tuft", from `designLevels`),
#'   else the contrast as the dataset names it, else the key.
#' @noRd
multi_record_parts <- function(rec, key, main_file = NULL) {
  src <- rec[["source"]]
  file <- src[["file"]] %||% if (identical(src[["kind"]], "contrast")) main_file
  pair <- .multi_group_pair(rec[["designLevels"]])
  if (is.na(pair)) {
    pair <- .multi_one_string(rec[["contrastKey"]] %||% src[["contrast"]])
  }
  list(
    file = .multi_one_string(file),
    pair = if (is.na(pair)) key else pair,
    method = .multi_one_string(rec[["method"]])
  )
}

# A single non-empty string, else NA.
.multi_one_string <- function(x) {
  if (is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)) x else NA_character_
}

# "<test> vs <reference>" from a record's two groups, else NA.
.multi_group_pair <- function(groups) {
  if (!is.character(groups) || length(groups) != 2L || anyNA(groups) || !all(nzchar(groups))) {
    return(NA_character_)
  }
  paste(groups[[1]], "vs", groups[[2]])
}

#' The table of Multi DE records: file, pair of groups, method, and label
#'
#' Labels show what tells the records apart: The file only when there are
#' several files ([multi_file_short_names()]), the pair of groups always (with
#' spaces for underscores), the method only when there are several methods,
#' joined by a middle dot. A label the user gave (`record$label`) is kept as it
#' is. Labels are made unique.
#'
#' @param results Named list of Multi DE records.
#' @param main_file See [multi_record_parts()].
#' @return A data frame with one row per record, in order: `key`, `file`,
#'   `pair`, `method`, and `label`.
#' @noRd
multi_record_table <- function(results, main_file = NULL) {
  keys <- names(results) %||% character()
  parts <- Map(multi_record_parts, results, keys, MoreArgs = list(main_file = main_file))
  field <- function(f) vapply(parts, function(p) p[[f]], "", USE.NAMES = FALSE)
  tab <- data.frame(key = keys, file = field("file"), pair = field("pair"), method = field("method"))
  if (!nrow(tab)) {
    tab$label <- character()
    return(tab)
  }
  label <- .multi_built_labels(tab)
  given <- vapply(results, function(r) .multi_one_string(r[["label"]]), "", USE.NAMES = FALSE)
  label[!is.na(given)] <- given[!is.na(given)]
  tab$label <- make.unique(label, sep = " ")
  tab
}

# The labels multi_record_table() builds: File (when several), groups, and
# method (when several).
.multi_built_labels <- function(tab) {
  short <- multi_file_short_names(tab$file)
  na <- rep(NA_character_, nrow(tab))
  file <- if (length(short) > 1L) unname(short[tab$file]) else na
  method <- if (length(unique(stats::na.omit(tab$method))) > 1L) tab$method else na
  parts <- cbind(file, gsub("_", " ", tab$pair), method)
  apply(parts, 1L, function(p) paste(p[!is.na(p)], collapse = " \u00b7 "))
}

#' Multi DE labels, named by key
#' @inheritParams multi_record_table
#' @return Character, named by key.
#' @noRd
multi_record_labels <- function(results, main_file = NULL) {
  tab <- multi_record_table(results, main_file)
  stats::setNames(tab$label, tab$key)
}

#' Choose Multi DE records by file, pair of groups, and method
#'
#' @param pool All records loaded (named list).
#' @param current The records shown now, whose order is kept.
#' @param files,pairs,methods The chosen values; empty or `NULL` means any.
#'   `methods` may hold `"(none)"` for records without a method.
#' @param main_file See [multi_record_parts()].
#' @return The chosen records of `pool`: Those in `current` first, in its
#'   order, then the others in the pool's order.
#' @noRd
multi_choose_records <- function(pool, current, files = NULL, pairs = NULL, methods = NULL, main_file = NULL) {
  tab <- multi_record_table(pool, main_file)
  method <- ifelse(is.na(tab$method), "(none)", tab$method)
  keep <- (!length(files) | tab$file %in% files) &
    (!length(pairs) | tab$pair %in% pairs) &
    (!length(methods) | method %in% methods)
  chosen <- tab$key[keep]
  ordered <- c(intersect(names(current), chosen), setdiff(chosen, names(current)))
  pool[ordered]
}

#' Whether a Multi DE record has raw p-values
#'
#' SAINTexpress has none (`pValue` all NA, `fdr` = BFDR).
#' @param rec A Multi DE record (`seqAnno` with `pValue`).
#' @return `TRUE` or `FALSE`.
#' @noRd
multi_record_has_pvalue <- function(rec) {
  p <- rec$seqAnno$pValue
  !is.null(p) && any(!is.na(p))
}

#' A contrast's raw p-values, or its FDR when it has none
#'
#' For "Raw" in the Multi DE Tile and Upset tabs: A contrast without raw
#' p-values (SAINTexpress) is judged on its FDR, not left out.
#' @param seqAnno A Multi DE record's `seqAnno`.
#' @return Numeric, one per row.
#' @noRd
multi_raw_or_fdr <- function(seqAnno) {
  if (multi_record_has_pvalue(list(seqAnno = seqAnno))) {
    as.numeric(seqAnno$pValue)
  } else {
    as.numeric(seqAnno$fdr)
  }
}
