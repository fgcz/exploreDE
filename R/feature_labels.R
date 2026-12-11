# Feature labels: what a feature is called on plots, in pickers, hovers and downloads.
#
# One table per dataset (ExploreDataset$feature_labels()), built here from the
# feature annotation: a gene symbol where there is one, else the protein
# accession, with the peptide or the site for sub-protein features. Labels are
# unique within a table, so a plot never shows two rows under one name. The app
# reads every label through this table (label_features() and friends in
# inst/app/server-featureBucket.R).

# Feature kinds that get a label from their annotation. The ids of the others
# (genes, transcripts, guides) are names already, symbols made unique: They
# are their own labels.
.LABEL_KINDS_NAMED <- c("protein", "peptide", "phospho", "feature")
# Kinds below a protein.
.LABEL_KINDS_SUB <- c("peptide", "phospho")
# A protein group id is spelled out in a label up to this many characters.
.LABEL_GROUP_WIDTH <- 30L

# The label modes and what the "Label features by" radio calls them.
.LABEL_MODES <- c("Gene Symbol" = "gene_name", "Protein ID" = "protein_Id", "Feature ID" = "feature_id")

# A character vector of length n from an annotation column (one value stands
# for all features): trimmed, with "" and NA alike as NA. NULL (no such
# column) gives all NA.
.label_chr <- function(x, n) {
  if (is.null(x)) {
    return(rep(NA_character_, n))
  }
  x <- trimws(as.character(x))
  x[!nzchar(x)] <- NA_character_
  rep_len(x, n)
}

#' protein_accession
#' The accession a protein (group) id is known by: Its leading member, and of a
#' FASTA-style id the accession field. `P11216;P11217` gives `P11216`,
#' `sp|O75533|SF3B1_HUMAN` gives `O75533`. A prefix marking a decoy or
#' contaminant stays: `rev_sp|P1|X` gives `rev_P1`, `Y-FGCZCont00090` itself.
#' @param protein Character vector of protein (group) ids.
#' @return Character vector, `NA` where `protein` is.
#' @noRd
protein_accession <- function(protein) {
  first <- sub("[;, ].*$", "", as.character(protein))
  fasta <- !is.na(first) & grepl("^[A-Za-z_]*[A-Za-z]{2}\\|[^|]+\\|", first)
  first[fasta] <- sub("^([A-Za-z_]*?)[A-Za-z]{2}\\|([^|]+)\\|.*$", "\\1\\2", first[fasta], perl = TRUE)
  first
}

#' site_short
#' A modification site as residue and position: `S385`, several sites of one
#' feature as `S123/T125`. Taken from the residue and position columns
#' (prolfquapp's `modAA`, `posInProtein`) where both are known, else read from
#' the site id (`O60664_S385~PEPTIDE`): The peptides after `~` are dropped, then
#' the feature's own accession in front. A site id that does not start with
#' the accession is kept whole, since an accession (`O00555`) looks like a site.
#' @param site Site ids, or `NULL`.
#' @param residue,position Modified residue(s) and position(s), or `NULL`;
#'   several are separated by `;`, `,`, `|` or `/`.
#' @param accession Accession of each feature's protein, or `NULL`.
#' @return Character vector, `NA` where nothing is known.
#' @noRd
site_short <- function(site = NULL, residue = NULL, position = NULL, accession = NULL) {
  n <- max(length(site), length(residue), length(position))
  site <- .label_chr(site, n)
  residue <- .label_chr(residue, n)
  position <- .label_chr(position, n)
  accession <- .label_chr(accession, n)

  out <- rep(NA_character_, n)
  both <- !is.na(residue) & !is.na(position)
  out[both] <- paste0(residue[both], position[both])
  several <- which(both & grepl("[;,|/]", paste(residue, position)))
  out[several] <- vapply(
    several,
    function(i) paste0(strsplit(residue[i], "[;,|/] *")[[1]], strsplit(position[i], "[;,|/] *")[[1]], collapse = "/"),
    character(1)
  )

  from_id <- is.na(out) & !is.na(site)
  id <- sub("~.*$", "", site[from_id])
  acc <- accession[from_id]
  own <- !is.na(acc) & startsWith(id, paste0(acc, "_"))
  rest <- substring(id[own], nchar(acc[own]) + 2L)
  # Behind the accession: the sites, joined by "_" or not at all (S123_T125,
  # S123T125), or FragPipe's start_end_count_sites, of which the sites count.
  id[own] <- vapply(
    strsplit(rest, "_", fixed = TRUE),
    function(fields) {
      sites <- fields[grepl("^([A-Za-z][0-9]+)+$", fields)]
      if (!length(sites)) {
        return(paste(fields, collapse = "_"))
      }
      paste(unlist(regmatches(sites, gregexpr("[A-Za-z][0-9]+", sites))), collapse = "/")
    },
    character(1)
  )
  out[from_id] <- id
  out
}

# A peptide sequence with its modifications, written as a mass (`M[15.9949]`)
# or a name (`M(ox)`), marked by a star: `M*`.
.peptide_mods <- function(peptide) gsub("\\[[^]]*\\]|\\([^)]*\\)", "*", peptide)

#' peptide_short
#' A peptide sequence short enough for a label: modifications as `M*`, and a
#' sequence still longer than `width` cut to its start, `...` and its last
#' five characters, so both ends show.
#' @param peptide Character vector of (modified) sequences.
#' @param width Longest label, at least 12.
#' @return Character vector.
#' @noRd
peptide_short <- function(peptide, width = 20L) {
  peptide <- .peptide_mods(peptide)
  n <- nchar(peptide)
  long <- which(!is.na(peptide) & n > width)
  peptide[long] <- paste0(substr(peptide[long], 1L, width - 8L), "...", substring(peptide[long], n[long] - 4L))
  peptide
}

# Labels numbered where they repeat: X, X #2, X #3.
.labels_number <- function(label) {
  nth <- stats::ave(seq_along(label), label, FUN = seq_along)
  label[nth > 1L] <- paste0(label[nth > 1L], " #", nth[nth > 1L])
  make.unique(label, sep = " #")
}

# Labels made unique: Each of `alternatives` (longer forms, in order) replaces
# the labels still shared by several features; what is left is numbered.
.labels_unique <- function(label, alternatives = list()) {
  for (alt in alternatives) {
    dup <- duplicated(label) | duplicated(label, fromLast = TRUE)
    if (!any(dup)) {
      return(label)
    }
    use <- dup & !is.na(alt)
    label[use] <- alt[use]
  }
  .labels_number(label)
}

# name + sub-feature, joined by `sep` (one per feature: "_" for
# accession_site). Either may be NA: then the other alone, NA when both are.
.label_join <- function(name, sub, sep = " ") {
  as.character(ifelse(is.na(name), sub, ifelse(is.na(sub), name, paste0(name, sep, sub))))
}

# The label columns of a label table, from its annotation columns
# (feature_label_table() documents the rules).
.feature_labels_build <- function(ann) {
  fid <- ann$feature_id
  is_peptide <- ann$kind == "peptide"
  sub_protein <- ann$kind %in% .LABEL_KINDS_SUB
  # The part below the protein: short, and the longer forms that tell two apart
  sub_whole <- ifelse(is_peptide, ann$peptide, ifelse(ann$kind == "phospho", ann$site, NA_character_))
  sub <- ifelse(is_peptide, peptide_short(sub_whole), sub_whole)
  sub_longer <- list(ifelse(is_peptide, .peptide_mods(sub_whole), sub_whole), sub_whole)
  # Labelled by id: Ids that are names already, and a peptide or site nothing is known of
  by_id <- !ann$kind %in% .LABEL_KINDS_NAMED | (sub_protein & is.na(sub))

  # A protein group: its leading accession and how many more it holds; whole
  # only to tell two such apart, and only while that stays short
  more <- lengths(strsplit(ann$protein, ";", fixed = TRUE)) - 1L
  group <- ifelse(!is.na(ann$protein) & more > 0L, paste0(ann$accession, " +", more), ann$accession)
  members <- ifelse(more > 0L & nchar(ann$protein) <= .LABEL_GROUP_WIDTH, ann$protein, NA_character_)

  # By accession: P11216 +1, P22102 TVAPMPPAQDHK, P27361_Y204
  sep <- ifelse(ann$kind == "phospho", "_", " ")
  acc <- ifelse(sub_protein, ann$accession, group)
  by_acc <- .label_join(acc, sub, sep)
  by_acc_longer <- c(
    lapply(sub_longer, function(s) .label_join(acc, s, sep)),
    list(.label_join(group, sub_whole, sep), .label_join(members, sub_whole, sep))
  )

  # By symbol: without one, the label by accession. A protein group adds how
  # many more proteins it holds, as by accession: Myh9 +2.
  has_symbol <- !is.na(ann$symbol)
  only_symbol <- function(x) ifelse(has_symbol, x, NA_character_)
  sym <- ifelse(!sub_protein & !is.na(ann$protein) & more > 0L, paste0(ann$symbol, " +", more), ann$symbol)
  by_sym <- ifelse(has_symbol, .label_join(sym, sub), by_acc)
  by_sym_whole <- .label_join(ann$symbol, sub_whole)
  in_brackets <- function(x) ifelse(has_symbol & !is.na(x), paste0(by_sym_whole, " (", x, ")"), NA_character_)
  by_sym_longer <- c(
    lapply(sub_longer, function(s) only_symbol(.label_join(ann$symbol, s))),
    list(
      in_brackets(group),
      in_brackets(members),
      # A name without a protein behind it (metabolomics): the id
      in_brackets(ifelse(sub_protein | !is.na(ann$protein), NA_character_, fid))
    ),
    lapply(by_acc_longer, function(alt) ifelse(has_symbol, NA_character_, alt))
  )

  finish <- function(label, alternatives) {
    label[by_id | is.na(label)] <- fid[by_id | is.na(label)]
    .labels_unique(label, lapply(alternatives, function(alt) replace(alt, by_id, NA_character_)))
  }
  ann$label <- finish(by_sym, by_sym_longer)
  ann$label_protein <- finish(by_acc, by_acc_longer)
  ann
}

#' feature_label_table
#' The label table of a set of features, from their annotation.
#'
#' Two labels per feature, each unique within the table:
#' - `label` ("Gene Symbol"): The gene symbol; without one the accession. A
#'   protein group adds how many more proteins it holds (`MYH9 +2`), as by
#'   accession. Peptides add their sequence (`GART TVAPMPPAQDHK`, long ones shortened),
#'   sites their residue and position (`MAPK3 Y204`, `MAPK3 T202/Y204`; without
#'   a symbol `P27361_Y204`). Metabolomics features take their name.
#' - `label_protein` ("Protein ID"): The same by accession (`P27361_Y204`,
#'   `P22102 TVAPMPPAQDHK`); a protein group is its leading accession and how
#'   many more it holds (`P11216 +1`).
#'
#' Labels shared by several features are told apart by the next longer form:
#' the whole peptide sequence, the accession in brackets (`glnA (A0QND6)`,
#' `TAOK3 (Q9H2K8 +1)`), then the members of a short protein group, and a
#' running number (` #2`) as the last resort. Long protein group ids never
#' become part of a label; hovers and downloads have them.
#' Features whose ids are names already (genes, transcripts, guides) are
#' labelled by their id in both, as is a feature nothing is known of. Their
#' `symbol` is kept even where it is the id (a single-transcript gene), so that
#' searching by gene symbol finds every transcript of a gene.
#'
#' @param feature_id Feature ids, unique.
#' @param kind What a feature is (`ExploreDataset$feature_id_kind()`): One
#'   value, or one per feature.
#' @param symbol Gene symbols (metabolomics: names), or `NULL`.
#' @param protein Protein (group) ids, or `NULL`; for proteins the feature ids
#'   stand in.
#' @param accession Accession of each feature's leading protein, or `NULL` to
#'   read it from `protein`.
#' @param peptide Peptide sequences, or `NULL`.
#' @param site,residue,position Site ids, modified residues and positions, or
#'   `NULL` (see `site_short()`).
#' @return A data frame with rownames and column `feature_id`, and `kind`,
#'   `symbol`, `accession`, `protein`, `peptide`, `site`, `label` and
#'   `label_protein` (all character, `NA` where unknown).
#' @noRd
feature_label_table <- function(
  feature_id,
  kind = "protein",
  symbol = NULL,
  protein = NULL,
  accession = NULL,
  peptide = NULL,
  site = NULL,
  residue = NULL,
  position = NULL
) {
  fid <- as.character(feature_id)
  n <- length(fid)
  kind <- rep_len(as.character(kind %||% "protein"), n)
  kind[is.na(kind)] <- "protein"

  protein <- .label_chr(protein, n)
  is_protein <- kind == "protein" & is.na(protein)
  protein[is_protein] <- fid[is_protein]
  given <- .label_chr(accession, n)
  accession <- ifelse(is.na(given), protein_accession(protein), given)
  # A "symbol" that only repeats the id of a protein, peptide, site or
  # metabolite says nothing
  symbol <- .label_chr(symbol, n)
  repeats <- !is.na(symbol) & (symbol == fid | (!is.na(protein) & symbol == protein))
  symbol[repeats & kind %in% .LABEL_KINDS_NAMED] <- NA_character_

  .feature_labels_build(data.frame(
    feature_id = fid,
    kind = kind,
    symbol = symbol,
    accession = accession,
    protein = protein,
    peptide = .label_chr(peptide, n),
    site = ifelse(kind == "phospho", site_short(site, residue, position, accession), NA_character_),
    row.names = fid,
    stringsAsFactors = FALSE
  ))
}

# The feature annotation columns each label part is read from, by backend:
# the proteomics SummarizedExperiment's names (after standardise_columns()),
# then the .h5ad `label_*` ones.
.LABEL_COLUMNS <- list(
  symbol = c("gene_name", "label_gene_symbol", "gene_symbol"),
  protein = c("protein_Id", "label_protein_id", "protein_id"),
  accession = c("IDcolumn", "label_idcolumn", "proteinname", "label_proteinname"),
  peptide = c("peptide_Id", "label_peptide_id", "label_peptide"),
  site = c("site", "label_site"),
  residue = c("modAA", "label_modaa"),
  position = c("posInProtein", "label_posinprotein")
)

#' feature_labels_from_features
#' The label table of a dataset, from its `features()` table: The annotation
#' columns are found by name (`.LABEL_COLUMNS`) and handed to
#' `feature_label_table()`.
#' @param features `ExploreDataset$features()`: rownames are the feature ids.
#' @param kind `ExploreDataset$feature_id_kind()`.
#' @return The label table.
#' @noRd
feature_labels_from_features <- function(features, kind) {
  parts <- lapply(.LABEL_COLUMNS, function(candidates) {
    col <- intersect(candidates, colnames(features))
    if (length(col)) features[[col[[1]]]]
  })
  do.call(feature_label_table, c(list(feature_id = rownames(features), kind = kind %||% "gene"), parts))
}

#' feature_labels_merge
#' One label table for several datasets (Multi DE: the loaded dataset and the
#' linked files): Every feature once, annotated by the first table that has
#' it, with the labels built again so that they are unique across all.
#' @param tables List of label tables; `NULL` entries are skipped.
#' @return A label table; `NULL` when no table is given.
#' @noRd
feature_labels_merge <- function(tables) {
  tables <- Filter(Negate(is.null), tables)
  # Contrasts of one file share one table
  tables <- tables[!duplicated(lapply(tables, function(t) t$feature_id))]
  if (!length(tables)) {
    return(NULL)
  }
  if (length(tables) == 1L) {
    return(tables[[1]])
  }
  all <- do.call(rbind, unname(tables))
  all <- all[!duplicated(all$feature_id), , drop = FALSE]
  rownames(all) <- all$feature_id
  .feature_labels_build(all)
}

#' feature_label_modes
#' The label modes a label table offers, most telling first: by gene symbol
#' (metabolomics: name) when a feature has one, by protein id when that
#' differs from the feature id, and always by feature id. The first is the
#' default.
#' @param labels A label table.
#' @return Named character vector: values `gene_name`, `protein_Id`,
#'   `feature_id`, named as the "Label features by" radio shows them.
#' @noRd
feature_label_modes <- function(labels) {
  modes <- .LABEL_MODES["Feature ID"]
  if (is.null(labels) || !nrow(labels)) {
    return(modes)
  }
  named <- labels$kind %in% .LABEL_KINDS_NAMED
  if (any(named & labels$label_protein != labels$feature_id)) {
    modes <- c(.LABEL_MODES["Protein ID"], modes)
  }
  if (any(named & !is.na(labels$symbol))) {
    by_name <- .LABEL_MODES["Gene Symbol"]
    if (all(labels$kind[named] == "feature")) {
      names(by_name) <- "Name"
    }
    modes <- c(by_name, modes)
  }
  modes
}

# Feature kinds a gene symbol finds several of, or a feature by another name:
# proteins, their peptides and sites, and transcripts. (Genes and guides are
# found by their ids; metabolites are named by their ids' names.)
.SEARCH_KINDS_GENE <- c("protein", "peptide", "phospho", "isoform")

#' feature_search_modes
#' The "Search by" modes a label table offers: Always by feature; by protein
#' id when features lie below their protein (peptides, sites), so that one id
#' stands for several; by gene symbol when proteins, peptides, sites or
#' transcripts have one. The default is by gene symbol where offered
#' (`feature_search_default()`).
#' @param labels A label table, or `NULL`.
#' @return Named character vector: values `feature_id`, `protein_Id`,
#'   `gene_name`, named as the radio shows them.
#' @noRd
feature_search_modes <- function(labels) {
  modes <- c(Feature = "feature_id")
  if (is.null(labels) || !nrow(labels)) {
    return(modes)
  }
  if (any(labels$kind %in% .LABEL_KINDS_SUB & !is.na(labels$protein) & labels$protein != labels$feature_id)) {
    modes <- c(modes, "Protein ID" = "protein_Id")
  }
  if (any(labels$kind %in% .SEARCH_KINDS_GENE & !is.na(labels$symbol))) {
    modes <- c(modes, "Gene Symbol" = "gene_name")
  }
  modes
}

#' @rdname feature_search_modes
#' @noRd
feature_search_default <- function(labels) {
  if ("gene_name" %in% feature_search_modes(labels)) "gene_name" else "feature_id"
}

#' feature_search_names
#' What a picker lists in a "Search by" mode other than by feature: The gene
#' symbols (`gene_name`) or protein ids (`protein_Id`) of the features, each
#' once, standing for all its features (`resolve_features()`).
#' @param labels A label table, or `NULL`.
#' @param mode `gene_name` or `protein_Id`.
#' @param ids Feature ids to take the names of, in the order to list them
#'   (e.g. by p-value); `NULL` takes the whole table in its order.
#' @return Character vector, or `NULL` when no feature has such a name (or
#'   the mode is `feature_id`).
#' @noRd
feature_search_names <- function(labels, mode, ids = NULL) {
  if (is.null(labels) || !isTRUE(mode %in% c("gene_name", "protein_Id"))) {
    return(NULL)
  }
  rows <- if (is.null(ids)) {
    labels
  } else {
    labels[match(as.character(ids), labels$feature_id, nomatch = 0L), , drop = FALSE]
  }
  names <- if (identical(mode, "gene_name")) {
    rows$symbol[rows$kind %in% .SEARCH_KINDS_GENE]
  } else {
    sub <- rows$kind %in% .LABEL_KINDS_SUB & rows$protein != rows$feature_id
    rows$protein[sub]
  }
  names <- unique(names[!is.na(names)])
  if (length(names)) names
}

#' feature_label
#' The labels of features in a label mode. A feature the table does not have,
#' and every feature in mode `feature_id`, is labelled by its id.
#' @param ids Feature ids.
#' @param labels A label table, or `NULL`.
#' @param mode `gene_name`, `protein_Id` or `feature_id`.
#' @param width Cut labels longer than this, ending them in `...`; `NULL`
#'   leaves them whole. Cut labels are made unique again.
#' @return Character vector as long as `ids`.
#' @noRd
feature_label <- function(ids, labels, mode = "gene_name", width = NULL) {
  ids <- as.character(ids)
  col <- switch(mode %||% "gene_name", gene_name = "label", protein_Id = "label_protein", NULL)
  out <- ids
  if (!is.null(col) && !is.null(labels) && length(ids)) {
    found <- labels[[col]][match(ids, labels$feature_id)]
    out <- ifelse(is.na(found), ids, found)
  }
  if (!is.null(width)) {
    long <- nchar(out) > width
    if (any(long)) {
      out[long] <- paste0(substr(out[long], 1L, width - 3L), "...")
      out <- .labels_number(out)
    }
  }
  out
}

# One line of a hover or a picker entry: at most `width` characters.
.label_clip <- function(x, width = 80L) {
  long <- !is.na(x) & nchar(x) > width
  x[long] <- paste0(substr(x[long], 1L, width - 3L), "...")
  x
}

#' feature_hover
#' Hover text of features: the label in bold, then the feature id and what
#' else is known (gene, protein, peptide, site), one per line, long values cut.
#' @param ids Feature ids.
#' @param labels A label table, or `NULL`.
#' @param mode Label mode of the first line.
#' @return Character vector of HTML, as plotly shows it.
#' @noRd
feature_hover <- function(ids, labels, mode = "gene_name") {
  ids <- as.character(ids)
  label <- feature_label(ids, labels, mode)
  out <- paste0("<b>", label, "</b>")
  add <- function(out, name, value, skip = NULL) {
    value <- as.character(value)
    show <- !is.na(value) & (if (is.null(skip)) TRUE else value != skip)
    out[show] <- paste0(out[show], "<br>", name, ": ", .label_clip(value[show]))
    out
  }
  out <- add(out, "ID", ids, skip = label)
  if (is.null(labels)) {
    return(out)
  }
  row <- labels[match(ids, labels$feature_id), , drop = FALSE]
  out <- add(out, "Gene", row$symbol, skip = label)
  out <- add(out, "Protein", row$protein, skip = ids)
  out <- add(out, "Peptide", row$peptide)
  add(out, "Site", row$site)
}

#' feature_label_columns
#' A table with the features' label and annotation next to their id, for
#' tables shown and downloaded: `label` (in the label mode) and, where known
#' and not in the table yet, `gene_symbol`, `protein`, `peptide` and `site`,
#' placed behind the id column. Nothing is added when no feature has a label
#' other than its id.
#' @param df A data frame.
#' @param labels A label table, or `NULL`.
#' @param mode Label mode of the `label` column.
#' @param id_col The column of `df` holding the feature ids.
#' @return `df` with the columns added.
#' @noRd
feature_label_columns <- function(df, labels, mode = "gene_name", id_col = "feature_id") {
  if (is.null(labels) || !id_col %in% colnames(df) || !nrow(df)) {
    return(df)
  }
  ids <- as.character(df[[id_col]])
  row <- labels[match(ids, labels$feature_id), , drop = FALSE]
  label <- feature_label(ids, labels, if (identical(mode, "feature_id")) "gene_name" else mode)
  add <- list(label = label, gene_symbol = row$symbol, protein = row$protein, peptide = row$peptide, site = row$site)
  same_as_id <- function(v) all(is.na(v) | v == ids)
  # What a DE table brings under its own name is not repeated
  own <- c(gene_name = "gene_symbol", protein_Id = "protein", peptide_Id = "peptide")
  have <- c(colnames(df), own[intersect(names(own), colnames(df))])
  add <- add[!names(add) %in% have & !vapply(add, same_as_id, logical(1))]
  if (!length(add)) {
    return(df)
  }
  at <- match(id_col, colnames(df))
  out <- cbind(df[seq_len(at)], as.data.frame(add, stringsAsFactors = FALSE), df[-seq_len(at)])
  rownames(out) <- rownames(df)
  out
}

#' feature_choices
#' The entries of a feature picker (a server-side selectize): one per feature,
#' shown by its label, found by typing any part of its label, id, gene symbol,
#' accession, protein id, peptide or site.
#' @param labels A label table.
#' @param ids Feature ids to offer, in order; `NULL` offers the whole table.
#' @param mode Label mode the entries are shown in.
#' @return A data frame with columns `value` (the feature id), `label` and
#'   `keys` (the further names the feature is found by), for
#'   `updateSelectizeInput(choices = , server = TRUE)` with the options of
#'   `feature_choice_options()`.
#' @noRd
feature_choices <- function(labels, ids = NULL, mode = "gene_name") {
  ids <- as.character(ids %||% labels$feature_id)
  if (is.null(labels)) {
    return(data.frame(value = ids, label = ids, keys = rep("", length(ids)), stringsAsFactors = FALSE))
  }
  row <- labels[match(ids, labels$feature_id), , drop = FALSE]
  label <- feature_label(ids, labels, mode)
  # Every further name of a feature once: what the label does not say already
  keys <- rep("", length(ids))
  seen <- list(label)
  for (name in list(ids, row$label, row$label_protein, row$symbol, row$protein, row$peptide)) {
    name <- .label_clip(as.character(name), 200L)
    new <- !is.na(name) & !Reduce(`|`, lapply(seen, function(s) !is.na(s) & s == name))
    keys[new] <- paste(keys[new], name[new])
    seen <- c(seen, list(name))
  }
  data.frame(value = ids, label = label, keys = trimws(keys), stringsAsFactors = FALSE)
}

#' feature_choice_options
#' The selectize options that go with `feature_choices()`: Typing searches the
#' label and the keys.
#' @return A list for `updateSelectizeInput(options = )`.
#' @noRd
feature_choice_options <- function() {
  list(valueField = "value", labelField = "label", searchField = c("label", "keys"))
}

#' feature_names
#' Every name the features of a label table go by: ids, labels, gene symbols,
#' accessions, protein ids and peptide sequences. What a pattern is matched
#' against.
#' @param labels A label table.
#' @return Character vector, unique.
#' @noRd
feature_names <- function(labels) {
  cols <- c("feature_id", "label", "label_protein", "symbol", "accession", "protein", "peptide")
  names <- unique(unlist(labels[cols], use.names = FALSE))
  names[!is.na(names)]
}

#' resolve_features
#' Feature ids for what a user picked or typed. A name that is a feature id
#' stands for that feature. Any other is looked up, ignoring case, among the
#' labels, gene symbols, accessions, protein ids and peptide sequences: A
#' gene symbol or protein id gives every feature of it (all peptides or sites
#' of a protein). A name nothing is known by is returned as it is, so callers
#' can check it themselves (CRISPR gene names).
#' @param tokens Character vector of names.
#' @param labels A label table, or `NULL` (the names as entered).
#' @return Character vector of feature ids, in the order of `tokens`, unique.
#' @noRd
resolve_features <- function(tokens, labels = NULL) {
  tokens <- unique(as.character(tokens))
  tokens <- tokens[!is.na(tokens) & nzchar(tokens)]
  if (is.null(labels) || !length(tokens)) {
    return(tokens)
  }
  out <- as.list(tokens)
  other <- !tokens %in% labels$feature_id
  if (any(other)) {
    wanted <- tolower(tokens[other])
    hits <- lapply(c("label", "label_protein", "symbol", "accession", "protein", "peptide"), function(col) {
      key <- tolower(labels[[col]])
      at <- which(key %in% wanted)
      data.frame(name = key[at], row = at, stringsAsFactors = FALSE)
    })
    hits <- do.call(rbind, hits)
    hits <- hits[order(hits$row), , drop = FALSE]
    # name -> the feature ids that go by it, in the table's order
    by_name <- split(labels$feature_id[hits$row], hits$name)
    at <- match(wanted, names(by_name))
    out[which(other)[!is.na(at)]] <- by_name[at[!is.na(at)]]
  }
  unique(unlist(out, use.names = FALSE))
}

# The names in a run of words: at each word the longest stretch (of at most
# four words: `GENE S123 (ACC +1)`) that is one of `known`, else the word
# itself, split further at slashes when it is not known either.
.names_in_words <- function(words, known) {
  out <- list()
  i <- 1L
  while (i <= length(words)) {
    n <- min(4L, length(words) - i + 1L)
    while (n > 1L && !paste(words[i:(i + n - 1L)], collapse = " ") %in% known) {
      n <- n - 1L
    }
    name <- paste(words[i:(i + n - 1L)], collapse = " ")
    out[[length(out) + 1L]] <- if (name %in% known) name else parse_gene_text(name)
    i <- i + n
  }
  unlist(out, use.names = FALSE)
}

# Every stretch of one to four words of `words`.
.word_runs <- function(words) {
  n <- length(words)
  unlist(lapply(seq_len(min(4L, n)), function(k) {
    vapply(seq_len(n - k + 1L), function(i) paste(words[i:(i + k - 1L)], collapse = " "), character(1))
  }))
}

#' resolve_feature_text
#' Feature ids for a pasted list of names, separated by commas, tabs, line
#' breaks, spaces or slashes. Labels hold spaces and slashes themselves
#' (`MAPK3 Y204`, `MAPK3 T202/Y204`, `glnA (A0QND6)`): Words that together are
#' a name the features go by are taken together, so a list of labels resolves
#' whatever separates them.
#' @param text Character scalar, a text box's value.
#' @param labels A label table, or `NULL`.
#' @return Character vector of feature ids; names nothing is known by as
#'   entered.
#' @noRd
resolve_feature_text <- function(text, labels = NULL) {
  if (is.null(text) || !length(text) || is.na(text) || !nzchar(text)) {
    return(character(0))
  }
  if (is.null(labels)) {
    return(unique(parse_gene_text(text)))
  }
  chunks <- strsplit(text, "[,\n\r\t]+")[[1]]
  words <- lapply(strsplit(trimws(chunks), " +"), function(w) w[nzchar(w)])
  runs <- unique(unlist(lapply(words, .word_runs)))
  known <- runs[tolower(runs) %in% tolower(feature_names(labels))]
  resolve_features(unlist(lapply(words, .names_in_words, known = known)), labels)
}
