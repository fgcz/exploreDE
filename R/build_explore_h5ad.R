# =============================================================================
#  build_explore_h5ad()  —  source-agnostic "bring your own data" constructor
#
#  Assembles a canonical exploreDE/1.0 .h5ad from a user's possibly-disparate
#  pieces, per the finalised contract (plans/jambon/byo_data_import_plan.md §0c;
#  memory project_exploreDE_byo_constructor_spec):
#
#    Required : >=1 count matrix (any kind; raw NOT privileged) + colData + omics
#    Optional : rowData, DE (>=1 contrast), pathway statistics
#    Pathways : (A) per-feature annotation -> rowData (tile/heatmap);
#               (B) statistics -> contrast-bound objects (ORA/GSEA tabs)
#    Identity : ONE feature_id, identical + same order across counts & rowData;
#               DE a subset within them; colData rows == counts columns.
#    Routes in: a DESeqDataSet is the PREFERRED starting point but never a
#               dependency; it and loose pieces COMPOSE.
#    Validation: lenient/permissive first (warn-and-degrade), tighten later.
#
#  .assemble_parts() is the pure generic core the Phase B upload wizard reuses.
# =============================================================================

# ---- small helpers ----------------------------------------------------------

# User-facing omics label -> canonical uns$omics_type.
.omics_type_of <- function(omics) {
  switch(
    tolower(omics),
    rnaseq = "rnaseq_bulk",
    rna = "rnaseq_bulk",
    rnaseq_bulk = "rnaseq_bulk",
    proteomics = "proteomics",
    metabolomics = "metabolomics",
    crispr = "crispr_countqc",
    crispr_countqc = "crispr_countqc",
    stop("build_explore_h5ad: unknown omics '", omics, "' (expected rnaseq / proteomics / metabolomics / crispr)")
  )
}

# Canonicalise a user's count-matrix name to a known layer key. Proteomics
# intensity layers keep their own canonical names (intensities/intensities_raw)
# so the reader can expose them as intensities rather than RNA-seq "counts".
# Unknown names pass through unchanged (map is a NAMED VECTOR, so `[[` on an
# absent key errors — look up by membership, never `map[[key]]` blind).
# For proteomics and metabolomics, raw-count names mean the raw intensities (spec
# section 4: `intensities` MUST, `intensities_raw` SHOULD; there is no `counts` layer).
.canon_count_name <- function(nm, omics_type) {
  key <- gsub("[^a-z0-9]+", "", tolower(nm))
  if (omics_type %in% c("proteomics", "metabolomics") && key %in% c("counts", "count", "raw", "rawcounts")) {
    return("intensities_raw")
  }
  map <- c(
    counts = "counts",
    count = "counts",
    raw = "counts",
    rawcounts = "counts",
    normalised = "normalised",
    normalized = "normalised",
    norm = "normalised",
    signal = "normalised",
    xnorm = "normalised",
    log2 = "log2",
    logcounts = "log2",
    log2counts = "log2",
    lognorm = "log2",
    normalisedlog2 = "log2",
    normalizedlog2 = "log2",
    vst = "vst",
    tpm = "tpm",
    fpkm = "fpkm",
    rpkm = "fpkm",
    intensities = "intensities",
    intensity = "intensities",
    transformeddata = "intensities",
    transformed = "intensities",
    intensitiesraw = "intensities_raw",
    rawintensities = "intensities_raw",
    rawdata = "intensities_raw"
  )
  if (key %in% names(map)) map[[key]] else nm
}

# The rowData column recognised as dictionary `concept` (gene_name, protein_Id,
# go_bp, ...; see inst/dictionaries/column_patterns.json), or NULL.
.rd_col <- function(rd, concept) {
  if (is.null(rd)) {
    return(NULL)
  }
  eds_match_col(colnames(rd), eds_rowdata_column_patterns[[concept]])
}

# as.data.frame() IGNORES check.names for an S4 DataFrame (colData/rowData), so
# "Condition [Factor]" gets mangled to "Condition..Factor.". Convert, then
# restore the true colnames from the source object. Safe for plain data.frames.
.as_df_keep_names <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  df <- as.data.frame(x, optional = TRUE, stringsAsFactors = FALSE)
  cn <- colnames(x)
  if (!is.null(cn) && ncol(df) == length(cn)) {
    colnames(df) <- cn
  }
  df
}

# Does `x` contain a real clusterProfiler S4 object anywhere (itself, or
# nested inside lists at any depth)? Decides whether a pathway entry also gets
# an uns$enrichment_support block (what the reader needs to rebuild the
# objects), or is data.frames all the way down.
.contains_native_cp <- function(x) {
  if (inherits(x, c("enrichResult", "gseaResult"))) {
    return(TRUE)
  }
  if (is.data.frame(x)) {
    return(FALSE)
  }
  if (is.list(x) && length(x)) {
    return(any(vapply(x, .contains_native_cp, logical(1))))
  }
  FALSE
}

# The overridable DE columns: log2 fold change, p-value, FDR. Anything a caller
# doesn't name here is resolved by the column dictionary. The optional extra
# `score` column (e.g. SaintScore) is dictionary-only, never overridden.
.DE_COLUMN_TARGETS <- c("effect_log2fc", "score_pvalue", "score_fdr")
.DE_MAPPING_KEYS <- .DE_COLUMN_TARGETS
.ROWDATA_MAPPING_KEYS <- c("id_col", "symbol_col")

# Warn (once per unknown key) about override keys we don't act on, so a typo
# or a retired key (e.g. `score`, `description_col`, `score_kind`, `fdr_kind`)
# is never silently ignored.
.check_mapping_keys <- function(mapping, allowed, arg) {
  bad <- setdiff(names(mapping), allowed)
  if (length(bad)) {
    warning(
      sprintf(
        "build_explore_h5ad: ignoring unknown %s key(s): %s (allowed: %s)",
        arg,
        paste(bad, collapse = ", "),
        paste(allowed, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

# Copy explicit-mapping columns to canonical names, then fill the rest from the
# column dictionary. attr(, "de_sources") records which source column
# fed each canonical name, explicit or detected.
.canon_de_columns <- function(df, mapping = NULL) {
  df <- as.data.frame(df, optional = TRUE, stringsAsFactors = FALSE)
  sources <- character()
  if (!is.null(mapping)) {
    for (canon in intersect(names(mapping), .DE_COLUMN_TARGETS)) {
      src <- mapping[[canon]]
      if (!is.null(src) && src %in% colnames(df)) {
        df[[canon]] <- df[[src]]
        sources[[canon]] <- src
      }
    }
  }
  attr(df, "de_sources") <- sources
  eds_standardise_de_columns(df) # only adds a canon col if absent -> mapping wins
}

# Turn a DE column map into the declared uns$exploreDE$mapping$de entry: WHICH
# source column fed each overridden target (effect_log2fc_col/score_pvalue_col/
# score_fdr_col). This is the dictionary itself, kept in the file so a reader (human or code) never has to
# re-guess "log2fc vs log2 ratio vs log2FoldChange" for THIS dataset — see
# plans/jambon/anndata_manifest_design.md. NULL entries drop.
.de_semantics <- function(mapping) {
  if (is.null(mapping)) {
    return(list())
  }
  keep <- list()
  for (canon in .DE_COLUMN_TARGETS) {
    src <- mapping[[canon]]
    if (!is.null(src)) keep[[paste0(canon, "_col")]] <- src
  }
  keep
}

# Explicit rowdata_columns override wins (if the named column actually exists
# in rd); else the column dictionary's `concept`. Same resolution order as DE
# columns: explicit mapping > dictionary.
.rowdata_col <- function(rd, explicit, concept) {
  if (!is.null(explicit) && !is.null(rd) && explicit %in% colnames(rd)) {
    return(explicit)
  }
  .rd_col(rd, concept)
}

# ---- feature_level: detection-with-override --------------------------------
# One knob spanning omics: rnaseq {gene,isoform}, proteomics
# {protein,peptide,phospho}, metabolomics {feature}, crispr {sgrna}. Detection mirrors
# ExploreDatasetSE_Proteomics (site -> phospho, peptide_Id -> peptide) and the
# RNA-seq isoform rule (one transcript_id per row). Explicit `override` always wins.

.FEATURE_LEVELS <- list(
  rnaseq_bulk = c("gene", "isoform"),
  proteomics = c("protein", "peptide", "phospho"),
  metabolomics = "feature",
  crispr_countqc = "sgrna"
)

.resolve_feature_level <- function(omics_type, rowdata, override = NULL) {
  choices <- .FEATURE_LEVELS[[omics_type]] %||% "gene"
  if (!is.null(override)) {
    if (!override %in% choices) {
      stop(sprintf(
        "feature_level '%s' invalid for omics '%s' (expected: %s)",
        override,
        omics_type,
        paste(choices, collapse = ", ")
      ))
    }
    return(override)
  }
  rd <- as.data.frame(rowdata %||% data.frame())
  if (omics_type == "proteomics") {
    if (!is.null(.rd_col(rd, "site"))) {
      return("phospho")
    }
    if (!is.null(.rd_col(rd, "peptide_Id"))) {
      return("peptide")
    }
    return("protein")
  }
  # Isoform only when each row IS one transcript. Gene-level tables often carry
  # a transcript_id column listing the gene's transcripts ("ENST...; ENST..."),
  # which must not flip the level.
  tcol <- if (omics_type == "rnaseq_bulk") .rd_col(rd, "transcript_id")
  if (!is.null(tcol) && !any(grepl("[;,]", rd[[tcol]]))) {
    return("isoform")
  }
  choices[[1]]
}

# Build the canonical feature_id for a resolved level. base_ids = the join key
# (count-matrix rownames); gid/sym = id/symbol; rd = rowData (may be NULL);
# id_col = the resolved (explicit-override-or-detected) protein/feature id
# column for the protein/peptide/phospho levels — an explicit rowdata_columns
# override wins here too, same resolution order as everywhere else.
.build_fid_for_level <- function(level, base_ids, gid, sym, rd, id_col = NULL) {
  scu <- requireNamespace("scuttle", quietly = TRUE)
  # A source id column can carry NA / empty entries (e.g. SAINT's protein_Id has
  # gaps where the clean rowname does not) — coalesce those to the join key so we
  # never build an NA feature_id (which would blow up data.frame(row.names = .)).
  coalesce_ids <- function(ids) {
    ids <- as.character(ids)
    bad <- is.na(ids) | !nzchar(ids)
    if (any(bad)) {
      ids[bad] <- base_ids[bad]
    }
    ids
  }
  prot_plus <- function(sub_concept) {
    # protein_Id, with the site or peptide
    pcol <- id_col %||% .rd_col(rd, "protein_Id")
    if (is.null(pcol)) {
      return(make.unique(base_ids))
    }
    pid <- coalesce_ids(rd[[pcol]])
    scol <- .rd_col(rd, sub_concept)
    if (is.null(scol)) {
      return(make.unique(pid))
    }
    make.unique(paste(pid, gsub("~", "_", as.character(rd[[scol]])), sep = "_"))
  }
  fid <- switch(
    level,
    gene = if (scu) scuttle::uniquifyFeatureNames(gid, sym) else make.unique(as.character(sym)),
    isoform = {
      tcol <- .rd_col(rd, "transcript_id")
      tid <- if (!is.null(tcol)) as.character(rd[[tcol]]) else base_ids
      if (scu) scuttle::uniquifyFeatureNames(tid, sym) else make.unique(as.character(tid))
    },
    protein = {
      pcol <- id_col %||% .rd_col(rd, "protein_Id")
      make.unique(coalesce_ids(if (!is.null(pcol)) rd[[pcol]] else base_ids))
    },
    peptide = prot_plus("peptide_Id"),
    phospho = prot_plus("site"),
    sgrna = make.unique(base_ids),
    make.unique(as.character(gid))
  )
  # Final safety net: any residual NA / empty id -> its join key, re-uniquified.
  fid <- as.character(fid)
  bad <- is.na(fid) | !nzchar(fid)
  if (any(bad)) {
    fid[bad] <- base_ids[bad]
  }
  fid <- make.unique(fid)
  fid[grep("^_", fid)] <- gsub("_", "", fid[grep("^_", fid)])
  as.character(fid)
}

# Canonical uns$hierarchy for a level.
.hierarchy_for_level <- function(level) {
  switch(
    level,
    isoform = list(levels = c("gene", "transcript"), unit = "transcript"),
    phospho = list(levels = c("protein", "site"), unit = "site"),
    peptide = list(levels = c("protein", "peptide"), unit = "peptide"),
    protein = list(levels = "protein", unit = "protein"),
    sgrna = list(levels = "sgrna", unit = "sgrna"),
    feature = list(levels = "feature", unit = "feature"),
    list(levels = "gene", unit = "gene")
  )
}

# ---- generic assembler (pure) ----------------------------------------------

# counts   : named list of feature x sample matrices (>=1). A single matrix is
#            wrapped as list(counts = .).
# coldata  : data.frame of sample metadata (rows aligned to count columns).
# omics    : "rnaseq" | "proteomics" | "metabolomics" | "crispr".
# rowdata  : optional per-feature annotation (rows aligned to count features);
#            pathway-annotation columns (GO/KEGG) land in var.
# de       : optional named list keyed by contrast of DE tables.
# de_columns : optional explicit column mapping (global, or per-contrast list).
# pathways : optional named list keyed by contrast; each a named list of
#            clusterProfiler objects and/or data.frames.
# factors  : optional colData columns that are experimental factors (else all
#            character/factor-typed columns).
# enrichment_padj_max is one number, or a list keyed by pathway method name
# (ora / gsea); a method missing from the list falls back to the largest value.
.padj_max_for <- function(padj_max, method) {
  if (!is.list(padj_max)) {
    return(padj_max)
  }
  padj_max[[method]] %||% max(unlist(padj_max))
}

# -- counts: normalise to a named list keyed by canonical layer names -------
# Also returns the feature ids (from the primary matrix, made unique) and the
# sample ids every other part is aligned to.
.assemble_counts <- function(counts, coldata, omics_type) {
  if (is.matrix(counts) || inherits(counts, "Matrix")) {
    # A single proteomics or metabolomics matrix is the analysis-ready one (spec section 4).
    counts <- stats::setNames(
      list(counts),
      if (omics_type %in% c("proteomics", "metabolomics")) "intensities" else "counts"
    )
  }
  if (!length(counts)) {
    stop("build_explore_h5ad: at least one count matrix is required")
  }
  canon <- vapply(names(counts) %||% "counts", .canon_count_name, character(1), omics_type = omics_type)
  if (anyDuplicated(canon)) {
    dup <- unique(canon[duplicated(canon)])
    stop(sprintf(
      "build_explore_h5ad: count matrices %s all map to the layer name(s) %s; pass one matrix per layer",
      paste0("'", names(counts)[canon %in% dup], "'", collapse = ", "),
      paste0("'", dup, "'", collapse = ", ")
    ))
  }
  names(counts) <- canon
  counts <- lapply(counts, as.matrix)

  primary <- counts[["counts"]] %||% counts[["intensities"]] %||% counts[[1]]
  base_ids <- rownames(primary) %||% as.character(seq_len(nrow(primary)))
  sample_ids <- colnames(primary) %||% rownames(as.data.frame(coldata))
  if (anyDuplicated(base_ids)) {
    warning("duplicate feature ids in counts \u2014 made unique")
    base_ids <- make.unique(base_ids)
  }
  list(counts = counts, base_ids = base_ids, sample_ids = sample_ids)
}

# Metabolomics names its features in a plain column such as Compound Discoverer's `Name`.
.metabolite_name_col <- function(rd, omics_type) {
  if (omics_type == "metabolomics") .rd_col(rd, "metabolite_name")
}

# -- feature_id (the join key): symbol/id from args or rowData --------------
# Returns the rowData aligned to the counts, the id/symbol columns found in it,
# the resolved ids/symbols, the feature level and the level-aware feature_id.
.assemble_feature_ids <- function(
  base_ids,
  rowdata,
  rowdata_columns,
  omics_type,
  feature_level,
  feature_id
) {
  rd <- .as_df_keep_names(rowdata)
  if (!is.null(rd)) {
    if (nrow(rd) != length(base_ids)) {
      warning("rowData rows != feature count \u2014 aligning by rowname where possible")
    }
    rn <- rownames(rd)
    if (!is.null(rn) && all(base_ids %in% rn)) rd <- rd[base_ids, , drop = FALSE]
  }
  .check_mapping_keys(rowdata_columns, .ROWDATA_MAPPING_KEYS, "rowdata_columns")
  sym_col <- .rowdata_col(rd, rowdata_columns$symbol_col, "gene_name") %||%
    .metabolite_name_col(rd, omics_type)
  id_col <- .rowdata_col(rd, rowdata_columns$id_col, "gene_id")
  # An EXPLICIT id_col override (not merely auto-detected via the gene-id-like
  # patterns above) also drives protein/peptide/phospho feature-id construction
  # below — e.g. a foreign proteomics producer's "UniProt_Accession" column
  # standing in for the built-in "protein_Id" detection.
  explicit_id_col <- if (!is.null(rd) && !is.null(rowdata_columns$id_col) && rowdata_columns$id_col %in% colnames(rd)) {
    rowdata_columns$id_col
  }

  gid <- feature_id %||% (if (!is.null(id_col)) as.character(rd[[id_col]]) else base_ids)
  sym <- if (!is.null(sym_col)) as.character(rd[[sym_col]]) else gid

  # feature_level: detection-with-override, then level-aware feature_id.
  level <- .resolve_feature_level(omics_type, rd, feature_level)
  fid <- .build_fid_for_level(level, base_ids, gid, sym, rd, id_col = explicit_id_col)
  list(rd = rd, sym_col = sym_col, id_col = id_col, gid = gid, sym = sym, level = level, fid = fid)
}

# Default experimental factors when the caller names none.
.default_factors <- function(obs) {
  is_cat <- vapply(obs, function(x) is.character(x) || is.factor(x), logical(1))
  # Keep only INFORMATIVE categoricals as experimental factors. Exclude:
  #  * identifier-like columns (one distinct value per sample: sample names,
  #    raw-file paths, channels) — labels, not factors; and
  #  * constant columns (a single distinct value, e.g. proteomics
  #    isotope.label = "light") — no contrast, and would otherwise surface as
  #    a spurious grouping/batch factor.
  # Mirrors the proteomics Name/raw.file exclusion without hardcoding names.
  # Fall back to all categoricals only if this leaves none (degenerate case).
  n <- nrow(obs)
  nuniq <- vapply(obs, function(x) length(unique(as.character(x))), integer(1))
  informative <- nuniq > 1L & nuniq < n
  factors <- colnames(obs)[is_cat & informative]
  if (!length(factors)) {
    factors <- colnames(obs)[is_cat]
  }
  factors
}

# A factor column as a factor whose levels are in design order.
# Level ORDER is not cosmetic: it drives boxplot x-axis order, legend
# order and group colours. A bare factor(as.character(x)) sorts levels
# alphabetically, which turns a "0h, 6h, 24h" time course into
# "0h, 24h, 6h" without erroring — the plot just quietly misrepresents
# the design.
.factor_in_design_order <- function(x) {
  v <- as.character(x)
  if (is.factor(x)) {
    # An explicit level order is the user's stated design; keep it, but
    # drop levels no sample uses so empty groups don't appear.
    factor(v, levels = intersect(levels(x), unique(v)))
  } else {
    # Derived from plain character: mixedsort, not sort, so "0h/6h/24h"
    # and "S1/S2/S10" come out the way a human means them. Matches
    # ExploreDatasetSE_Proteomics's samples(), so the h5ad and SE
    # backends agree on level order rather than diverging.
    factor(v, levels = unique(gtools::mixedsort(v)))
  }
}

# -- obs (samples) : factors get "factor_" prefix; others carried plain -----
.assemble_obs <- function(coldata, sample_ids, factors, organism) {
  obs <- .as_df_keep_names(coldata)
  if (!is.null(rownames(obs)) && all(sample_ids %in% rownames(obs))) {
    obs <- obs[sample_ids, , drop = FALSE]
  }
  if (is.null(factors)) {
    factors <- .default_factors(obs)
  }
  new_names <- colnames(obs)
  for (i in seq_along(new_names)) {
    # Strip a trailing SUSHI tag (" [Factor]", " [Characteristic]",
    # " [File,Link]", ...) and sanitise, keeping the case, as the SUSHI
    # SummarizedExperiment route shows them: "Condition [Factor]" ->
    # factor_Condition, "Read Count" -> Read_Count.
    clean <- gsub("[^A-Za-z0-9]+", "_", sub("[ _]*\\[[^]]*\\]$", "", colnames(obs)[i]))
    if (colnames(obs)[i] %in% factors) {
      new_names[i] <- paste0("factor_", clean)
      obs[[i]] <- .factor_in_design_order(obs[[i]])
    } else {
      new_names[i] <- clean
    }
  }
  colnames(obs) <- make.unique(new_names, sep = "_")
  rownames(obs) <- sample_ids
  obs$sample_label <- sample_ids
  if (!is.na(organism)) {
    obs$organism <- organism
  }
  obs
}

# -- var (features) : ids/symbols + pathway ANNOTATION columns from rowData --
.assemble_var <- function(fid, gid, sym, rd, sym_col, id_col) {
  var <- data.frame(row.names = fid, label_gene_id = gid, label_gene_symbol = sym, stringsAsFactors = FALSE)
  if (is.null(rd)) {
    return(var)
  }
  desc_col <- .rd_col(rd, "description")
  if (!is.null(desc_col)) {
    var$description <- sub(" \\[.*", "", as.character(rd[[desc_col]]))
  }
  # Pathway annotation -> canonical label_go_* (reader renames to "GO BP" etc.)
  go_cols <- character()
  for (which in c("bp", "mf", "cc")) {
    col <- .rd_col(rd, paste0("go_", which))
    if (!is.null(col)) {
      var[[paste0("label_go_", which)]] <- rd[[col]]
      go_cols <- c(go_cols, col)
    }
  }
  # Carry any remaining rowData columns through as label_* (annotation). The
  # GO columns are stored once, above: Carried again, the reader's renaming
  # gave two "GO BP" columns.
  used <- unique(c(sym_col, id_col, desc_col, go_cols))
  for (col in setdiff(colnames(rd), used)) {
    dest <- if (grepl("^GO ", col) || grepl("^label_", col)) {
      col
    } else {
      paste0("label_", gsub("[^A-Za-z0-9]+", "_", tolower(col)))
    }
    if (!dest %in% colnames(var)) var[[dest]] <- rd[[col]]
  }
  var
}

# -- layers : samples x features, canonical names, logical -> integer -------
.assemble_layers <- function(counts, base_ids, sample_ids, fid) {
  flip <- function(m) {
    m <- as.matrix(m)
    ids <- rownames(m) %||% base_ids
    # Same uniquification as .assemble_counts() applied to base_ids, so a
    # duplicated feature id matches its made-unique name instead of NA.
    if (anyDuplicated(ids)) {
      ids <- make.unique(ids)
    }
    keep <- match(base_ids, ids) # align every matrix to primary
    m <- m[keep, , drop = FALSE]
    # Align samples by name as well; a matrix without column names must
    # already be in sample order.
    if (!is.null(colnames(m))) {
      if (!setequal(colnames(m), sample_ids)) {
        stop(sprintf(
          "build_explore_h5ad: every count matrix needs the same samples; missing: %s; extra: %s",
          paste(setdiff(sample_ids, colnames(m)), collapse = ", "),
          paste(setdiff(colnames(m), sample_ids), collapse = ", ")
        ))
      }
      m <- m[, match(sample_ids, colnames(m)), drop = FALSE]
    } else if (ncol(m) != length(sample_ids)) {
      stop(
        "build_explore_h5ad: a count matrix without column names has ",
        ncol(m),
        " columns, not ",
        length(sample_ids)
      )
    }
    x <- t(m)
    dimnames(x) <- list(sample_ids, fid)
    if (is.logical(x)) {
      storage.mode(x) <- "integer"
    }
    x
  }
  layers <- lapply(counts, flip)
  # derive log2 if we have normalised but not log2
  if ("normalised" %in% names(layers) && !"log2" %in% names(layers)) {
    layers$log2 <- log2(layers$normalised + 10)
  }
  layers
}

# TRUE when de_columns holds one mapping per contrast (named by contrast)
# rather than one mapping shared by all; checks the mapping keys either way.
.de_columns_per_contrast <- function(de_columns, de) {
  per_contrast_map <- !is.null(de_columns) &&
    length(intersect(names(de_columns), names(de))) > 0
  if (per_contrast_map) {
    for (cn in intersect(names(de_columns), names(de))) {
      .check_mapping_keys(de_columns[[cn]], .DE_MAPPING_KEYS, sprintf("de_columns[['%s']]", cn))
    }
  } else {
    .check_mapping_keys(de_columns, .DE_MAPPING_KEYS, "de_columns")
  }
  per_contrast_map
}

# One contrast's DE table with canonical stat columns over the full
# feature_id space (NA for features the table does not list). Returns the
# table and the source column of the optional extra score, if any.
#
# The optional extra score (e.g. SaintScore) is found by the dictionary
# only; remember which column it came from, as that is its display label.
#
# effect_log2fc (magnitude) and score_fdr (the primary significance axis,
# §6 of the design doc) are the two columns the app actually depends on.
# score_pvalue is legitimately optional (SAINTexpress has none) and
# degrades gracefully via has_pvalue() -- never warn on that alone. If
# NEITHER the mapping NOR the pattern dictionary resolved one of the two
# required columns, this contrast would otherwise go all-NA with no
# signal anywhere that anything was wrong.
#
# used_in_test: whether each feature entered the test (e.g. SUSHI's
# usedInTest), when the DE table says so; found by the dictionary only.
# Features the table doesn't list were not tested. Without it, the reader
# counts a feature as tested when its p-value (or FDR) isn't NA.
.assemble_de_table <- function(cn, de_table, mapping, fid, id2fid) {
  orig_cols <- colnames(de_table)
  d <- .canon_de_columns(de_table, mapping)
  srcs <- attr(d, "de_sources")
  missing_stats <- setdiff(c("effect_log2fc", "score_fdr"), colnames(d))
  if (length(missing_stats)) {
    warning(sprintf(
      paste0(
        "DE '%s': could not resolve %s from columns (%s) \u2014 values will be NA. Pass de_columns= for this file, ",
        "or add a pattern to inst/dictionaries/column_patterns.json if this naming will recur."
      ),
      cn,
      paste(missing_stats, collapse = " and "),
      paste(orig_cols, collapse = ", ")
    ))
  }
  can <- data.frame(
    effect_log2fc = rep(NA_real_, length(fid)),
    score_pvalue = rep(NA_real_, length(fid)),
    score_fdr = rep(NA_real_, length(fid)),
    row.names = fid
  )
  tgt <- id2fid[rownames(d)] # DE feature ids -> canonical fid
  ok <- !is.na(tgt)
  if (any(!ok)) {
    warning(sprintf("DE '%s': %d feature(s) not in counts/rowData \u2014 dropped", cn, sum(!ok)))
  }
  pos <- match(tgt[ok], fid)
  # `abundance`: The test group's mean abundance (SAINTexpress avgAbd), for
  # the Multi DE dot plot (spec section 5).
  stat_cols <- c(
    "effect_log2fc",
    "score_pvalue",
    "score_fdr",
    intersect(c("score", "abundance"), colnames(d))
  )
  for (col in stat_cols) {
    if (!col %in% colnames(can)) {
      can[[col]] <- rep(NA_real_, length(fid))
    }
    if (col %in% colnames(d)) can[[col]][pos] <- eds_as_numeric(d[[col]])[ok]
  }
  if ("used_in_test" %in% colnames(d)) {
    can$used_in_test <- rep(FALSE, length(fid))
    can$used_in_test[pos] <- eds_as_flag(d$used_in_test)[ok]
  }
  # prolfqua lm_impute: Which estimates the detection limit made ("observed" /
  # "lod_imputed"); the app marks those features (spec section 5).
  if ("estimate_type" %in% colnames(d)) {
    can$estimate_type <- rep(NA_character_, length(fid))
    can$estimate_type[pos] <- as.character(d$estimate_type)[ok]
  }
  list(table = can, score_src = if ("score" %in% names(srcs)) srcs[["score"]])
}

# The detection limit of each contrast with imputed estimates (prolfqua
# lm_impute) that was not supplied in `contrasts`: Computed with prolfqua 1.8's
# rule on the intensities layer over the contrast's factor, and stored in
# uns$de[<slot>]$detection_limit with its source, so the app need not compute
# it (spec section 7.3).
.assemble_detection_limits <- function(uns_de, varm, layers, obs) {
  m <- layers[["intensities"]]
  if (is.null(m)) {
    return(uns_de)
  }
  lod_of <- .lod_by_factor(m, obs)
  for (slot in names(uns_de)) {
    tab <- varm[[paste0("de_", slot)]]
    if (!is.null(uns_de[[slot]]$detection_limit) || is.null(tab) || !any(de_is_imputed(tab))) {
      next
    }
    lod <- lod_of(uns_de[[slot]]$factor_used)
    if (!is.na(lod)) {
      uns_de[[slot]]$detection_limit <- lod
      uns_de[[slot]]$detection_limit_source <- LOD_SOURCE_COMPUTED
    }
  }
  uns_de
}

# The LOD over one obs factor, computed once per factor; NA for a factor obs
# does not have. `m` is the samples x features intensities layer.
.lod_by_factor <- function(m, obs) {
  done <- new.env(parent = emptyenv())
  idx <- if (is.null(rownames(m))) seq_len(nrow(obs)) else match(rownames(m), rownames(obs))
  function(fac) {
    if (is.null(fac) || !fac %in% colnames(obs)) {
      return(NA_real_)
    }
    if (!exists(fac, envir = done, inherits = FALSE)) {
      assign(fac, detection_limit_lod(t(m), obs[[fac]][idx]), envir = done)
    }
    get(fac, envir = done, inherits = FALSE)
  }
}

# -- DE : per contrast, canonicalise columns, index to full fid space -------
# Beyond the three canonical stat columns, a contrast may carry an OPTIONAL
# extra `score` (a second thresholdable/displayable significance axis, e.g.
# SAINTexpress's SaintScore) — see .assemble_de_mapping(). It is
# display-only this milestone (like nrPeptides), so it rides in varm but is
# never wired into the FDR threshold path.
# The factor whose values hold both groups of a contrast named
# "<test>_vs_<reference>" (or SUSHI's "<test>--over--<reference>"). Spec section
# 7.3: test_group and reference_group MUST be levels of that factor, so a name
# that does not split into two of its levels is an error, not a guess.
.contrast_factor <- function(cn, grp, obs, factor_prefixed) {
  if (length(grp) == 2L) {
    for (f in factor_prefixed) {
      if (all(grp %in% as.character(obs[[f]]))) {
        return(f)
      }
    }
  }
  levels_txt <- vapply(
    factor_prefixed,
    function(f) sprintf("%s: %s", sub("^factor_", "", f), paste(unique(as.character(obs[[f]])), collapse = ", ")),
    character(1)
  )
  stop(sprintf(
    "build_explore_h5ad: name contrast '%s' as '<test>_vs_<reference>', both groups levels of one factor (%s)",
    cn,
    if (length(levels_txt)) paste(levels_txt, collapse = "; ") else "no factors in coldata"
  ))
}

# The levels of one obs factor, for messages.
.factor_levels_txt <- function(obs, f) {
  paste(unique(as.character(obs[[f]])), collapse = ", ")
}

# The obs factor of a `contrasts` entry: The one it names, else the one whose
# levels hold all its groups.
.contrast_entry_factor <- function(cn, e, groups, obs, factor_prefixed) {
  if (is.null(e$factor)) {
    for (f in factor_prefixed) {
      if (all(groups %in% as.character(obs[[f]]))) {
        return(f)
      }
    }
    stop(sprintf(
      "build_explore_h5ad: contrasts$%s: no factor in coldata has all of %s as levels",
      cn,
      paste0("'", groups, "'", collapse = ", ")
    ))
  }
  f <- paste0("factor_", sub("^factor_", "", e$factor))
  if (!is.character(e$factor) || length(e$factor) != 1L || !f %in% factor_prefixed) {
    stop(sprintf(
      "build_explore_h5ad: contrasts$%s: no factor '%s' in coldata (factors: %s)",
      cn,
      paste(e$factor, collapse = ", "),
      paste(sub("^factor_", "", factor_prefixed), collapse = ", ")
    ))
  }
  bad <- setdiff(groups, as.character(obs[[f]]))
  if (length(bad)) {
    stop(sprintf(
      "build_explore_h5ad: contrasts$%s: '%s' is not a level of factor '%s' (levels: %s)",
      cn,
      bad[[1]],
      sub("^factor_", "", f),
      .factor_levels_txt(obs, f)
    ))
  }
  f
}

# The thresholds of a `contrasts` entry: NULL, or list(fdr =, log2fc =) with
# either left out.
.contrast_entry_thresholds <- function(cn, th) {
  if (is.null(th)) {
    return(NULL)
  }
  one_number <- function(v) is.numeric(v) && length(v) == 1L && !is.na(v) && v >= 0
  nm <- names(th) %||% rep("", length(th))
  ok <- is.list(th) && length(th) && all(nm %in% c("fdr", "log2fc"))
  if (!isTRUE(ok) || !all(vapply(th, one_number, logical(1)))) {
    stop(sprintf(
      "build_explore_h5ad: contrasts$%s$thresholds must be list(fdr = <number>, log2fc = <number>), either optional",
      cn
    ))
  }
  lapply(th, as.numeric)
}

# The detection limit of a `contrasts` entry: NULL, or one finite number.
.contrast_entry_lod <- function(cn, lod) {
  if (is.null(lod)) {
    return(NULL)
  }
  if (!is.numeric(lod) || length(lod) != 1L || !is.finite(lod)) {
    stop(sprintf(
      "build_explore_h5ad: contrasts$%s$detection_limit must be one finite number, on the scale of the intensities",
      cn
    ))
  }
  as.numeric(lod)
}

# Checks the `contrasts` argument against `de` and the factors, and returns
# each entry as list(factor_used, test, reference, model, thresholds,
# detection_limit).
# nolint start: cyclocomp_linter. One check per field, each with its message.
.check_contrasts <- function(contrasts, de, obs, factor_prefixed) {
  if (is.null(contrasts)) {
    return(list())
  }
  if (!is.list(contrasts) || is.null(names(contrasts)) || any(!nzchar(names(contrasts)))) {
    stop("build_explore_h5ad: `contrasts` must be a list named by the contrasts of `de`")
  }
  if (anyDuplicated(names(contrasts))) {
    stop("build_explore_h5ad: `contrasts` names a contrast twice")
  }
  unknown <- setdiff(names(contrasts), names(de))
  if (length(unknown)) {
    stop(sprintf("build_explore_h5ad: contrasts: no DE table named '%s' in `de`", unknown[[1]]))
  }
  out <- list()
  for (cn in names(contrasts)) {
    e <- contrasts[[cn]]
    bad_keys <- setdiff(names(e), c("factor", "test", "reference", "model", "thresholds", "detection_limit"))
    if (!is.list(e) || length(bad_keys)) {
      stop(sprintf(
        "build_explore_h5ad: contrasts$%s must be list(factor, test, reference, model, thresholds, detection_limit)%s",
        cn,
        if (length(bad_keys)) sprintf("; unknown: %s", paste(bad_keys, collapse = ", ")) else ""
      ))
    }
    if (!is.character(e$test) || length(e$test) != 1L || is.na(e$test) || !nzchar(e$test)) {
      stop(sprintf("build_explore_h5ad: contrasts$%s$test must be one group", cn))
    }
    if (!is.character(e$reference) || !length(e$reference) || anyNA(e$reference) || any(!nzchar(e$reference))) {
      stop(sprintf("build_explore_h5ad: contrasts$%s$reference must be one group, or several pooled controls", cn))
    }
    ref <- unique(e$reference)
    if (e$test %in% ref) {
      stop(sprintf("build_explore_h5ad: contrasts$%s: '%s' is both test and reference", cn, e$test))
    }
    if (!is.null(e$model) && (!is.character(e$model) || length(e$model) != 1L || is.na(e$model) || !nzchar(e$model))) {
      stop(sprintf("build_explore_h5ad: contrasts$%s$model must be one name, e.g. \"limma\"", cn))
    }
    out[[cn]] <- list(
      factor_used = .contrast_entry_factor(cn, e, c(e$test, ref), obs, factor_prefixed),
      test = e$test,
      reference = ref,
      model = e$model,
      thresholds = .contrast_entry_thresholds(cn, e$thresholds),
      detection_limit = .contrast_entry_lod(cn, e$detection_limit)
    )
  }
  out
}
# nolint end

# The uns$de entry of one contrast. Stated in `contrasts` (`spec`): Its groups,
# factor, model, and thresholds as given, the name free text. Otherwise split
# from the name, as "<test>_vs_<reference>" or "<test>--over--<reference>".
.contrast_uns_meta <- function(cn, spec, model, obs, factor_prefixed) {
  if (!is.null(spec)) {
    meta <- list(factor_used = spec$factor_used, test_group = spec$test)
    # Several references are SAINT's pooled controls: No single reference_group
    # (spec section 7.3), the levels in reference_groups.
    if (length(spec$reference) == 1L) {
      meta$reference_group <- spec$reference
    } else {
      meta$reference_groups <- spec$reference
    }
    meta$contrast_formula <- cn
    model <- spec$model %||% model
  } else {
    grp <- strsplit(cn, "_vs_|--over--")[[1]]
    meta <- list(
      factor_used = .contrast_factor(cn, grp, obs, factor_prefixed),
      test_group = grp[1],
      reference_group = grp[2],
      # A SUSHI "<test>--over--<reference>" is shown as the SUSHI
      # SummarizedExperiment route names it, "<test>_vs_<reference>", so a
      # saved session or a Multi DE name is the same from either file.
      contrast_formula = if (grepl("--over--", cn, fixed = TRUE) && length(grp) == 2L) {
        paste0(eds_safe(grp[1]), "_vs_", eds_safe(grp[2]))
      } else {
        cn
      }
    )
  }
  # model and assay_used are informational (spec 7.3, SHOULD / MAY): write
  # them only when known, rather than "DESeq2" / "counts" for every table.
  if (!is.null(model) && !is.na(model)) {
    meta$model <- model
    if (identical(model, "DESeq2")) meta$assay_used <- "counts"
  }
  if (!is.null(spec$thresholds)) {
    meta$thresholds <- spec$thresholds
  }
  # A supplied detection limit wins: .assemble_detection_limits() leaves it.
  if (!is.null(spec$detection_limit)) {
    meta$detection_limit <- spec$detection_limit
    meta$detection_limit_source <- LOD_SOURCE_SUPPLIED
  }
  meta
}

.assemble_de <- function(
  de,
  de_model,
  de_columns,
  per_contrast_map,
  fid,
  id2fid,
  obs,
  factor_prefixed,
  contrasts = NULL
) {
  specs <- .check_contrasts(contrasts, de, obs, factor_prefixed)
  varm <- list()
  uns_de <- list()
  de_slot <- list()
  score_src <- list()
  slots <- gsub("[^a-z0-9]+", "_", tolower(names(de)))
  if (anyDuplicated(slots)) {
    dup <- unique(slots[duplicated(slots)])
    stop(sprintf(
      "build_explore_h5ad: contrast names %s map to the same storage key; rename them",
      paste0("'", names(de)[slots %in% dup], "'", collapse = ", ")
    ))
  }
  for (cn in names(de)) {
    mapping <- if (per_contrast_map) de_columns[[cn]] else de_columns
    one <- .assemble_de_table(cn, de[[cn]], mapping, fid, id2fid)
    if (!is.null(one$score_src)) {
      score_src[[cn]] <- one$score_src
    }
    slot <- gsub("[^a-z0-9]+", "_", tolower(cn))
    de_slot[[cn]] <- slot
    varm[[paste0("de_", slot)]] <- one$table
    uns_de[[slot]] <- .contrast_uns_meta(cn, specs[[cn]], de_model[[cn]], obs, factor_prefixed)
  }
  list(varm = varm, uns_de = uns_de, de_slot = de_slot, score_src = score_src)
}

# -- declared DE mapping (uns$exploreDE$mapping$de) --------------------------
# The dictionary itself: which source column fed each overridden target
# (effect_log2fc/score_pvalue/score_fdr), plus what the canonical stat arrays
# alone can't express (the extra score's source column + display label).
# A shared de_columns map => one
# `de$default`; per-contrast maps => `de$contrasts`. A detected extra score
# is always recorded per contrast: without its label the reader would not
# surface it at all (no DE-table column, no volcano score axis).
.assemble_de_mapping <- function(de, de_columns, per_contrast_map, de_slot, score_src) {
  map_de <- list()
  if (!is.null(de_columns)) {
    if (per_contrast_map) {
      ctr <- list()
      for (cn in names(de)) {
        s <- .de_semantics(de_columns[[cn]])
        if (length(s)) ctr[[de_slot[[cn]]]] <- s
      }
      if (length(ctr)) map_de$contrasts <- ctr
    } else {
      d0 <- .de_semantics(de_columns)
      if (length(d0)) map_de$default <- d0
    }
  }
  for (cn in names(de)) {
    src <- score_src[[cn]]
    if (is.null(src)) {
      next
    }
    slot <- de_slot[[cn]]
    map_de$contrasts[[slot]] <- c(map_de$contrasts[[slot]], list(score_col = src, score_label = src))
  }
  map_de
}

# -- declared feature-identity mapping (uns$exploreDE$mapping$feature) ------
# Only recorded when rowdata_columns explicitly named a column AND it was
# actually used (i.e. it existed in rd) — auto-detected columns stay
# implicit, same "written only when declared" lean-file principle as `de`.
.assemble_feature_mapping <- function(rowdata_columns, id_col, sym_col) {
  map_feature <- list()
  if (!is.null(rowdata_columns)) {
    if (!is.null(rowdata_columns$id_col) && identical(id_col, rowdata_columns$id_col)) {
      map_feature$id_col <- id_col
    }
    if (!is.null(rowdata_columns$symbol_col) && identical(sym_col, rowdata_columns$symbol_col)) {
      map_feature$symbol_col <- sym_col
    }
  }
  map_feature
}

# -- Pathway STATISTICS (B) : contrast-bound; keys must be a subset of DE.
# Each named entry under a contrast is stored AS-IS, no leaf-walking:
#   * a data.frame, OR a nested list containing only data.frames (e.g. a
#     hand-built BP/MF/CC x up/down/both tree with no clusterProfiler object
#     anywhere) -> flattened straight to the tidy uns$enrichment table.
#   * anything else (a single clusterProfiler object, OR a nested list that
#     contains at least one — e.g. the SUSHI BP/MF/CC x up/down/both shape)
#     -> the tidy table (filtered at enrichment_padj_max) PLUS a small
#     uns$enrichment_support block: object type, and for GSEA the gene sets
#     of the stored terms only, the ranked gene list and `exponent`. That is
#     everything the reader needs to rebuild the objects for the network /
#     ridge / running-score plots. The objects themselves are not stored:
#     >90% of them is the full gene-set collection, which nothing displays
#     (plans/exploredelight/enrichment_detach_plan.md).
# nolint start: cyclocomp_linter. One branch per enrichment method.
.assemble_pathways <- function(pathways, de, de_slot, enrichment_padj_max) {
  enr_support <- list()
  enr_tidy <- list()
  filtered <- character() # methods whose tables were cut at padj_max
  bad_keys <- setdiff(names(pathways), names(de))
  if (length(bad_keys)) {
    warning(sprintf(
      "pathway stats for non-existent contrast(s): %s \u2014 kept but unbound",
      paste(bad_keys, collapse = ", ")
    ))
  }
  for (cn in names(pathways)) {
    slot <- de_slot[[cn]] %||% gsub("[^a-z0-9]+", "_", tolower(cn))
    results <- pathways[[cn]]
    # A single object / data.frame passed directly (not wrapped in a named list).
    if (!is.list(results) || is.data.frame(results) || inherits(results, c("enrichResult", "gseaResult"))) {
      results <- list(result = results)
    }
    for (rn in names(results)) {
      obj <- results[[rn]]
      if (is.data.frame(obj)) {
        enr_tidy[[slot]] <- c(enr_tidy[[slot]], stats::setNames(list(obj), rn))
      } else if (!.contains_native_cp(obj)) {
        tidy <- .enr_tidy_from_native(obj, method = rn)
        if (!is.null(tidy)) {
          enr_tidy[[slot]] <- c(enr_tidy[[slot]], stats::setNames(list(tidy), rn))
        }
      } else {
        tidy <- .enr_tidy_from_native(obj, method = rn, padj_max = .padj_max_for(enrichment_padj_max, rn))
        if (!is.null(tidy)) {
          filtered <- union(filtered, rn)
          enr_tidy[[slot]] <- c(enr_tidy[[slot]], stats::setNames(list(tidy), rn))
          sup <- .enr_support_from_native(obj, tidy)
          if (!is.null(sup)) {
            enr_support[[slot]] <- c(enr_support[[slot]], stats::setNames(list(sup), rn))
          }
        }
      }
    }
  }
  methods <- unique(unlist(lapply(enr_tidy, names)))
  list(tidy = enr_tidy, support = enr_support, filtered = filtered, methods = methods)
}
# nolint end

# -- uns : schema, design, DE metadata, enrichment and declared mappings ------
# The enrichment filter to record: the caller's threshold when every stored
# method was filtered, the per-method thresholds of the filtered ones when only
# some were, NULL when none was.
.recorded_padj_max <- function(enr, enrichment_padj_max) {
  if (!length(enr$filtered)) {
    return(NULL)
  }
  if (setequal(enr$filtered, enr$methods)) {
    return(enrichment_padj_max)
  }
  stats::setNames(lapply(enr$filtered, function(m) .padj_max_for(enrichment_padj_max, m)), enr$filtered)
}

.assemble_uns <- function(
  omics_type,
  level,
  factor_prefixed,
  uns_de,
  enr,
  enrichment_padj_max,
  enrichment_fdr,
  ref_build,
  map_de,
  map_feature
) {
  uns_list <- list(
    schema_version = "exploreDE/1.0",
    omics_type = omics_type,
    feature_id_kind = level,
    hierarchy = .hierarchy_for_level(level),
    design = list(factors = factor_prefixed, grouping = factor_prefixed[1] %||% NA_character_),
    de = uns_de,
    enrichment = enr$tidy,
    enrichment_support = enr$support,
    # The tidy mirror is FILTERED. Record the threshold, or a
    # consumer cannot tell "cut by this filter" from "not
    # significant" from "enrichment was never run" — three very
    # different things that all look like an absent row.
    enrichment_filter = list(
      # one number, or a list keyed by method (ora / gsea); only for methods
      # whose tables were filtered (data.frames are stored as given)
      padj_max = .recorded_padj_max(enr, enrichment_padj_max),
      # The significance thresholds the app applies (ORA / GSEA FDR), apart
      # from any cut: All terms can be stored and still be judged at the
      # source's thresholds.
      fdr = enrichment_fdr,
      column = "p.adjust"
    ),
    reference_genome = as.character(ref_build),
    provenance = list(source_format = "build_explore_h5ad")
  )
  # An NA would be written as the string "NA"
  if (is.na(ref_build)) {
    uns_list$reference_genome <- NULL
  }
  # `mapping` stays a DISTINCT key from `design` (design = what the experiment
  # is; mapping = where to find things / how to read the stats) -- this is the
  # declared dictionary itself (plans/jambon/anndata_manifest_design.md): which raw
  # column/matrix supplies each concept exploreDE cares about, kept in the file
  # rather than discarded once used at build time. Written only when a
  # declared mapping actually exists, so canonical files stay lean.
  mapping <- list()
  if (length(map_de)) {
    mapping$de <- map_de
  }
  if (length(map_feature)) {
    mapping$feature <- map_feature
  }
  if (length(mapping)) {
    uns_list$exploreDE <- list(mapping = mapping)
  }
  uns_list
}

# The generic assembler: the pieces of an exploreDE/1.0 AnnData, one helper
# per part. The order of the steps is the order of their warnings and errors.
.assemble_parts <- function(
  counts,
  coldata,
  omics = "rnaseq",
  feature_level = NULL,
  rowdata = NULL,
  de = list(),
  de_model = character(),
  de_columns = NULL,
  pathways = list(),
  enrichment_padj_max = NULL,
  enrichment_fdr = NULL,
  factors = NULL,
  feature_id = NULL,
  rowdata_columns = NULL,
  organism = NA_character_,
  ref_build = NA_character_,
  contrasts = NULL
) {
  omics_type <- .omics_type_of(omics)
  cnt <- .assemble_counts(counts, coldata, omics_type)
  base_ids <- cnt$base_ids
  f <- .assemble_feature_ids(base_ids, rowdata, rowdata_columns, omics_type, feature_level, feature_id)
  id2fid <- stats::setNames(f$fid, base_ids) # user identifiers -> canonical fid
  obs <- .assemble_obs(coldata, cnt$sample_ids, factors, organism)
  factor_prefixed <- colnames(obs)[grepl("^factor_", colnames(obs))]
  per_contrast_map <- .de_columns_per_contrast(de_columns, de)
  f$rd <- .drop_rd_de_sources(f$rd, de, rowdata, de_columns, per_contrast_map)
  var <- .assemble_var(f$fid, f$gid, f$sym, f$rd, f$sym_col, f$id_col)
  layers <- .assemble_layers(cnt$counts, base_ids, cnt$sample_ids, f$fid)

  de_parts <- .assemble_de(
    de,
    de_model,
    de_columns,
    per_contrast_map,
    f$fid,
    id2fid,
    obs,
    factor_prefixed,
    contrasts
  )
  de_parts$uns_de <- .assemble_detection_limits(de_parts$uns_de, de_parts$varm, layers, obs)
  map_de <- .assemble_de_mapping(de, de_columns, per_contrast_map, de_parts$de_slot, de_parts$score_src)
  map_feature <- .assemble_feature_mapping(rowdata_columns, f$id_col, f$sym_col)
  enr <- .assemble_pathways(pathways, de, de_parts$de_slot, enrichment_padj_max)

  uns <- .assemble_uns(
    omics_type,
    f$level,
    factor_prefixed,
    de_parts$uns_de,
    enr,
    enrichment_padj_max,
    enrichment_fdr,
    ref_build,
    map_de,
    map_feature
  )
  X <- layers[["counts"]] %||% layers[["intensities"]] %||% layers[[1]]
  list(X = X, layers = layers, obs = obs, var = var, varm = de_parts$varm, uns = uns)
}

# A DE table that is the rowData itself (SUSHI: rowData carries log2Ratio,
# pValue, fdr, and usedInTest) would otherwise put those columns in var as well
# as in varm["de_<slot>"]. The columns the DE dictionary took as the contrast's
# statistics stay in the DE table only.
.drop_rd_de_sources <- function(rd, de, rowdata, de_columns, per_contrast_map) {
  if (is.null(rd) || is.null(rowdata) || !length(de)) {
    return(rd)
  }
  rowdata_df <- .as_df_keep_names(rowdata)
  drop <- character()
  for (cn in names(de)) {
    if (!identical(de[[cn]], rowdata_df)) {
      next
    }
    mapping <- if (per_contrast_map) de_columns[[cn]] else de_columns
    drop <- c(drop, unname(attr(.canon_de_columns(de[[cn]], mapping), "de_sources")))
  }
  rd[, setdiff(colnames(rd), drop), drop = FALSE]
}

# ---- rich-object extraction (PREFERRED starting point, never required) ------

.pieces_from_deseq2 <- function(dds) {
  counts <- list(counts = SummarizedExperiment::assay(dds, "counts"))
  if (!is.null(DESeq2::sizeFactors(dds)) || !is.null(DESeq2::normalizationFactors(dds))) {
    counts$normalised <- DESeq2::counts(dds, normalized = TRUE)
  }
  rd <- .as_df_keep_names(SummarizedExperiment::rowData(dds))
  if (!ncol(rd)) {
    rd <- NULL
  }
  fcols <- all.vars(DESeq2::design(dds))
  list(
    counts = counts,
    coldata = .as_df_keep_names(SummarizedExperiment::colData(dds)),
    rowdata = rd,
    factors = intersect(fcols, colnames(SummarizedExperiment::colData(dds)))
  )
}

# Every assay of a SummarizedExperiment under its name (.assemble_counts maps
# the names to layers: rawData -> intensities_raw, transformedData ->
# intensities, counts, vst, ...), with its colData and rowData. A single
# unnamed assay is passed as a plain matrix, so the single-matrix rule applies.
.pieces_from_se <- function(se) {
  counts <- as.list(SummarizedExperiment::assays(se))
  if (is.null(names(counts))) {
    if (length(counts) > 1L) {
      stop("build_explore_h5ad: name the assays of the SummarizedExperiment; their names become the layer names")
    }
    counts <- counts[[1L]]
  }
  rd <- .as_df_keep_names(SummarizedExperiment::rowData(se))
  list(
    counts = counts,
    coldata = .as_df_keep_names(SummarizedExperiment::colData(se)),
    rowdata = if (ncol(rd)) rd else NULL
  )
}

#' Build a canonical exploreDE `.h5ad` from user-supplied data
#'
#' The source-agnostic "bring your own data" constructor. `x` is a
#' `DESeqDataSet` (its counts, `colData`, `rowData` and factors are used), a
#' `SummarizedExperiment` (every assay under its name, its `colData` and its
#' `rowData`), or the counts themselves (a matrix, or a named list of matrices
#' such as `list(counts=, normalised=, vst=, tpm=)`). Assay and matrix names
#' become layer names: `rawData` and `raw` are raw intensities in proteomics,
#' `transformedData` the analysis-ready ones. DE tables and pathway statistics
#' are supplied as arguments. Only counts + `coldata` + `omics` are required;
#' `coldata` and `rowdata`, when given, replace those of `x`.
#'
#' @param x A `DESeqDataSet`, a `SummarizedExperiment` with named assays, a
#'   counts matrix, or a named list of count matrices.
#' @param out Output `.h5ad` path.
#' @param omics Required: `"rnaseq"`, `"proteomics"`, `"metabolomics"`, or `"crispr"`. Metabolomics
#'   data is stored as proteomics data is (`intensities` layers), one feature per row.
#' @param feature_level Optional override of the feature granularity within the
#'   omics — rnaseq `"gene"`/`"isoform"`, proteomics
#'   `"protein"`/`"peptide"`/`"phospho"`. Omit to auto-detect from `rowdata`
#'   (`site` -> phospho, `peptide_Id` -> peptide, `transcript_id` -> isoform).
#' @param coldata Sample metadata `data.frame`. Required unless `x` is a rich
#'   object that carries it.
#' @param rowdata Optional per-feature annotation (feature names/symbols/ids and
#'   per-feature pathway annotation columns, e.g. `GO BP`).
#' @param de Optional named list of DE tables keyed by contrast
#'   (`DESeqResults` / `data.frame`). Name each contrast
#'   `<test>_vs_<reference>`, with both groups levels of one `coldata`
#'   factor (an error otherwise). Columns are recognised by the column
#'   dictionary (`inst/dictionaries/column_patterns.json`), overridable with
#'   `de_columns`. An optional extra score column (e.g. SAINTexpress's
#'   `SaintScore`) is picked up by the dictionary alone and shown for display
#'   under its own column name; so is SAINTexpress's `avgAbd`, stored as
#'   `abundance` for the Multi DE dot plot. To name contrasts freely, e.g. several methods
#'   for one pair of groups, state their groups in `contrasts`.
#' @param contrasts Optional: What each contrast of `de` compares, so that its
#'   name can be anything (e.g. `WT_vs_KO_limma` and `WT_vs_KO_SAINT`, two
#'   methods for the same groups). A list keyed by contrast name, each entry
#'   `list(factor = , test = , reference = , model = , thresholds = ,
#'   detection_limit = )`:
#'   `test` and `reference` are levels of the `coldata` column `factor` (left
#'   out, the factor holding both is used); `reference` may list several
#'   levels, the pooled controls of SAINTexpress. `model` (optional) names the
#'   method, shown with the contrast in the app, e.g. `"limma"` or
#'   `"SAINTexpress"`. `thresholds` (optional) is `list(fdr = , log2fc = )`:
#'   The cut-offs at which this contrast's features count as up or down for
#'   pathway analysis (default FDR 0.05, |log2FC| 0). `detection_limit`
#'   (optional, proteomics) is the detection limit the model used for runs
#'   without a measurement (prolfqua `lm_impute`), one number on the scale of
#'   the intensities, e.g. the `build_model` step's `lod` in prolfquapp's
#'   `DE_*_analysis_record.json`. It is stored as given; without it, a contrast
#'   with imputed estimates gets one computed with prolfqua 1.8's rule (right
#'   for prolfquapp 2.11-2.12 only). Contrasts not listed
#'   must be named `<test>_vs_<reference>`, as without `contrasts`. Contrast
#'   names are stored lower-cased, with every run of other characters than
#'   letters and numbers turned into `_`, so they must stay distinct after that.
#' @param de_columns Optional DE column overrides:
#'   `list(effect_log2fc = "<col>", score_pvalue = "<col>", score_fdr = "<col>")`,
#'   applied to all contrasts, or a named list of such lists keyed by contrast.
#'   Named columns are used as given; any not named are still found by the
#'   dictionary. A producer with no raw p-value (e.g. SAINTexpress) simply has
#'   none; the app degrades to FDR-only. Unknown keys are ignored with a
#'   warning. Overrides are persisted at `uns$exploreDE$mapping$de`, so the
#'   file stays self-describing.
#' @param rowdata_columns Optional feature column overrides:
#'   `list(id_col = "<col>", symbol_col = "<col>")` — which `rowdata` column
#'   supplies the feature id and the display symbol. Anything not named is
#'   still found by the dictionary. Unknown keys are ignored with a warning.
#'   Overrides are persisted at `uns$exploreDE$mapping$feature`.
#' @param pathways Optional pathway statistics: a named list keyed by contrast
#'   (keys a subset of `de`); each entry a named list of clusterProfiler objects
#'   and/or `data.frame`s.
#' @param enrichment_padj_max Optional p.adjust cut-off applied to
#'   clusterProfiler results before they are stored (`p.adjust <=
#'   enrichment_padj_max`). `NULL` (the default) stores every term, so users
#'   can filter at their own threshold in the app. Either one number for every
#'   method, or a named list keyed by the method names used in `pathways` (e.g.
#'   `list(ora = 0.05, gsea = 0.05)`); a method not named in the list uses the
#'   largest value given. The value(s) are recorded in `uns$enrichment_filter`;
#'   without `enrichment_fdr` the app also uses them as its significance
#'   threshold.
#' @param enrichment_fdr Optional FDR threshold(s) at which the app calls a
#'   pathway significant: one number, or a named list keyed by method (e.g.
#'   `list(ora = 0.05, gsea = 0.1)`, as SUSHI's `fdrThreshORA` and
#'   `fdrThreshGSEA`). Recorded in `uns$enrichment_filter$fdr`; no term is
#'   dropped. Without it (or `enrichment_padj_max`) the app uses 0.05.
#' @param factors Optional colData columns that are experimental factors
#'   (default: all character/factor-typed columns).
#' @param organism,ref_build Optional labels.
#' @param mirror Optional SummarizedExperiment to store in full, in
#'   `uns["se"]` (spec section 11), so that [se_from_h5ad()] rebuilds it: Every
#'   assay, `colData` and `rowData` column, and `metadata()` element at its path,
#'   with its class and attributes. Values the exploreDE slots already hold
#'   are not stored twice. SUSHI passes its twoGroups `deResult`.
#' @param compression HDF5 compression of the datasets: `"gzip"` (default;
#'   readable by every HDF5 reader, Python `anndata` included) or `"none"`.
#' @return The output path, invisibly.
#' @examples
#' library(SummarizedExperiment)
#' # A prolfqua proteomics result: one contrast, nested in rowData
#' se <- readRDS(system.file("examples/proteomics/SummarizedExperiment.rds", package = "exploreDE"))
#' de <- as.data.frame(rowData(se)$constrast_B_vs_A)
#' path <- build_explore_h5ad(
#'   x = list(raw = assay(se, "rawData"), transformed = assay(se, "transformedData")),
#'   out = tempfile(fileext = ".h5ad"),
#'   omics = "proteomics",
#'   coldata = colData(se),
#'   rowdata = de,
#'   factors = "G_",
#'   de = list(B_vs_A = de)
#' )
#' file.exists(path)
#'
#' # The SummarizedExperiment itself: rawData and transformedData become the
#' # layers intensities_raw and intensities
#' se_path <- build_explore_h5ad(
#'   se,
#'   out = tempfile(fileext = ".h5ad"),
#'   omics = "proteomics",
#'   rowdata = de,
#'   factors = "G_",
#'   de = list(B_vs_A = de)
#' )
#'
#' # Counts only
#' counts_only <- build_explore_h5ad(
#'   assay(se, "rawData"),
#'   out = tempfile(fileext = ".h5ad"),
#'   omics = "proteomics",
#'   coldata = colData(se)
#' )
#' @export
build_explore_h5ad <- function(
  x,
  out,
  omics,
  feature_level = NULL,
  coldata = NULL,
  rowdata = NULL,
  de = list(),
  de_columns = NULL,
  rowdata_columns = NULL,
  pathways = list(),
  enrichment_padj_max = NULL,
  enrichment_fdr = NULL,
  factors = NULL,
  organism = NA_character_,
  ref_build = NA_character_,
  mirror = NULL,
  compression = c("gzip", "none"),
  contrasts = NULL
) {
  if (missing(omics)) {
    stop("build_explore_h5ad: `omics` is required (rnaseq / proteomics / metabolomics / crispr)")
  }

  # Rich object -> extract the parts it carries; explicit args fill/override.
  if (inherits(x, "DESeqDataSet")) {
    pc <- .pieces_from_deseq2(x)
    counts <- pc$counts
    coldata <- coldata %||% pc$coldata
    rowdata <- rowdata %||% pc$rowdata
    factors <- factors %||% pc$factors
  } else if (inherits(x, "SummarizedExperiment")) {
    pc <- .pieces_from_se(x)
    counts <- pc$counts
    coldata <- coldata %||% pc$coldata
    rowdata <- rowdata %||% pc$rowdata
  } else if (is.matrix(x) || inherits(x, "Matrix") || is.list(x)) {
    counts <- x
  } else {
    stop(
      "build_explore_h5ad: `x` must be a DESeqDataSet, a SummarizedExperiment, a counts matrix, ",
      "or a named list of matrices"
    )
  }
  if (is.null(coldata)) {
    stop("build_explore_h5ad: `coldata` is required (no rich object supplied it)")
  }

  # The test is known only for DESeq2 results; recorded before the tables
  # become plain data.frames.
  de_model <- vapply(de, function(d) if (inherits(d, "DESeqResults")) "DESeq2" else NA_character_, character(1))
  de <- lapply(de, .as_df_keep_names)

  parts <- .assemble_parts(
    counts,
    coldata,
    omics = omics,
    feature_level = feature_level,
    rowdata = rowdata,
    de = de,
    de_model = de_model,
    de_columns = de_columns,
    rowdata_columns = rowdata_columns,
    pathways = pathways,
    enrichment_padj_max = enrichment_padj_max,
    enrichment_fdr = enrichment_fdr,
    factors = factors,
    organism = organism,
    ref_build = ref_build,
    contrasts = contrasts
  )
  if (!is.null(mirror)) {
    parts <- .mirror_add(parts, mirror)
  }
  adata <- anndataR::AnnData(
    X = parts$X,
    obs = parts$obs,
    var = parts$var,
    layers = parts$layers,
    obsm = parts$obsm,
    varm = parts$varm,
    uns = parts$uns
  )
  # mode "w" allows overwrite (the default, "w-", refuses)
  anndataR::write_h5ad(adata, out, compression = match.arg(compression), mode = "w")
  invisible(out)
}
