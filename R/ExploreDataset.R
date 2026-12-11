# nolint start: cyclocomp_linter. R6 class, scored as one expression.
#' Abstract base class for exploreDE's storage-agnostic dataset wrapper
#'
#' `ExploreDataset` defines the accessor contract that every concrete
#' subclass must implement. It is not instantiable on its own — calling
#' `ExploreDataset$new()` raises an error. Use [new_explore_dataset()] to
#' build a concrete instance, or instantiate a subclass directly.
#'
#' Methods implemented on the base class read only from
#' `private$.config` and are inherited unchanged by every subclass.
#' Methods that touch the storage backend are virtual
#' (`stop("not implemented")`) and must be overridden.
#'
#' @return An R6 class generator. `$new()` always errors; the concrete
#'   subclasses return an object inheriting from `ExploreDataset`.
#' @examples
#' se <- readRDS(system.file("examples/proteomics/SummarizedExperiment.rds", package = "exploreDE"))
#' eds <- new_explore_dataset(se)
#' inherits(eds, "ExploreDataset")
#' eds$contrasts()
#' head(eds$de(eds$primary_contrast()))
#'
#' # The base class itself cannot be instantiated
#' try(ExploreDataset$new())
#' @export
ExploreDataset <- R6::R6Class(
  classname = "ExploreDataset",

  public = list(
    #' @description Always errors: the base class is abstract. Use [new_explore_dataset()] or a concrete subclass.
    #' @param ... Ignored.
    initialize = function(...) {
      stop("ExploreDataset is abstract. ", "Use new_explore_dataset() or one of the concrete subclasses.")
    },

    # ---- identity (config-only) -------------------------------------------
    #' @description Omics class from the config: `"genomics"` or `"proteomics"`.
    omics_class = function() private$.config$omics_class,
    #' @description Dataset type from the config, e.g. `"RNASeq"`, `"CountQC"`, `"CrisprCountQC"`, `"proteomics"` or
    #'   `"metabolomics"`.
    data_type = function() private$.config$data_type,
    #' @description `TRUE` when the dataset has at least one contrast.
    has_de = function() length(self$contrasts()) > 0L,
    #' @description `TRUE` when the config lists at least one enrichment kind.
    has_enrichment = function() {
      length(private$.config$enrichment_kinds %||% character()) > 0L
    },
    #' @description Organism from the config, or `NA` when unknown.
    organism = function() private$.config$organism %||% NA_character_,
    #' @description Reference genome build from the config, or `NA` when unknown.
    ref_build = function() private$.config$ref_build %||% NA_character_,
    #' @description What a feature ID denotes, from the config, e.g. `"gene"`, `"isoform"`, `"protein"`,
    #'   `"peptide"`, `"phospho"` or `"guide"`.
    feature_id_kind = function() private$.config$feature_id_kind,
    #' @description Low-signal offset added to expression values before taking log2; from the config, default 10.
    background_expression = function() {
      private$.config$background_expression %||% 10
    },
    #' @description Short tag naming the storage backend (`"se"`, `"h5ad"` or `"parquet"`). Implemented by subclasses.
    backend_kind = function() stop("not implemented"),
    #' @description The underlying storage object. Implemented by subclasses.
    backend = function() stop("not implemented"),

    # ---- samples (samples() virtual; rest derived) ------------------------
    #' @description Sample metadata as a data.frame, one row per sample, rownames are sample IDs.
    #'   Implemented by subclasses.
    samples = function() stop("not implemented"),
    #' @description Sample IDs: the rownames of `samples()`.
    sample_ids = function() rownames(self$samples()),
    #' @description Number of samples: the number of rows of `samples()`.
    n_samples = function() nrow(self$samples()),
    #' @description Names of the experimental factors from the config; empty when there are none.
    factor_names = function() private$.config$factors %||% character(),
    #' @description Levels of one experimental factor, from the config.
    #' @param factor Factor name, one of `factor_names()`.
    factor_levels = function(factor) {
      private$.config$factor_levels[[factor]]
    },
    #' @description Name of the factor used as the primary sample grouping, from the config.
    primary_grouping = function() private$.config$primary_grouping,
    # NA when the dataset has no secondary grouping (e.g. proteomics, or
    # SUSHI params with grouping2Name blank).
    #' @description Name of the secondary grouping factor, or `NA` when there is none.
    secondary_grouping = function() private$.config$secondary_grouping %||% NA_character_,
    #' @description One column of `samples()`: the values of a factor, one per sample.
    #' @param factor Column name in `samples()`, usually one of `factor_names()`.
    sample_factor = function(factor) self$samples()[[factor]],

    # ---- features (features() virtual; rest derived) ----------------------
    #' @description Feature annotation as a data.frame, one row per feature, rownames are feature IDs, with a
    #'   `display_name` column. Implemented by subclasses.
    features = function() stop("not implemented"),
    #' @description Feature IDs: the rownames of `features()`.
    feature_ids = function() rownames(self$features()),
    #' @description Number of features: the number of rows of `features()`.
    n_features = function() nrow(self$features()),
    #' @description Label table of the features, derived from `features()`: one row per feature, rownames are
    #'   feature IDs. Columns `kind`, `symbol`, `accession`, `protein`, `peptide` and `site` say what is known of a
    #'   feature; `label` (by gene symbol, else accession) and `label_protein` (by accession) are what it is
    #'   called, each unique within the dataset: a peptide `GENE SEQUENCE`, a site `GENE S123`, a protein group
    #'   by its leading accession. The app takes every feature label on a plot, in a picker, a hover or a
    #'   download from this table.
    feature_labels = function() {
      private$.cached("feature_labels", function() {
        feature_labels_from_features(self$features(), self$feature_id_kind())
      })
    },
    #' @description Label modes the dataset offers, the default first: any of `gene_name` (by gene symbol),
    #'   `protein_Id` (by accession) and `feature_id`, named as the app's "Label features by" choice shows them.
    feature_label_modes = function() feature_label_modes(self$feature_labels()),

    # ---- assays (assay_names + assay virtual; rest derived) ---------------
    #' @description Canonical names of the assays this dataset provides. Implemented by subclasses.
    assay_names = function() stop("not implemented"),
    #' @description `TRUE` when `name` is one of `assay_names()`.
    #' @param name Canonical assay name.
    has_assay = function(name) name %in% self$assay_names(),
    #' @description One assay as a features x samples matrix, optionally subset. Implemented by subclasses.
    #' @param name Canonical assay name, one of `assay_names()`.
    #' @param features Feature IDs (rows) to keep; `NULL` keeps all.
    #' @param samples Sample IDs (columns) to keep; `NULL` keeps all.
    assay = function(name, features = NULL, samples = NULL) {
      stop("not implemented")
    },
    # Human-readable label for an assay (used by UI dropdowns).
    # Subclass populates private$.config$assay_labels at build_config() time.
    # Falls back to the canonical name if no label is registered.
    #' @description Human-readable label for an assay, from the config; `name` itself when no label is registered.
    #' @param name Canonical assay name.
    assay_label = function(name) {
      labels <- private$.config$assay_labels %||% list()
      if (name %in% names(labels)) {
        return(labels[[name]])
      }
      name
    },
    #' @description `TRUE` when an assay is on the log2 scale (log2 counts, VST, transformed intensities),
    #'   from the config. Errors on an assay the dataset does not have.
    #' @param name Canonical assay name, one of `assay_names()`.
    assay_is_log2 = function(name) {
      log2 <- private$.config$assay_log2
      stopifnot(name %in% names(log2))
      log2[[name]]
    },
    #' @description Canonical name of the raw assay, from the config.
    raw_assay_name = function() private$.config$raw_assay_name,
    #' @description Canonical name of the primary assay, from the config.
    primary_assay_name = function() private$.config$primary_assay_name,
    #' @description The raw assay: shortcut for `assay(raw_assay_name(), ...)`.
    #' @param ... Passed to `assay()`: `features`, `samples`.
    raw_assay = function(...) self$assay(self$raw_assay_name(), ...),
    #' @description The primary assay: shortcut for `assay(primary_assay_name(), ...)`.
    #' @param ... Passed to `assay()`: `features`, `samples`.
    primary_assay = function(...) self$assay(self$primary_assay_name(), ...),

    # ---- DE (de() virtual; rest config-only) ------------------------------
    #' @description Names of the DE contrasts, from the config; empty when the dataset has no DE results.
    contrasts = function() {
      names(private$.config$contrast_meta) %||% character()
    },
    #' @description Name of the primary contrast, from the config; `NA` when there are no contrasts.
    primary_contrast = function() private$.config$primary_contrast,
    #' @description DE result table for one contrast, as a data.frame. Implemented by subclasses.
    #' @param contrast Contrast name, one of `contrasts()`.
    de = function(contrast) stop("not implemented"),
    #' @description DE result tables of all contrasts, as a list named by contrast.
    de_all = function() {
      setNames(lapply(self$contrasts(), self$de), self$contrasts())
    },
    #' @description Metadata list of one contrast from the config: test and reference group, factor, method,
    #'   thresholds. Errors on an unknown contrast.
    #' @param contrast Contrast name, one of `contrasts()`.
    contrast_meta = function(contrast) {
      stopifnot(contrast %in% self$contrasts())
      private$.config$contrast_meta[[contrast]]
    },
    # Display label for a contrast. Today the canonical contrast key is
    # already in "test_vs_reference" identifier-safe form (built that way in
    # _RNASeq$.build_config; supplied directly by prolfqua for proteomics),
    # so this helper just validates and returns it. Modules wanting prose
    # ("diff vs undiff") for plot titles can `gsub("_vs_", " vs ", x)`.
    #' @description Display label of a contrast: currently the contrast name itself. Errors on an unknown contrast.
    #' @param contrast Contrast name, one of `contrasts()`.
    contrast_label = function(contrast) {
      stopifnot(contrast %in% self$contrasts())
      contrast
    },
    # What a contrast picker shows: "<test> vs <reference> (<method>)" when the
    # name doesn't already say "<test>_vs_<reference>" (several methods for one
    # pair of groups, named freely), else the name. Titles and file names keep
    # contrast_label().
    #' @description Name of a contrast as shown where one is chosen: `"<test> vs <reference> (<method>)"` when
    #'   the contrast name is not `<test>_vs_<reference>` and its method is known, unless another contrast would
    #'   read the same; otherwise the contrast name. Errors on an unknown contrast.
    #' @param contrast Contrast name, one of `contrasts()`.
    contrast_display = function(contrast) {
      stopifnot(contrast %in% self$contrasts())
      eds_contrast_display(private$.config$contrast_meta)[[contrast]]
    },

    # Extra DE columns to surface for display only (beyond log2Ratio/pValue/fdr)
    # — e.g. SAINTexpress's SaintScore. Default none; backends declaring a
    # mapping (H5AD) override via config. Names are also the DE-table labels.
    #' @description Names of extra DE columns shown for display only (e.g. `SaintScore`), from the config;
    #'   empty by default.
    de_display_extras = function() private$.config$de_display_extras %||% character(),

    # prolfqua lm_impute: rows estimated from the detection limit (R/detection_limit.R).
    #' @description `TRUE` when a contrast's DE table has imputed estimates: `estimate_type` other than
    #'   `"observed"` (prolfqua >= 2.11), or an imputed `modelName` (older prolfqua).
    #' @param contrast Contrast name, or `NULL` for any contrast.
    has_imputed = function(contrast = NULL) {
      cns <- if (is.null(contrast)) self$contrasts() else contrast
      any(vapply(cns, function(cn) any(de_is_imputed(self$de(cn))), logical(1)))
    },
    #' @description Detection limit of a contrast's imputed estimates (prolfqua `lm_impute`): The value the file
    #'   stores (supplied to [build_explore_h5ad()], or recorded by prolfquapp >= 2.13), else computed with
    #'   prolfqua 1.8's rule on the `intensities` assay over the contrast's factor (cached per factor). `NA`
    #'   when the contrast has no imputed estimates or it cannot be computed.
    #' @param contrast Contrast name, one of `contrasts()`.
    detection_limit = function(contrast) {
      stopifnot(contrast %in% self$contrasts())
      if (!self$has_imputed(contrast)) {
        return(NA_real_)
      }
      cm <- self$contrast_meta(contrast)
      stored <- private$.stored_detection_limit(cm)
      if (!is.na(stored)) {
        return(stored)
      }
      f <- cm[["factor_name"]] %||% self$primary_grouping()
      smp <- self$samples()
      if (
        !"intensities" %in% self$assay_names() ||
          !isTRUE(self$assay_is_log2("intensities")) ||
          is.null(f) ||
          is.na(f) ||
          !f %in% colnames(smp)
      ) {
        return(NA_real_)
      }
      private$.cached(paste0("lod:", f), function() {
        values <- self$assay("intensities")
        detection_limit_lod(values, smp[colnames(values), f])
      })
    },
    #' @description Where `detection_limit()` came from: `"supplied"` (given to [build_explore_h5ad()], or
    #'   recorded by prolfquapp >= 2.13), `"computed (prolfqua 1.8 rule)"`, or `NA` when there is none.
    #' @param contrast Contrast name, one of `contrasts()`.
    detection_limit_source = function(contrast) {
      if (is.na(self$detection_limit(contrast))) {
        return(NA_character_)
      }
      cm <- self$contrast_meta(contrast)
      if (is.na(private$.stored_detection_limit(cm))) {
        return(LOD_SOURCE_COMPUTED)
      }
      # Files written before the source was recorded stored a computed LOD.
      src <- cm[["detection_limit_source"]]
      if (is.character(src) && length(src) == 1L && !is.na(src)) src else LOD_SOURCE_COMPUTED
    },

    # Does any contrast carry a usable RAW p-value? FALSE for FDR-only producers
    # (SAINTexpress), which the p-value-type selectors use to degrade to
    # FDR-only rather than plotting all-NA -log10(pValue).
    #' @description `TRUE` when the DE table of at least one contrast has a non-missing raw `pValue`;
    #'   `FALSE` for FDR-only producers such as SAINTexpress.
    has_pvalue = function() {
      if (!self$has_de()) {
        return(FALSE)
      }
      for (cc in self$contrasts()) {
        d <- self$de(cc)
        if ("pValue" %in% colnames(d) && any(!is.na(d$pValue))) {
          return(TRUE)
        }
      }
      FALSE
    },

    # ---- enrichment (all virtual except enrichment_kinds) -----------------
    #' @description Enrichment kinds available, from the config: any of `"ora"` and `"gsea"`.
    enrichment_kinds = function() {
      private$.config$enrichment_kinds %||% character()
    },
    #' @description Enrichment results of one contrast and kind, as a flat named list of clusterProfiler results.
    #'   Implemented by subclasses.
    #' @param contrast Contrast name, one of `contrasts()`.
    #' @param kind `"ora"` or `"gsea"`.
    enrichment = function(contrast, kind) stop("not implemented"),
    #' @description Inputs for enrichment of one contrast: `list(seq_anno, ranked_l2fc, selections)`.
    #'   Implemented by subclasses.
    #' @param contrast Contrast name, one of `contrasts()`.
    enrichment_input = function(contrast) stop("not implemented"),

    # Tidy enrichment as a plain data.frame — the form that does NOT require
    # clusterProfiler/DOSE to read, and the one exploreDElight uses (DOSE has
    # no wasm build). Every column the app displays lives here; only the three
    # set-level plots (cnetplot/gseaplot2/ridgeplot) still need enrichment().
    #
    # Default implementation derives it from enrichment() so it works on EVERY
    # file ever written, including those with no uns$enrichment block. Backends
    # holding a stored tidy mirror should override and prefer it.
    # See plans/exploredelight/enrichment_detach_plan.md.
    #' @description Enrichment results of one contrast and kind as one tidy data.frame, derived from
    #'   `enrichment()`; an empty data.frame when there are none.
    #' @param contrast Contrast name, one of `contrasts()`.
    #' @param kind `"ora"` or `"gsea"`.
    enrichment_table = function(contrast, kind) {
      objs <- self$enrichment(contrast, kind)
      if (!length(objs)) {
        return(data.frame())
      }
      # enrichment() names its leaves with the kind already prefixed
      # ("ora/BP/upGenes"); the writer's stored mirror does not ("BP/upGenes").
      # Strip it so both paths agree -- otherwise the same dataset yields
      # different `ontology` values depending on whether it happens to carry a
      # tidy block. `method` already says which kind it is.
      tabs <- lapply(names(objs), function(nm) {
        .enr_tidy_from_native(objs[[nm]], method = kind, prefix = sub(paste0("^", kind, "/"), "", nm))
      })
      tabs <- Filter(Negate(is.null), tabs)
      if (!length(tabs)) {
        return(data.frame())
      }
      dplyr::bind_rows(tabs)
    },

    # The p.adjust cut applied to the stored tidy mirror, or NA when the tables
    # were derived live and nothing was filtered. Callers that let a user raise
    # a GO threshold need this: without it an absent row is ambiguous between
    # "cut by the writer", "not significant" and "never run".
    #' @description The `p.adjust` cut-off applied to the stored enrichment tables, from the config;
    #'   `NA` when none was applied.
    enrichment_filter = function() {
      private$.config$enrichment_filter %||% NA_real_
    },

    # ---- domain extras (config-only) --------------------------------------
    #' @description Named character vector mapping sgRNA IDs to gene names (CRISPR datasets); `NULL` otherwise.
    sgrna_to_gene = function() private$.config$sgrna_to_gene,

    # ---- GO pathways (derived from features()) ----------------------------
    # Returns character vector of "GO:XXXXXXX term name" strings for use in
    # selectize dropdowns (server-goTile.R, server-hypergeo2.R). Derived from
    # the GO BP / GO MF / GO CC columns in features(), so works for any
    # backend. Returns character(0) when those columns are absent (proteomics,
    # CountQC without GO annotations).
    #' @description GO terms named in the `GO BP`, `GO MF` and `GO CC` columns of `features()`, as
    #'   `"GO:ID term name"` strings; empty when those columns are absent.
    all_pathways = function() {
      f <- self$features()
      go_cols <- intersect(c("GO BP", "GO MF", "GO CC"), colnames(f))
      if (!length(go_cols)) {
        return(character(0))
      }
      ids <- unique(unlist(
        lapply(go_cols, function(col) {
          x <- f[[col]]
          x <- x[!is.na(x) & nzchar(x)]
          strsplit(x, "; ", fixed = TRUE)
        }),
        use.names = FALSE
      ))
      ids <- ids[nzchar(ids)]
      if (!length(ids)) {
        return(character(0))
      }
      terms <- clusterProfiler::go2term(ids)
      if (!nrow(terms)) {
        return(character(0))
      }
      paste(terms[[1]], terms[[2]])
    },

    # ---- provenance --------------------------------------------------------
    #' @description Provenance list from the config: backend kind, schema version and build time.
    source = function() private$.config$source,

    # ---- lifecycle ---------------------------------------------------------
    #' @description Summary of the dataset (type, dimensions, factors, contrasts, assays, enrichment), one
    #'   line per element. `print()` on the object shows these lines.
    #' @param ... Ignored.
    format = function(...) {
      factor_lines <- vapply(
        self$factor_names(),
        function(f) {
          lv <- self$factor_levels(f)
          paste0(
            "    ",
            f,
            if (identical(f, self$primary_grouping())) "  (primary)" else "",
            ": ",
            paste(utils::head(lv, 6), collapse = ", "),
            if (length(lv) > 6) paste0(", ... (+", length(lv) - 6, ")") else ""
          )
        },
        character(1),
        USE.NAMES = FALSE
      )
      c(
        paste0("<", class(self)[1], "  (", self$backend_kind(), ")>"),
        paste0("  data_type:        ", self$data_type()),
        paste0("  feature_id_kind:  ", self$feature_id_kind()),
        paste0("  organism:         ", self$organism()),
        paste0("  ref_build:        ", self$ref_build()),
        paste0("  samples x features: ", self$n_samples(), " x ", self$n_features()),
        paste0("  factors (", length(self$factor_names()), "):"),
        factor_lines,
        paste0(
          "  contrasts (",
          length(self$contrasts()),
          "): ",
          paste(utils::head(self$contrasts(), 3), collapse = ", "),
          if (length(self$contrasts()) > 3) ", ..." else ""
        ),
        paste0(
          "  primary_contrast: ",
          if (is.na(self$primary_contrast() %||% NA)) "(none)" else self$primary_contrast()
        ),
        paste0("  assays:           ", paste(self$assay_names(), collapse = ", ")),
        paste0(
          "  enrichment:       ",
          if (self$has_enrichment()) paste(self$enrichment_kinds(), collapse = ", ") else "(none)"
        )
      )
    }
  ),

  private = list(
    .config = NULL,
    # Values computed once per dataset (the VST); a dataset is not changed
    # after it is built, so nothing invalidates them. The environment is made
    # on first use: one in the class definition would be shared by every
    # dataset.
    .cache = NULL,
    .cached = function(key, compute) {
      if (is.null(private$.cache)) {
        private$.cache <- new.env(parent = emptyenv())
      }
      if (!exists(key, envir = private$.cache, inherits = FALSE)) {
        assign(key, compute(), envir = private$.cache)
      }
      get(key, envir = private$.cache, inherits = FALSE)
    },
    # The detection limit a contrast's metadata stores, or NA.
    .stored_detection_limit = function(cm) {
      v <- cm[["detection_limit"]]
      if (is.numeric(v) && length(v) == 1L && is.finite(v)) as.numeric(v) else NA_real_
    }
  )
)
# nolint end
