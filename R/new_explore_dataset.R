# nolint start: cyclocomp_linter. Flat shape checks.
#' Detect the shape of a `SummarizedExperiment` for subclass dispatch
#'
#' Classifies a SUSHI / FGCZ-proteomics SE into one of four shapes:
#' `"rna_seq"`, `"count_qc"`, `"crispr_count_qc"`, or `"proteomics"`.
#' Decision is made from `metadata(se)$param$comparison`,
#' `rowData(se)` column names, and `rownames(se)` patterns. Internal
#' helper for [new_explore_dataset()]; exported so tests and producer-
#' side migrations can verify dispatch logic.
#'
#' @param se A `SummarizedExperiment`.
#' @return Character scalar: one of `"rna_seq"`, `"count_qc"`,
#'   `"crispr_count_qc"`, `"proteomics"`.
#' @noRd
detect_se_shape <- function(se) {
  param <- S4Vectors::metadata(se)$param %||% list()
  rd_nms <- names(SummarizedExperiment::rowData(se))

  has_real_comparison <- !is.null(param$comparison) &&
    is.character(param$comparison) &&
    length(param$comparison) == 1L &&
    !is.na(param$comparison) &&
    nzchar(param$comparison) &&
    grepl("--over--", param$comparison, fixed = TRUE)
  has_nested_contrasts <- any(grepl("^constrast_", rd_nms))
  # prolfqua's assay name: a proteomics result without contrasts has no
  # constrast_ frames but still this assay
  has_prolfqua_assay <- "transformedData" %in% SummarizedExperiment::assayNames(se)

  if ((has_nested_contrasts || has_prolfqua_assay) && !has_real_comparison) {
    return("proteomics")
  }
  if (has_real_comparison) {
    return("rna_seq")
  }

  rn <- rownames(se) %||% character()
  # Guide feature IDs, two known conventions, both ending in the protospacer:
  #   GENE_<n>_<SEQ>                       (Mageck: GENE_1_ACGT… / GENE_sgrna1_ACGT…)
  #   GENE_<strand>_<locus>_<SEQ>          (e.g. Ptplad2_-_88439147.23-P1P2_GATCC…)
  if (
    any(grepl("_(sgrna)?[0-9]+_[ACGTN]+$", rn, ignore.case = TRUE)) ||
      any(grepl("_[+-]_[^_]+_[ACGTN]+$", rn, ignore.case = TRUE))
  ) {
    return("crispr_count_qc")
  }
  "count_qc"
}
# nolint end

# nolint start: cyclocomp_linter. Dispatch over input kinds.
#' Construct an `ExploreDataset` instance from a path, URL, or SE
#'
#' Factory function: loads the input (or accepts a live
#' `SummarizedExperiment`), classifies its shape via
#' `detect_se_shape()`, and returns the appropriate concrete subclass.
#'
#' Accepted inputs:
#' - A live `SummarizedExperiment` object.
#' - A character path to an `.rds` / `.qs2` file.
#' - A character path to a `.RData` file (Mageck EzResult convention).
#' - A character path to a directory containing one of the standard
#'   SUSHI artefacts (`deResult.rds`, `rawData_final.rds`, etc.).
#' - An `http(s)://` URL pointing at an `.rds` file.
#'
#' @param input See above.
#' @return An object inheriting from [ExploreDataset].
#' @examples
#' # From a live SummarizedExperiment
#' se <- readRDS(system.file("examples/proteomics/SummarizedExperiment.rds", package = "exploreDE"))
#' eds <- new_explore_dataset(se)
#' class(eds)[1]
#'
#' # From an .h5ad file written by build_explore_h5ad()
#' path <- build_explore_h5ad(
#'   SummarizedExperiment::assay(se, "rawData"),
#'   out = tempfile(fileext = ".h5ad"),
#'   omics = "proteomics",
#'   coldata = SummarizedExperiment::colData(se)
#' )
#' eds_h5ad <- new_explore_dataset(path)
#' class(eds_h5ad)[1]
#' eds_h5ad$has_de()
#' @export
new_explore_dataset <- function(input) {
  # AnnData input (a live anndataR object or a `.h5ad` path). A prolfquapp DEA
  # AnnData is rebuilt into its proteomics SE (see prolfquapp_h5ad.R); any other
  # AnnData is canonical and routes to the H5AD backend — the "bring your own
  # data" path.
  if (
    inherits(input, "AbstractAnnData") ||
      (is.character(input) && length(input) == 1L && grepl("\\.h5ad$", input, ignore.case = TRUE))
  ) {
    adata <- if (inherits(input, "AbstractAnnData")) input else .h5ad_read(input)
    if (is_prolfquapp_anndata(adata)) {
      # prolfquapp >= 2.13 records its detection limit next to the file.
      return(new_explore_dataset(se_with_prolfquapp_record_lod(se_from_prolfquapp_anndata(adata), input)))
    }
    return(ExploreDatasetH5AD$new(adata))
  }

  # A parquet directory written by export_h5ad_to_parquet() (or by the Rust
  # bridge in exploreDElight). Checked BEFORE the SE branch, because that one
  # also accepts a directory — eds_load_se() would go looking for deResult.rds
  # and report a confusing "no SUSHI artefact" rather than the real shape.
  if (
    is.character(input) &&
      length(input) == 1L &&
      dir.exists(input) &&
      file.exists(file.path(input, "manifest.json")) &&
      file.exists(file.path(input, "obs.parquet"))
  ) {
    return(ExploreDatasetParquet$new(input))
  }

  se <- if (inherits(input, "SummarizedExperiment")) {
    input
  } else if (is.character(input) && length(input) == 1L) {
    se_with_prolfquapp_record_lod(eds_load_se(input), input)
  } else {
    stop("Unrecognised input for new_explore_dataset()")
  }
  # prolfquapp >= 2.10 keeps the feature annotation in its own rowData frame.
  se <- .prolfquapp_legacy_layout(se)

  cls <- switch(
    detect_se_shape(se),
    rna_seq = ExploreDatasetSE_RNASeq,
    count_qc = ExploreDatasetSE_CountQC,
    crispr_count_qc = ExploreDatasetSE_CrisprCountQC,
    proteomics = ExploreDatasetSE_Proteomics,
    stop("Unknown SE shape")
  )
  cls$new(se)
}
# nolint end
