#' Concrete subclass for CRISPR Mageck CountQC outputs
#'
#' Identical to [ExploreDatasetSE_CountQC] plus a sgRNA → gene mapping
#' parsed from the SE feature IDs, which are assumed to follow the
#' `GENE_<n>_<SEQUENCE>` convention.
#'
#' Inherits `.prep()` from [ExploreDatasetSE_CountQC] unchanged.
#'
#' @return An R6 class generator; `$new()` returns an
#'   `ExploreDatasetSE_CrisprCountQC` object.
#' @examples
#' library(SummarizedExperiment)
#' # Guide counts: 4 guides for each of 10 genes, named GENE_<n>_<SEQUENCE>
#' set.seed(1)
#' guides <- sprintf("GENE%d_%d_ACGTACGTACGT", rep(1:10, each = 4), rep(1:4, 10))
#' counts <- matrix(rpois(40 * 4, 50), nrow = 40, dimnames = list(guides, paste0("S", 1:4)))
#' samples <- S4Vectors::DataFrame(
#'   `Condition [Factor]` = rep(c("ctrl", "treated"), each = 2),
#'   row.names = colnames(counts),
#'   check.names = FALSE
#' )
#' se <- SummarizedExperiment(assays = list(counts = counts), colData = samples)
#' eds <- ExploreDatasetSE_CrisprCountQC$new(se)
#' eds
#' head(eds$sgrna_to_gene())
#' @export
ExploreDatasetSE_CrisprCountQC <- R6::R6Class(
  classname = "ExploreDatasetSE_CrisprCountQC",
  inherit = ExploreDatasetSE_CountQC,

  private = list(
    .build_config = function(se) {
      cfg <- super$.build_config(se)
      cfg$data_type <- "CrisprCountQC"
      cfg$feature_id_kind <- "guide"
      rn <- rownames(se) %||% character()
      # The gene of each guide: from the counting step's gene column where it
      # names one, else parsed from the guide id (guide_genes(), R/feature_ids.R).
      rd <- as.data.frame(SummarizedExperiment::rowData(se))
      gene_col <- intersect(c("Gene", "gene", "gene_name"), colnames(rd))[1]
      given <- if (!is.na(gene_col)) rd[[gene_col]]
      cfg$sgrna_to_gene <- setNames(guide_genes(rn, given), rn)
      cfg
    }
    # .prep() inherited from _CountQC unchanged
  )
)
