# =============================================================================
# Imputed estimates and the detection limit (prolfqua lm_impute)
#
# prolfquapp >= 2.11 fits `lm_impute`: For a protein missing from a whole
# group, the missing runs are filled with a detection limit (LOD), the
# variance is borrowed from the fitted proteins, and the model is refitted.
# What happens to measured values below the LOD depends on the prolfqua
# version (raised to it before 1.17.1, unchanged since), so nothing here says
# either. The DE table's `estimate_type` says which rows ("observed" or
# "lod_imputed"); `modelName` is "lm_impute" on every row. Older prolfqua named
# the model per row instead ("Linear_Model_moderated" /
# "Imputed_Mean_moderated").
#
# The LOD shown is the one the model used: The value a file stores (supplied
# to build_explore_h5ad(), or the `build_model` step's `lod` in the analysis
# record prolfquapp >= 2.13 writes next to its results), else computed with
# prolfqua 1.8's rule (`.lod_from_group_stats()`, prob = 0.5), the rule of
# prolfquapp 2.11-2.12. prolfqua 1.14 changed the rule, so a computed LOD is
# right only for those versions. prolfqua's `imputedData` assay is never
# plotted as what the model used.
# =============================================================================

#' Which rows of a DE table are imputed estimates
#'
#' @param de A DE table, as `eds$de()` returns it.
#' @return Logical, one per row: `estimate_type` other than `"observed"` when
#'   the table has that column (prolfqua >= 2.11), else a `modelName` that does
#'   not start with "Linear" (older prolfqua); all `FALSE` with neither.
#' @noRd
de_is_imputed <- function(de) {
  if ("estimate_type" %in% colnames(de)) {
    et <- as.character(de$estimate_type)
    return(!is.na(et) & et != "observed")
  }
  if ("modelName" %in% colnames(de)) {
    return(!grepl("^Linear", as.character(de$modelName)))
  }
  rep(FALSE, nrow(de))
}

#' Does a DE table say which rows are imputed?
#' @param de A DE table.
#' @return `TRUE` when it has `estimate_type` or `modelName`.
#' @noRd
de_has_imputation_flag <- function(de) {
  any(c("estimate_type", "modelName") %in% colnames(de))
}

#' Readable `estimate_type`, for the DE table
#' @param x `estimate_type` values.
#' @return "Measured" for "observed", "Imputed at detection limit" for
#'   "lod_imputed"; other values as they are, `NA` stays `NA`.
#' @noRd
de_estimate_label <- function(x) {
  x <- as.character(x)
  out <- x
  out[x %in% "observed"] <- "Measured"
  out[x %in% "lod_imputed"] <- "Imputed at detection limit"
  out
}

#' Detection limit, as prolfqua 1.8 computes it
#'
#' The rule of prolfquapp 2.11-2.12 (prolfqua 1.8); prolfqua 1.14 changed it.
#' Per feature and group: the number of measured runs, the number of runs,
#' and the mean of the measured values. Of the cells measured in at least one
#' run but not all (or in exactly one), those with the fewest measured runs
#' are kept; the LOD is the `prob` quantile of their means. Without such
#' cells, the smallest mean of any measured cell. This is
#' `prolfqua:::.lod_from_group_stats()` on `summarize_stats_factors()`.
#'
#' @param values Features x samples matrix on the model's scale
#'   (`transformedData`), `NA` where not measured.
#' @param groups The model's group of each sample (column), e.g. `G_`.
#' @param prob Quantile; prolfqua's default 0.5.
#' @return One number, or `NA` when nothing is measured.
#' @noRd
detection_limit_lod <- function(values, groups, prob = 0.5) {
  values <- as.matrix(values)
  groups <- as.character(groups)
  stopifnot(length(groups) == ncol(values))
  keep <- !is.na(groups)
  values <- values[, keep, drop = FALSE]
  groups <- groups[keep]
  lv <- unique(groups)
  if (!length(lv) || !nrow(values)) {
    return(NA_real_)
  }
  measured <- !is.na(values)
  per_group <- function(f) do.call(cbind, lapply(lv, function(g) f(groups == g)))
  nr_measured <- per_group(function(s) rowSums(measured[, s, drop = FALSE]))
  nr_runs <- per_group(function(s) rep(sum(s), nrow(values)))
  sums <- per_group(function(s) rowSums(values[, s, drop = FALSE], na.rm = TRUE))
  means <- sums / nr_measured
  is_measured <- nr_measured > 0
  partial <- is_measured & (nr_measured == 1 | nr_measured < nr_runs)
  if (!any(partial)) {
    return(if (any(is_measured)) min(means[is_measured]) else NA_real_)
  }
  fewest <- partial & nr_measured == min(nr_measured[partial])
  unname(stats::quantile(means[fewest], probs = prob, na.rm = TRUE))
}

# Where a detection limit came from (uns$de[<slot>]$detection_limit_source).
LOD_SOURCE_SUPPLIED <- "supplied"
LOD_SOURCE_COMPUTED <- "computed (prolfqua 1.8 rule)"

# The contrast whose LOD a dataset shows: `contrast` when it has imputed
# estimates, else the first contrast that has; NULL when none has.
.eds_lod_contrast <- function(eds, contrast = NULL) {
  if (!identical(eds$omics_class(), "proteomics") || !eds$has_de()) {
    return(NULL)
  }
  cns <- eds$contrasts()
  cns <- c(intersect(contrast, cns), setdiff(cns, contrast))
  for (cn in cns) {
    if (eds$has_imputed(cn)) {
      return(cn)
    }
  }
  NULL
}

#' The detection limit to show for a dataset
#'
#' prolfqua fits all contrasts of a DEA in one model, so they share one LOD.
#' Taken from `contrast` when it has imputed estimates, else from the first
#' contrast that has.
#' @param eds An `ExploreDataset`.
#' @param contrast The selected contrast, or `NULL`.
#' @return The LOD, or `NA` when no contrast has imputed estimates.
#' @noRd
eds_detection_limit <- function(eds, contrast = NULL) {
  cn <- .eds_lod_contrast(eds, contrast)
  if (is.null(cn)) NA_real_ else eds$detection_limit(cn)
}

#' Where the detection limit shown for a dataset came from
#' @inheritParams eds_detection_limit
#' @return `"supplied"`, `"computed (prolfqua 1.8 rule)"`, or `NA`.
#' @noRd
eds_detection_limit_source <- function(eds, contrast = NULL) {
  cn <- .eds_lod_contrast(eds, contrast)
  if (is.null(cn)) NA_character_ else eds$detection_limit_source(cn)
}

#' Tooltip of the "Show detection limit" toggle
#' @param lod The detection limit, or `NA`.
#' @param source Where it came from (`eds_detection_limit_source()`).
#' @return One string.
#' @noRd
lod_tooltip <- function(lod, source) {
  if (is.na(lod)) {
    return("The detection limit could not be computed for this dataset.")
  }
  from <- switch(
    source %||% NA_character_,
    supplied = "as the analysis recorded it",
    "computed (prolfqua 1.8 rule)" = "computed by exploreDE with prolfqua 1.8's rule (prolfquapp 2.11\u20132.12)",
    if (is.na(source)) "" else source
  )
  paste0(
    "Detection limit ",
    format(round(lod, 3), nsmall = 3),
    if (nzchar(from)) paste0(", ", from),
    ": The value the model used for runs without a measurement."
  )
}

# ---- prolfquapp analysis record --------------------------------------------------

#' The detection limit a prolfquapp analysis recorded
#'
#' prolfquapp >= 2.13 writes `DE_<wu>_analysis_record.json` next to its
#' results. The `build_model` step's `args$lod` is the LOD the model used, on
#' the `transformedData` scale (`args$lod_spread` its spread, prolfqua >= 1.20).
#'
#' @param dir The results directory.
#' @return `list(value, lod_spread, file)` from the last `build_model` step with
#'   a number as `lod`, or `NULL`: No record (prolfquapp <= 2.12), several
#'   records, an unreadable one, or no such step.
#' @noRd
prolfquapp_record_lod <- function(dir) {
  files <- list.files(dir, pattern = "^DE_.*_analysis_record\\.json$", full.names = TRUE)
  if (length(files) != 1L) {
    return(NULL)
  }
  rec <- tryCatch(jsonlite::read_json(files, simplifyVector = FALSE), error = function(e) NULL)
  steps <- Filter(.is_lod_step, if (is.list(rec$steps)) rec$steps)
  if (!length(steps)) {
    return(NULL)
  }
  args <- steps[[length(steps)]]$args
  list(
    value = as.numeric(args$lod),
    lod_spread = if (.one_finite_number(args$lod_spread)) as.numeric(args$lod_spread) else NA_real_,
    file = basename(files)
  )
}

.one_finite_number <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)

# A `build_model` step of the analysis record that recorded a detection limit.
.is_lod_step <- function(step) {
  is.list(step) && identical(step$call, "build_model") && .one_finite_number(step$args$lod)
}

# The directory next to a local file or directory `path`, or NULL for a link
# or anything not on disk.
.local_dir_of <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || grepl("^[A-Za-z][A-Za-z0-9+.-]*://", path)) {
    return(NULL)
  }
  dir <- if (dir.exists(path)) path else dirname(path)
  if (dir.exists(dir)) dir
}

#' Add the recorded detection limit to a prolfquapp SummarizedExperiment
#'
#' When the SE was read from `path` (a local `SummarizedExperiment.rds` or
#' `AnnData.h5ad`) and an analysis record sits next to it, its LOD goes into
#' `metadata(se)$exploreDE_detection_limit`, where the proteomics backend
#' takes it as a supplied detection limit.
#' @param se The SE.
#' @param path Where it was read from; links and anything not a local file or
#'   directory leave `se` as it is.
#' @return `se`.
#' @noRd
se_with_prolfquapp_record_lod <- function(se, path) {
  dir <- .local_dir_of(path)
  if (is.null(dir) || !any(grepl("^constrast_", names(SummarizedExperiment::rowData(se))))) {
    return(se)
  }
  lod <- prolfquapp_record_lod(dir)
  if (!is.null(lod)) {
    S4Vectors::metadata(se)$exploreDE_detection_limit <- c(lod, source = LOD_SOURCE_SUPPLIED)
  }
  se
}

# ---- boxplots -----------------------------------------------------------------

#' Boxplot points with the detection limit
#'
#' The melted boxplot table with each run's state against the LOD: measured,
#' measured below the LOD, or missing (not quantified). Missing runs get the
#' LOD as their value, so that every point layer drawn from this table (the
#' measured points, the hollow missing ones, and the marks on those below the
#' LOD) shares one beeswarm layout.
#'
#' @param melt The melted boxplot table (one row per run and feature).
#' @param lod The detection limit.
#' @param value Column of `melt` holding the plotted values.
#' @return `melt` with `value` filled at the LOD where missing, and columns
#'   `.lod_state`, `.lod_missing` (alpha 1 for missing runs, else 0), and
#'   `.lod_below` (alpha 1 for runs measured below the LOD, else 0).
#' @noRd
lod_plot_data <- function(melt, lod, value = "Counts") {
  v <- melt[[value]]
  missing <- is.na(v)
  below <- !missing & v < lod
  melt$.lod_state <- ifelse(missing, "missing", ifelse(below, "below", "measured"))
  melt[[value]][missing] <- lod
  melt$.lod_missing <- as.numeric(missing)
  melt$.lod_below <- as.numeric(below)
  melt
}

#' "x/n" runs quantified under each group of each feature
#'
#' "Quantified", not "detected": prolfquapp also drops quantities it was given
#' (e.g. Spectronaut precursor quantities below 4), so a missing run may
#' have been seen.
#'
#' @param pts `lod_plot_data()` output.
#' @param group_col The x-axis factor column.
#' @param lod The detection limit.
#' @param value Column of plotted values.
#' @param fixed_y `TRUE` when all panels share one y-axis: The labels then sit
#'   at one height below every panel's data.
#' @return Data frame: `Feature`, `group_col`, `.lod_label` ("x/n"), and
#'   `.lod_y`, below the lowest value (or the LOD) of the panel.
#' @noRd
lod_quantified_labels <- function(pts, group_col, lod, value = "Counts", fixed_y = FALSE) {
  cell <- paste(as.integer(pts$Feature), as.integer(pts[[group_col]]), sep = ":")
  first <- !duplicated(cell)
  n <- tapply(rep(1L, nrow(pts)), cell, sum)
  x <- tapply(pts$.lod_state != "missing", cell, sum)
  lab <- pts[first, c("Feature", group_col), drop = FALSE]
  key <- cell[first]
  lab$.lod_label <- paste0(x[key], "/", n[key])
  y_of <- function(v) {
    lo <- min(c(v, lod), na.rm = TRUE)
    hi <- max(c(v, lod), na.rm = TRUE)
    span <- if (hi > lo) hi - lo else max(abs(lo), 1)
    lo - 0.12 * span
  }
  if (fixed_y) {
    lab$.lod_y <- y_of(pts[[value]])
  } else {
    y <- vapply(split(pts[[value]], pts$Feature, drop = TRUE), y_of, numeric(1))
    lab$.lod_y <- unname(y[as.character(lab$Feature)])
  }
  rownames(lab) <- NULL
  lab
}

#' Whether the boxplot crosses runs measured below the detection limit
#'
#' Only for a limit exploreDE computed with prolfqua 1.8's rule, where the
#' model raised those runs to the limit (see `lod_layers()`).
#'
#' @param source `eds_detection_limit_source()`.
#' @return `TRUE` or `FALSE`.
#' @noRd
lod_marks_below <- function(source) {
  identical(source, LOD_SOURCE_COMPUTED)
}

#' Layers that show the detection limit on a boxplot
#'
#' A dashed line at the LOD labelled "Detection limit", each run not quantified
#' as a hollow point at the LOD, and "x/n" quantified runs under each group.
#' With `mark_below`, a cross on each run measured below the LOD too. Only a
#' limit exploreDE computed with prolfqua 1.8's rule (prolfquapp 2.11-2.12) is
#' drawn so: That prolfqua raised such runs to the limit, so the cross marks a
#' value the model did not use. A supplied or recorded limit comes from newer
#' prolfqua (>= 1.17.1), which uses those values as measured, so they are
#' ordinary points, and the line already shows them below it
#' (`lod_marks_below()`). The
#' point layers take the same beeswarm settings and data as the plot's own
#' points (draw those from `pts` too), so they land on the same positions.
#'
#' @param pts `lod_plot_data()` output.
#' @param lod The detection limit.
#' @param group_col The x-axis (and fill) factor column.
#' @param shape_col The shape factor column, or `NULL`.
#' @param size,cex,stroke The plot's point size, beeswarm spacing, and border.
#' @param text_size Base font size of the plot (pt).
#' @param family Font family.
#' @param fixed_y Whether the panels share one y-axis.
#' @param mark_below Whether to cross the runs measured below the LOD
#'   (`lod_marks_below()`).
#' @return A list of ggplot2 components, to add with `+`.
#' @noRd
lod_layers <- function(
  pts,
  lod,
  group_col,
  shape_col = NULL,
  size = 2,
  cex = 1,
  stroke = 0.5,
  text_size = 11,
  family = "",
  fixed_y = FALSE,
  mark_below = TRUE
) {
  txt <- 0.7 * text_size / ggplot2::.pt
  point_aes <- function(alpha_col) {
    if (is.null(shape_col)) {
      ggplot2::aes(fill = .data[[group_col]], alpha = .data[[alpha_col]])
    } else {
      ggplot2::aes(fill = .data[[group_col]], shape = .data[[shape_col]], alpha = .data[[alpha_col]])
    }
  }
  swarm <- function(alpha_col, ...) {
    ggbeeswarm::geom_beeswarm(
      data = pts,
      mapping = point_aes(alpha_col),
      size = size,
      cex = cex,
      method = "swarm",
      corral = "none",
      corral.width = 0.9,
      show.legend = FALSE,
      ...
    )
  }
  labels <- lod_quantified_labels(pts, group_col, lod, fixed_y = fixed_y)
  list(
    ggplot2::geom_hline(yintercept = lod, linetype = "dashed", colour = "grey30", linewidth = 0.5),
    ggplot2::annotate(
      "text",
      x = Inf,
      y = lod,
      label = "Detection limit",
      hjust = 1.05,
      vjust = -0.5,
      size = txt,
      colour = "grey30",
      family = family
    ),
    # Missing runs: hollow points at the LOD (shape 21 unless a shape factor sets it).
    if (is.null(shape_col)) {
      swarm(".lod_missing", shape = 21, fill = "white", colour = "black", stroke = stroke)
    } else {
      swarm(".lod_missing", fill = "white", colour = "black", stroke = stroke)
    },
    # Runs measured below the LOD: a cross, where the model did not use them.
    if (mark_below) swarm(".lod_below", shape = 4, colour = "black", stroke = max(stroke, 0.8)),
    ggplot2::geom_text(
      data = labels,
      mapping = ggplot2::aes(x = .data[[group_col]], y = .data$.lod_y, label = .data$.lod_label),
      inherit.aes = FALSE,
      size = txt,
      family = family
    ),
    ggplot2::scale_alpha_identity(),
    ggplot2::labs(
      caption = paste0(
        "Dashed line: Detection limit (",
        format(round(lod, 3), nsmall = 3),
        "): The value the model used\nfor runs without a measurement.\n",
        "Hollow points: Not quantified, shown at the limit.\n",
        if (mark_below) "Crosses: Measured below the limit.\n",
        "Below each group: Runs quantified."
      )
    )
  )
}

#' Can the detection limit be drawn on this boxplot?
#'
#' Only on the scale it was computed on: The assay it came from (already log2,
#' so the boxplot's log2 switch leaves it as it is), without Z-scores or batch
#' correction.
#' @param assay The plotted assay.
#' @param lod_assay The assay the LOD is on.
#' @param z_score,batch The boxplot's settings.
#' @return `TRUE` or `FALSE`.
#' @noRd
lod_applicable <- function(assay, lod_assay, z_score = FALSE, batch = "None") {
  isTRUE(identical(assay, lod_assay)) &&
    !isTRUE(z_score) &&
    (is.null(batch) || batch %in% c("", "None"))
}
