# =============================================================================
# Multi DE: One contrast against another (Contrast Scatter tab) and a
# ProHits-Viz-style dot plot across contrasts (Dot Plot tab). Pure helpers on
# Multi DE records (a list with `seqAnno`: feature_id, log2Ratio, fdr, and for
# SAINTexpress avgAbd); the server files in inst/app only collect inputs.
# =============================================================================

# The columns of a record's seqAnno the plots use, one row per feature.
.multi_stats <- function(rec) {
  sa <- rec[["seqAnno"]]
  data.frame(
    feature_id = as.character(sa$feature_id),
    log2 = as.numeric(sa$log2Ratio),
    fdr = as.numeric(sa$fdr),
    # `abundance` (the column dictionary's name, and the .h5ad's), else SAINT's own avgAbd
    abundance = if ("abundance" %in% colnames(sa)) {
      as.numeric(sa$abundance)
    } else if ("avgAbd" %in% colnames(sa)) {
      as.numeric(sa$avgAbd)
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )[!is.na(sa$feature_id) & !duplicated(sa$feature_id), , drop = FALSE]
}

# Whether each value is significant: FDR at most `fdr` and |log2| at least `lfc`.
.multi_is_sig <- function(log2, fdr_values, fdr, lfc) {
  !is.na(log2) & !is.na(fdr_values) & fdr_values <= fdr & abs(log2) >= lfc
}

#' One contrast against another, per feature
#'
#' @param rec_x,rec_y Multi DE records (`seqAnno` with `feature_id`,
#'   `log2Ratio`, `fdr`).
#' @param fdr,lfc A feature is significant in a contrast with an FDR at most
#'   `fdr` and an absolute log2 ratio at least `lfc`.
#' @param keep_missing Keep features one contrast does not report (SAINT
#'   reports only the proteins seen with that bait), at 0 on that axis.
#' @param names_xy Names of the two contrasts, for the classes.
#' @return A data frame: `feature_id`, `x`, `y`, `fdr_x`, `fdr_y`, `missing`
#'   (`"x"`, `"y"` or `NA`), and `class` (a factor: Significant in both, X only,
#'   Y only, Neither). Features reported by neither contrast are left out.
#'   `attr(, "n_missing")` counts the features one contrast does not report,
#'   whether kept or not.
#' @noRd
multi_pair_table <- function(rec_x, rec_y, fdr = 0.05, lfc = 0, keep_missing = FALSE, names_xy = c("X", "Y")) {
  sx <- .multi_stats(rec_x)
  sy <- .multi_stats(rec_y)
  ids <- union(sx$feature_id, sy$feature_id)
  ix <- match(ids, sx$feature_id)
  iy <- match(ids, sy$feature_id)
  tab <- data.frame(
    feature_id = ids,
    x = sx$log2[ix],
    y = sy$log2[iy],
    fdr_x = sx$fdr[ix],
    fdr_y = sy$fdr[iy],
    stringsAsFactors = FALSE
  )
  tab <- tab[!(is.na(tab$x) & is.na(tab$y)), , drop = FALSE]
  tab$missing <- ifelse(is.na(tab$x), "x", ifelse(is.na(tab$y), "y", NA_character_))
  n_missing <- sum(!is.na(tab$missing))
  if (keep_missing) {
    tab$x[tab$missing %in% "x"] <- 0
    tab$y[tab$missing %in% "y"] <- 0
  } else {
    tab <- tab[is.na(tab$missing), , drop = FALSE]
  }
  sig_x <- .multi_is_sig(tab$x, tab$fdr_x, fdr, lfc) & !tab$missing %in% "x"
  sig_y <- .multi_is_sig(tab$y, tab$fdr_y, fdr, lfc) & !tab$missing %in% "y"
  # The same name twice (one contrast on both axes, or two with one label)
  # would give one class twice.
  if (identical(names_xy[[1]], names_xy[[2]])) {
    names_xy <- paste(names_xy, c("(x)", "(y)"))
  }
  levels <- c("Significant in both", paste(names_xy, "only"), "Neither")
  tab$class <- factor(
    ifelse(sig_x & sig_y, levels[1], ifelse(sig_x, levels[2], ifelse(sig_y, levels[3], levels[4]))),
    levels = levels
  )
  rownames(tab) <- NULL
  structure(tab, n_missing = n_missing)
}

# -log10 of FDRs, with 0 (common for SAINT's BFDR) taken as a tenth of the
# smallest FDR above 0, so it stays finite.
.multi_neg_log10_fdr <- function(fdr_values) {
  pos <- fdr_values[!is.na(fdr_values) & fdr_values > 0]
  floor <- if (length(pos)) min(pos) / 10 else 1e-10
  -log10(pmax(fdr_values, floor))
}

# The colours of the "Lower FDR" scale: an hcl palette (grDevices::hcl.colors()),
# from the least significant to the most (Plasma: yellow to dark purple), or
# the other way round.
.multi_fdr_colours <- function(palette = "Plasma", reverse = FALSE) {
  grDevices::hcl.colors(9, palette, rev = !reverse)
}

#' Scatter of one contrast against another
#'
#' @param tab From `multi_pair_table()`.
#' @param x_lab,y_lab Axis titles (the contrasts' labels).
#' @param colour_by `"class"` (significance class) or `"fdr"` (-log10 of the
#'   lower of the two FDRs).
#' @param labels Named character: Labels, named by `feature_id`, of the
#'   features to label.
#' @param point_size,alpha,text_size Plot settings.
#' @param max_overlaps Labels overlapping more than this many others are left
#'   out (ggrepel's `max.overlaps`).
#' @param class_colours Colours for the four classes, in order (both, x only,
#'   y only, neither).
#' @param fdr_palette,fdr_reverse The "Lower FDR" colours: an hcl palette
#'   name, drawn from the least significant to the most, or reversed.
#' @return A ggplot.
#' @noRd
multi_pair_scatter <- function(
  tab,
  x_lab,
  y_lab,
  colour_by = c("class", "fdr"),
  labels = NULL,
  point_size = 1.5,
  alpha = 0.7,
  text_size = 12,
  max_overlaps = Inf,
  class_colours = c("#7B3294", "#D95F02", "#1B9E77", "grey70"),
  fdr_palette = "Plasma",
  fdr_reverse = FALSE
) {
  colour_by <- match.arg(colour_by)
  both <- tab[is.na(tab$missing), , drop = FALSE]
  r <- function(method) {
    ok <- stats::complete.cases(both$x, both$y)
    # Fewer than three points, or a constant axis, has no correlation.
    if (sum(ok) < 3L || stats::sd(both$x[ok]) == 0 || stats::sd(both$y[ok]) == 0) {
      return(NA_real_)
    }
    stats::cor(both$x[ok], both$y[ok], method = method)
  }
  subtitle <- sprintf(
    "%d features. Pearson r = %.2f, Spearman \u03c1 = %.2f (features in both).",
    nrow(tab),
    r("pearson"),
    r("spearman")
  )
  n_missing <- attr(tab, "n_missing") %||% 0L
  if (n_missing > 0L) {
    kept <- any(!is.na(tab$missing))
    subtitle <- paste0(
      subtitle,
      "\n",
      n_missing,
      if (kept) " in one contrast only, drawn hollow on its axis." else " in one contrast only, left out."
    )
  }
  tab$min_fdr <- .multi_neg_log10_fdr(pmin(tab$fdr_x, tab$fdr_y, na.rm = TRUE))
  tab$shown <- ifelse(is.na(tab$missing), "In both", "In one only")
  p <- ggplot2::ggplot(tab, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey40", linetype = "dashed", linewidth = 0.3)
  # Not significant first, so significant points are drawn on top.
  tab <- tab[order(tab$class == "Neither", decreasing = TRUE), , drop = FALSE]
  if (colour_by == "class") {
    p <- p +
      ggplot2::geom_point(
        data = tab,
        ggplot2::aes(colour = .data$class, shape = .data$shown),
        size = point_size,
        alpha = alpha
      ) +
      ggplot2::scale_colour_manual(
        values = stats::setNames(class_colours, levels(tab$class)),
        drop = FALSE,
        name = NULL
      )
  } else {
    tab <- tab[order(tab$min_fdr), , drop = FALSE]
    p <- p +
      ggplot2::geom_point(
        data = tab,
        ggplot2::aes(colour = .data$min_fdr, shape = .data$shown),
        size = point_size,
        alpha = alpha
      ) +
      ggplot2::scale_colour_gradientn(name = "-log10 lower FDR", colours = .multi_fdr_colours(fdr_palette, fdr_reverse))
  }
  p <- p +
    ggplot2::scale_shape_manual(values = c("In both" = 16, "In one only" = 1), name = NULL, drop = TRUE) +
    ggplot2::labs(x = paste0(x_lab, "\nlog2 ratio"), y = paste0(y_lab, "\nlog2 ratio"), subtitle = subtitle) +
    ggprism::theme_prism(base_size = text_size) +
    # theme_prism() blanks legend titles; they say what colour and shape mean.
    ggplot2::theme(
      legend.position = "right",
      legend.title = ggplot2::element_text(size = text_size * 0.9, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = text_size * 0.8)
    )
  if (length(labels)) {
    lab <- tab[tab$feature_id %in% names(labels), , drop = FALSE]
    lab$label <- unname(labels[lab$feature_id])
    if (nrow(lab)) {
      p <- p +
        ggplot2::geom_point(data = lab, shape = 21, colour = "black", fill = NA, size = point_size + 1) +
        ggrepel::geom_label_repel(
          data = lab,
          ggplot2::aes(label = .data$label),
          size = text_size / ggplot2::.pt * 0.8,
          max.overlaps = max_overlaps,
          min.segment.length = 0
        )
    }
  }
  p
}

#' The contrast scatter, interactive: Hover shows each feature
#'
#' The same points as `multi_pair_scatter()` (class colours, hollow for a
#' feature in one contrast only, zero lines and the diagonal) as a plotly
#' widget, so that hovering over a point names the feature and gives both
#' contrasts' values.
#'
#' @inheritParams multi_pair_scatter
#' @param feature_labels Named character: Hover names by `feature_id`; the id is
#'   used where none is given.
#' @param width,height Widget size in pixels; `NULL` fills the container.
#' @return A plotly widget.
#' @noRd
multi_pair_plotly <- function(
  tab,
  x_lab,
  y_lab,
  colour_by = c("class", "fdr"),
  feature_labels = NULL,
  point_size = 1.5,
  alpha = 0.7,
  class_colours = c("#7B3294", "#D95F02", "#1B9E77", "grey70"),
  fdr_palette = "Plasma",
  fdr_reverse = FALSE,
  width = NULL,
  height = NULL
) {
  colour_by <- match.arg(colour_by)
  name <- if (is.null(feature_labels)) tab$feature_id else unname(feature_labels[tab$feature_id])
  name <- ifelse(is.na(name) | !nzchar(name), tab$feature_id, name)
  value <- function(v, f, side) {
    ifelse(
      !is.na(tab$missing) & tab$missing == side,
      "not reported",
      sprintf("%.3g (FDR %.3g)", v, f)
    )
  }
  tab$hover <- paste0(
    "<b>",
    name,
    "</b>",
    ifelse(name == tab$feature_id, "", paste0(" (", tab$feature_id, ")")),
    "<br>",
    x_lab,
    ": ",
    value(tab$x, tab$fdr_x, "x"),
    "<br>",
    y_lab,
    ": ",
    value(tab$y, tab$fdr_y, "y"),
    "<br>",
    tab$class
  )
  # Hollow for a feature in one contrast only, set per point, so the legend
  # lists the classes alone.
  tab$symbol <- ifelse(is.na(tab$missing), "circle", "circle-open")
  # As in the static plot: Not significant drawn first, significant on top.
  tab <- tab[order(tab$class == "Neither", decreasing = TRUE), , drop = FALSE]
  marker <- function(d, ...) list(size = 4 * point_size, opacity = alpha, symbol = d$symbol, ...)
  p <- plotly::plot_ly(width = width, height = height)
  if (colour_by == "class") {
    cols <- stats::setNames(class_colours, levels(tab$class))
    for (cl in levels(tab$class)) {
      d <- tab[tab$class == cl, , drop = FALSE]
      if (!nrow(d)) {
        next
      }
      p <- plotly::add_trace(
        p,
        type = "scatter",
        mode = "markers",
        x = d$x,
        y = d$y,
        name = cl,
        text = d$hover,
        hoverinfo = "text",
        marker = marker(d, color = cols[[cl]])
      )
    }
  } else {
    tab$neg_log10_fdr <- .multi_neg_log10_fdr(pmin(tab$fdr_x, tab$fdr_y, na.rm = TRUE))
    tab <- tab[order(tab$neg_log10_fdr), , drop = FALSE]
    # The static plot's scale
    fdr_cols <- .multi_fdr_colours(fdr_palette, fdr_reverse)
    p <- plotly::add_trace(
      p,
      type = "scatter",
      mode = "markers",
      x = tab$x,
      y = tab$y,
      name = "Features",
      text = tab$hover,
      hoverinfo = "text",
      showlegend = FALSE,
      marker = marker(
        tab,
        color = tab$neg_log10_fdr,
        colorscale = lapply(seq_along(fdr_cols), function(i) list((i - 1) / (length(fdr_cols) - 1), fdr_cols[[i]])),
        showscale = TRUE,
        colorbar = list(title = "-log10 lower FDR")
      )
    )
  }
  lims <- range(c(tab$x, tab$y), na.rm = TRUE)
  line <- function(x0, x1, y0, y1, dash) {
    list(
      type = "line",
      x0 = x0,
      x1 = x1,
      y0 = y0,
      y1 = y1,
      line = list(color = "grey", width = 1, dash = dash),
      layer = "below"
    )
  }
  plotly::layout(
    p,
    xaxis = list(title = paste(x_lab, "log2 ratio"), zeroline = FALSE),
    yaxis = list(title = paste(y_lab, "log2 ratio"), zeroline = FALSE),
    shapes = list(
      line(lims[1], lims[2], 0, 0, "solid"),
      line(0, 0, lims[1], lims[2], "solid"),
      line(lims[1], lims[2], lims[1], lims[2], "dash")
    )
  )
}

#' Whether every record has an abundance (SAINTexpress `avgAbd`)
#' @param results Named list of Multi DE records.
#' @noRd
multi_has_abundance <- function(results) {
  length(results) > 0L &&
    all(vapply(results, function(r) any(!is.na(.multi_stats(r)$abundance)), logical(1)))
}

#' The features to show in the dot plot: The top `n` of each contrast
#'
#' Within each contrast, features are ranked by FDR, then by the absolute log2
#' ratio (SAINT has no p-value, and its BFDR has many ties at 0).
#'
#' @param results Named list of Multi DE records.
#' @param n Features per contrast.
#' @param fdr Only features with an FDR at most `fdr` count; `NULL` for any.
#' @return Feature ids, in order of first appearance (union over contrasts).
#' @noRd
multi_dot_features <- function(results, n = 10L, fdr = NULL) {
  top <- lapply(results, function(r) {
    s <- .multi_stats(r)
    s <- s[!is.na(s$log2) & !is.na(s$fdr), , drop = FALSE]
    if (!is.null(fdr)) {
      s <- s[s$fdr <= fdr, , drop = FALSE]
    }
    s <- s[order(s$fdr, -abs(s$log2)), , drop = FALSE]
    utils::head(s$feature_id, n)
  })
  unique(unlist(top, use.names = FALSE))
}

#' The dot plot's table: One row per feature and contrast
#'
#' ProHits-Viz encoding (`prohits = TRUE`, for SAINTexpress): Fill is the
#' abundance (`avgAbd`, capped at `abundance_cap`), size the abundance relative
#' to the feature's highest across the contrasts shown, and the border the FDR
#' tier. prolfquapp runs SAINTexpress on log2 intensities, so `avgAbd` is log2
#' (workunit 355373: the bait runs' mean log2 intensity less about 14.3, r =
#' 0.991; negative values are common). The relative abundance is therefore
#' 2^(avgAbd - the feature's highest): 1 at the highest, 0.25 at a quarter of
#' it, whatever the constant. Otherwise fill is the log2 ratio, size -log10 FDR (0 taken as a tenth
#' of the smallest FDR above 0), and the border the FDR tier. A contrast that
#' does not report a feature has no dot.
#'
#' @param results Named list of Multi DE records, in the order shown.
#' @param features Feature ids, in the order shown.
#' @param prohits Use the ProHits-Viz encoding (needs `multi_has_abundance()`).
#' @param fdr_tiers Two FDR cut-offs, strictest first.
#' @param abundance_cap Highest abundance coloured; `NULL` for the 95th
#'   centile of those shown.
#' @return A data frame: `feature_id`, `contrast` (key), `log2`, `fdr`,
#'   `abundance`, `fill`, `size`, and `tier` (a factor).
#' @noRd
multi_dot_table <- function(results, features, prohits = TRUE, fdr_tiers = c(0.01, 0.05), abundance_cap = NULL) {
  fdr_tiers <- sort(fdr_tiers)
  rows <- lapply(names(results), function(k) {
    s <- .multi_stats(results[[k]])
    s <- s[match(features, s$feature_id), , drop = FALSE]
    s$feature_id <- features
    s$contrast <- k
    s
  })
  tab <- do.call(rbind, rows)
  tab <- tab[!is.na(tab$log2) | !is.na(tab$abundance), , drop = FALSE]
  tier_labels <- c(
    paste0("FDR \u2264 ", fdr_tiers[1]),
    paste0("FDR \u2264 ", fdr_tiers[2]),
    paste0("FDR > ", fdr_tiers[2])
  )
  tab$tier <- factor(
    ifelse(
      !is.na(tab$fdr) & tab$fdr <= fdr_tiers[1],
      tier_labels[1],
      ifelse(!is.na(tab$fdr) & tab$fdr <= fdr_tiers[2], tier_labels[2], tier_labels[3])
    ),
    levels = tier_labels
  )
  if (prohits) {
    cap <- abundance_cap %||% stats::quantile(tab$abundance, 0.95, na.rm = TRUE, names = FALSE)
    tab$fill <- pmin(tab$abundance, cap)
    feature_max <- stats::ave(tab$abundance, tab$feature_id, FUN = function(a) {
      if (all(is.na(a))) NA_real_ else max(a, na.rm = TRUE)
    })
    tab$size <- 2^(tab$abundance - feature_max)
  } else {
    tab$fill <- tab$log2
    tab$size <- .multi_neg_log10_fdr(tab$fdr)
  }
  rownames(tab) <- NULL
  tab
}

#' The order of features and contrasts in the dot plot
#'
#' @param tab From `multi_dot_table()`.
#' @param features,contrasts The order when not clustered.
#' @param cluster_rows,cluster_cols Cluster features / contrasts
#'   (hierarchical, Ward's method, on the fill values; missing as 0).
#' @return `list(features, contrasts)`.
#' @noRd
multi_dot_order <- function(tab, features, contrasts, cluster_rows = TRUE, cluster_cols = FALSE) {
  m <- matrix(0, nrow = length(features), ncol = length(contrasts), dimnames = list(features, contrasts))
  ok <- tab$feature_id %in% features & tab$contrast %in% contrasts & !is.na(tab$fill)
  m[cbind(tab$feature_id[ok], tab$contrast[ok])] <- tab$fill[ok]
  order_of <- function(x) {
    if (nrow(x) < 3L) {
      return(rownames(x))
    }
    rownames(x)[stats::hclust(stats::dist(x), method = "ward.D2")$order]
  }
  list(
    features = if (cluster_rows) order_of(m) else features,
    contrasts = if (cluster_cols) order_of(t(m)) else contrasts
  )
}

#' The dot plot
#'
#' @param tab From `multi_dot_table()`.
#' @param order From `multi_dot_order()`.
#' @param contrast_labels,feature_labels Display labels, named by key / id.
#' @param prohits The encoding `tab` was built with.
#' @param palette A sequential RColorBrewer palette (ProHits-Viz encoding).
#' @param max_size Largest dot.
#' @param text_size Base text size.
#' @param border Whether the border shows the FDR tier; without it, no border.
#' @param border_colours Border colours for FDR at most tier 1, at most tier 2,
#'   and above.
#' @param border_width Border width.
#' @param grid Grid lines: `"both"`, `"rows"` (one per feature), `"columns"`
#'   (one per contrast), or `"none"`.
#' @param grid_colour,grid_width Grid line colour and width.
#' @param ratio_colours Low, mid (0), and high colours of the log2 ratio fill
#'   (the encoding without abundance), diverging around 0.
#' @return A ggplot.
#' @noRd
multi_dot_plot <- function(
  tab,
  order,
  contrast_labels = NULL,
  feature_labels = NULL,
  prohits = TRUE,
  palette = "Blues",
  max_size = 6,
  text_size = 12,
  border = TRUE,
  border_colours = c("black", "grey45", "grey85"),
  border_width = 1,
  grid = c("both", "rows", "columns", "none"),
  grid_colour = "grey92",
  grid_width = 0.5,
  ratio_colours = c("#2166AC", "white", "#B2182B")
) {
  grid <- match.arg(grid)
  lab <- function(keys, map) {
    out <- if (is.null(map)) keys else unname(map[keys])
    ifelse(is.na(out) | !nzchar(out), keys, out)
  }
  tab$x <- factor(lab(tab$contrast, contrast_labels), levels = lab(order$contrasts, contrast_labels))
  tab$y <- factor(lab(tab$feature_id, feature_labels), levels = rev(unique(lab(order$features, feature_labels))))
  tab <- tab[!is.na(tab$x) & !is.na(tab$y), , drop = FALSE]
  p <- ggplot2::ggplot(tab, ggplot2::aes(x = .data$x, y = .data$y))
  if (border) {
    # The border is the FDR tier (BFDR for SAINTexpress).
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(fill = .data$fill, size = .data$size, colour = .data$tier),
        shape = 21,
        stroke = border_width
      ) +
      ggplot2::scale_colour_manual(
        values = stats::setNames(border_colours, levels(tab$tier)),
        name = "Border:\nFDR tier",
        drop = FALSE
      )
  } else {
    # A transparent border: colour = NA would drop the points.
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(fill = .data$fill, size = .data$size),
        shape = 21,
        stroke = 0,
        colour = "transparent"
      ) +
      ggplot2::guides(size = ggplot2::guide_legend(override.aes = list(fill = "grey50")))
  }
  if (prohits) {
    p <- p +
      ggplot2::scale_fill_distiller(palette = palette, direction = 1, name = "Abundance\n(log2 avgAbd)") +
      ggplot2::scale_size_area(max_size = max_size, limits = c(0, 1), name = "Relative\nabundance")
  } else {
    lim <- max(abs(tab$fill), na.rm = TRUE)
    p <- p +
      # Diverging around 0, as the sign of a log2 ratio matters.
      ggplot2::scale_fill_gradient2(
        low = ratio_colours[[1]],
        mid = ratio_colours[[2]],
        high = ratio_colours[[3]],
        midpoint = 0,
        limits = c(-lim, lim),
        name = "log2 ratio"
      ) +
      ggplot2::scale_size_area(max_size = max_size, name = "-log10 FDR")
  }
  line <- ggplot2::element_line(colour = grid_colour, linewidth = grid_width)
  p +
    ggplot2::labs(x = NULL, y = NULL) +
    ggprism::theme_prism(base_size = text_size, axis_text_angle = 45) +
    ggplot2::theme(
      legend.position = "right",
      legend.title = ggplot2::element_text(size = text_size * 0.9, face = "bold"),
      # Rows: A line per feature; columns: A line per contrast.
      panel.grid.major.y = if (grid %in% c("both", "rows")) line else ggplot2::element_blank(),
      panel.grid.major.x = if (grid %in% c("both", "columns")) line else ggplot2::element_blank()
    )
}
