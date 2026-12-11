# -----------------------------------------------------------------------------
# Multi DE Contrast Scatter and Dot Plot helpers (R/multi_contrast_plots.R), on
# synthetic records: SAINT-like (avgAbd, BFDR with ties at 0, no p-value) and
# RNA-seq-like (no abundance).
# -----------------------------------------------------------------------------

rec_of <- function(ids, log2, fdr, abd = NULL) {
  sa <- data.frame(feature_id = ids, log2Ratio = log2, fdr = fdr, pValue = NA_real_)
  if (!is.null(abd)) {
    sa$avgAbd <- abd
  }
  list(seqAnno = sa)
}

test_that("the interactive scatter names each feature on hover, with both values", {
  a <- rec_of(c("p1", "p2", "p3", "p4"), c(2, -1, 0.1, 3), c(0, 0.01, 0.5, 0.2))
  b <- rec_of(c("p1", "p2", "p3", "p5"), c(1.5, 0.2, -2, 1), c(0.001, 0.9, 0.04, 0))
  tab <- multi_pair_table(a, b, keep_missing = TRUE, names_xy = c("A", "B"))
  for (by in c("class", "fdr")) {
    w <- multi_pair_plotly(tab, "A", "B", colour_by = by, feature_labels = c(p1 = "GeneOne", p2 = ""))
    expect_s3_class(w, "plotly")
    built <- plotly::plotly_build(w)$x
    hover <- unlist(lapply(built$data, `[[`, "text"))
    expect_length(hover, 5L)
    # The label and the id; the id alone where there is no label
    expect_true(any(grepl(
      "^<b>GeneOne</b> \\(p1\\)<br>A: 2 \\(FDR 0\\)<br>B: 1.5 \\(FDR 0.001\\)<br>Significant in both$",
      hover
    )))
    expect_true(any(grepl("^<b>p2</b><br>", hover)))
    # A feature one contrast does not report says so, not 0
    expect_true(any(grepl("<b>p4</b><br>A: 3 \\(FDR 0.2\\)<br>B: not reported", hover)))
    expect_true(any(grepl("<b>p5</b><br>A: not reported<br>B: 1", hover)))
    expect_length(built$layout$shapes, 3L) # zero lines and the diagonal
    # One point per feature; hollow for those in one contrast only
    expect_identical(sum(lengths(lapply(built$data, `[[`, "x"))), 5L)
    symbols <- unlist(lapply(built$data, function(t) t$marker$symbol))
    expect_identical(sort(symbols), sort(c("circle", "circle", "circle", "circle-open", "circle-open")))
    if (by == "class") {
      expect_setequal(vapply(built$data, `[[`, "", "name"), levels(tab$class))
    }
  }
})

test_that("a contrast without raw p-values is judged on its FDR under Raw", {
  saint <- rec_of(c("p1", "p2"), c(1, 2), c(0.01, 0.2))
  limma <- list(
    seqAnno = data.frame(feature_id = c("p1", "p2"), log2Ratio = 1, pValue = c(0.001, 0.3), fdr = c(0.01, 0.5))
  )
  expect_false(multi_record_has_pvalue(saint))
  expect_true(multi_record_has_pvalue(limma))
  expect_false(multi_record_has_pvalue(list(seqAnno = data.frame(feature_id = "p1", fdr = 0.1))))
  expect_identical(multi_raw_or_fdr(saint$seqAnno), c(0.01, 0.2))
  expect_identical(multi_raw_or_fdr(limma$seqAnno), c(0.001, 0.3))
})

test_that("two contrasts are matched per feature, with significance classes", {
  a <- rec_of(c("p1", "p2", "p3", "p4"), c(2, -1, 0.1, 3), c(0, 0.01, 0.5, 0.2))
  b <- rec_of(c("p1", "p2", "p3", "p5"), c(1.5, 0.2, -2, 1), c(0.001, 0.9, 0.04, 0))
  tab <- multi_pair_table(a, b, fdr = 0.05, names_xy = c("A", "B"))
  expect_identical(tab$feature_id, c("p1", "p2", "p3"))
  expect_identical(as.character(tab$class), c("Significant in both", "A only", "B only"))
  expect_identical(attr(tab, "n_missing"), 2L)
  expect_identical(levels(tab$class), c("Significant in both", "A only", "B only", "Neither"))

  # Kept on the axis: p4 at y = 0, p5 at x = 0, and never significant there
  kept <- multi_pair_table(a, b, fdr = 0.05, keep_missing = TRUE, names_xy = c("A", "B"))
  expect_setequal(kept$feature_id, paste0("p", 1:5))
  p4 <- kept[kept$feature_id == "p4", ]
  expect_identical(c(p4$x, p4$y, p4$missing), c(3, 0, "y"))
  p5 <- kept[kept$feature_id == "p5", ]
  expect_identical(c(p5$x, p5$missing, as.character(p5$class)), c(0, "x", "B only"))
  expect_identical(attr(kept, "n_missing"), 2L)

  # One name on both axes still gives four classes
  same <- multi_pair_table(a, a, names_xy = c("A", "A"))
  expect_identical(levels(same$class), c("Significant in both", "A (x) only", "A (y) only", "Neither"))

  # A log2 cut-off as well
  lfc <- multi_pair_table(a, b, fdr = 0.05, lfc = 1.8, names_xy = c("A", "B"))
  expect_identical(as.character(lfc$class), c("A only", "Neither", "B only"))
})

test_that("the scatter takes its class colours and FDR palette, static and interactive alike", {
  a <- rec_of(c("p1", "p2", "p3", "p4"), c(2, -1, 0.1, 3), c(0, 0.01, 0.5, 0.2))
  b <- rec_of(c("p1", "p2", "p3", "p4"), c(1.5, 0.2, -2, 1), c(0.001, 0.9, 0.04, 0.6))
  tab <- multi_pair_table(a, b, names_xy = c("A", "B"))
  cols <- c("#111111", "#222222", "#333333", "#444444")
  # p1 both, p2 A only, p3 B only, p4 neither
  built <- ggplot2::ggplot_build(multi_pair_scatter(tab, "A", "B", class_colours = cols))
  points <- built$data[[4]]
  expect_setequal(points$colour, cols)
  expect_identical(
    unname(stats::setNames(points$colour, built$plot$layers[[4]]$data$feature_id)[c("p1", "p2", "p3", "p4")]),
    cols
  )
  w <- plotly::plotly_build(multi_pair_plotly(tab, "A", "B", class_colours = cols))$x
  expect_setequal(vapply(w$data, function(t) t$marker$color, ""), cols)

  # Lower FDR: the palette from the least significant to the most, or reversed
  expect_identical(.multi_fdr_colours("Blues"), rev(grDevices::hcl.colors(9, "Blues")))
  expect_identical(.multi_fdr_colours("Blues", reverse = TRUE), grDevices::hcl.colors(9, "Blues"))
  fdr_plot <- function(...) multi_pair_scatter(tab, "A", "B", colour_by = "fdr", ...)
  scale_cols <- function(p) ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")$palette(c(0, 1))
  expect_false(identical(scale_cols(fdr_plot(fdr_palette = "Blues")), scale_cols(fdr_plot(fdr_palette = "Reds"))))
  expect_identical(
    scale_cols(fdr_plot(fdr_palette = "Reds", fdr_reverse = TRUE)),
    rev(scale_cols(fdr_plot(fdr_palette = "Reds")))
  )
  scale <- plotly::plotly_build(multi_pair_plotly(tab, "A", "B", colour_by = "fdr", fdr_palette = "Greens"))$x
  expect_identical(
    vapply(scale$data[[1]]$marker$colorscale, `[[`, "", 2),
    .multi_fdr_colours("Greens")
  )
})

test_that("the scatter builds, with labels and either colouring", {
  set.seed(1)
  ids <- sprintf("p%02d", 1:40)
  a <- rec_of(ids, stats::rnorm(40), c(0, 0, stats::runif(38)))
  b <- rec_of(ids[-1], stats::rnorm(39), stats::runif(39))
  tab <- multi_pair_table(a, b, keep_missing = TRUE)
  for (by in c("class", "fdr")) {
    p <- multi_pair_scatter(tab, "A", "B", colour_by = by, labels = c(p02 = "Gene2", p01 = "Gene1"))
    expect_s3_class(p, "ggplot")
    expect_no_warning(ggplot2::ggplot_build(p))
  }
  expect_match(p$labels$subtitle, "1 in one contrast only, drawn hollow", fixed = TRUE)
  # Labels overlapping more than max_overlaps others are left out by ggrepel
  repel <- function(p) Filter(function(l) inherits(l$geom, "GeomLabelRepel"), p$layers)[[1]]
  expect_identical(repel(p)$geom_params$max.overlaps, Inf)
  p10 <- multi_pair_scatter(tab, "A", "B", labels = c(p02 = "Gene2"), max_overlaps = 10)
  expect_identical(repel(p10)$geom_params$max.overlaps, 10)
  expect_match(
    multi_pair_scatter(multi_pair_table(a, b), "A", "B")$labels$subtitle,
    "left out",
    fixed = TRUE
  )
})

test_that("FDRs of 0 give a finite -log10", {
  v <- .multi_neg_log10_fdr(c(0, 0.01, 0.1, NA))
  expect_identical(v[1], 3)
  expect_true(all(is.finite(v[1:3])))
  expect_true(is.na(v[4]))
})

saint_results <- function() {
  ids <- sprintf("p%d", 1:6)
  list(
    bait1 = rec_of(ids, c(3, 2, 1, 0.5, -1, 0.2), c(0, 0, 0.02, 0.3, 0.9, 0.5), c(10, 8, 4, 2, 1, 0.5)),
    bait2 = rec_of(ids[1:5], c(1, 3, 0.1, 2, 0), c(0.04, 0, 0.6, 0.001, 1), c(5, 16, 1, 6, 0.2))
  )
}

test_that("the dot plot's features are the top of each contrast", {
  res <- saint_results()
  # bait1: p1, p2 (FDR 0, larger log2 first); bait2: p2, p4
  expect_identical(multi_dot_features(res, n = 2), c("p1", "p2", "p4"))
  expect_identical(multi_dot_features(res, n = 10, fdr = 0.01), c("p1", "p2", "p4"))
  expect_true(multi_has_abundance(res))
  rna <- list(a = rec_of("g1", 1, 0.1), b = rec_of("g1", 2, 0.2))
  expect_false(multi_has_abundance(rna))
})

test_that("ProHits-Viz encoding: abundance, relative abundance, FDR tiers", {
  res <- saint_results()
  tab <- multi_dot_table(res, c("p1", "p2", "p6"), prohits = TRUE, abundance_cap = 12)
  # p6 is not in bait2: no dot
  expect_identical(nrow(tab), 5L)
  p2 <- tab[tab$feature_id == "p2", ]
  expect_identical(p2$fill, c(8, 12)) # 16 capped at 12
  expect_identical(p2$size, c(2^-8, 1)) # log2: 2^(8 - 16), 2^(16 - 16)
  expect_true(all(stats::aggregate(size ~ feature_id, tab, max)$size == 1))
  expect_identical(
    as.character(tab$tier[tab$feature_id == "p1"]),
    c("FDR \u2264 0.01", "FDR \u2264 0.05")
  )
  expect_identical(levels(tab$tier), c("FDR \u2264 0.01", "FDR \u2264 0.05", "FDR > 0.05"))
})

test_that("effect-size encoding: log2 fill, -log10 FDR size", {
  res <- saint_results()
  tab <- multi_dot_table(res, c("p1", "p3"), prohits = FALSE)
  expect_identical(tab$fill, c(3, 1, 1, 0.1))
  expect_true(all(is.finite(tab$size)))
  expect_gt(tab$size[1], tab$size[3]) # FDR 0 above 0.02
})

test_that("features and contrasts are ordered as given, or clustered", {
  res <- saint_results()
  feats <- sprintf("p%d", 1:5)
  tab <- multi_dot_table(res, feats)
  same <- multi_dot_order(tab, feats, names(res), cluster_rows = FALSE)
  expect_identical(same, list(features = feats, contrasts = names(res)))
  clustered <- multi_dot_order(tab, feats, names(res), cluster_rows = TRUE, cluster_cols = TRUE)
  expect_setequal(clustered$features, feats)
  # Two contrasts are too few to cluster: Their order stays
  expect_identical(clustered$contrasts, names(res))
  expect_identical(multi_dot_order(tab, feats[1:2], names(res))$features, feats[1:2])
})

test_that("the dot plot builds in both encodings, with labels", {
  res <- saint_results()
  feats <- sprintf("p%d", 1:6)
  for (prohits in c(TRUE, FALSE)) {
    tab <- multi_dot_table(res, feats, prohits = prohits)
    ord <- multi_dot_order(tab, feats, names(res))
    p <- multi_dot_plot(
      tab,
      ord,
      contrast_labels = c(bait1 = "Bait 1", bait2 = "Bait 2"),
      feature_labels = stats::setNames(c(paste0("G", 1:5), ""), feats),
      prohits = prohits
    )
    expect_s3_class(p, "ggplot")
    expect_no_warning(b <- ggplot2::ggplot_build(p))
    expect_identical(levels(p$data$x), c("Bait 1", "Bait 2"))
    # An empty label falls back to the feature id
    expect_setequal(as.character(p$data$y), c(paste0("G", 1:5), "p6"))
    expect_identical(p$theme$legend.title$face, "bold")
  }
})

test_that("the dot plot's border, grid lines, and log2 ratio colours can be set", {
  res <- saint_results()
  feats <- sprintf("p%d", 1:6)
  tab <- multi_dot_table(res, feats)
  ord <- multi_dot_order(tab, feats, names(res))
  layer_data <- function(p) ggplot2::ggplot_build(p)$data[[1]]

  # Default: The border is the FDR tier, black / grey45 / grey85, width 1
  d <- layer_data(multi_dot_plot(tab, ord))
  expect_true(all(d$colour %in% c("black", "grey45", "grey85")))
  expect_identical(unique(d$stroke), 1)
  expect_identical(as.vector(table(factor(d$colour, c("black", "grey45", "grey85")))), as.vector(table(tab$tier)))

  # Own colours and width, or none
  d2 <- layer_data(multi_dot_plot(tab, ord, border_colours = c("#FF0000", "#00FF00", "#0000FF"), border_width = 2))
  expect_true(all(d2$colour %in% c("#FF0000", "#00FF00", "#0000FF")))
  expect_identical(unique(d2$stroke), 2)
  p_off <- multi_dot_plot(tab, ord, border = FALSE)
  expect_no_warning(off <- layer_data(p_off))
  expect_identical(nrow(off), nrow(d)) # every dot still drawn
  expect_true(all(off$colour == "transparent"))
  expect_false("colour" %in% vapply(p_off$scales$scales, function(s) s$aesthetics[[1]], ""))

  # Grid lines: Both by default; rows only, columns only, or none
  th <- function(grid, ...) multi_dot_plot(tab, ord, grid = grid, ...)$theme
  expect_s3_class(th("both")$panel.grid.major.y, "element_line")
  expect_s3_class(th("both")$panel.grid.major.x, "element_line")
  expect_s3_class(th("rows")$panel.grid.major.x, "element_blank")
  expect_s3_class(th("rows")$panel.grid.major.y, "element_line")
  expect_s3_class(th("columns")$panel.grid.major.y, "element_blank")
  expect_s3_class(th("none")$panel.grid.major.x, "element_blank")
  expect_s3_class(th("none")$panel.grid.major.y, "element_blank")
  g <- th("both", grid_colour = "#123456", grid_width = 2)$panel.grid.major.y
  expect_identical(c(g$colour, g$linewidth), c("#123456", "2"))

  # log2 ratio colours: Diverging around 0, with the colours given
  lt <- multi_dot_table(res, feats, prohits = FALSE)
  pr <- multi_dot_plot(
    lt,
    multi_dot_order(lt, feats, names(res)),
    prohits = FALSE,
    ratio_colours = c("#0000FF", "#FFFFFF", "#FF0000")
  )
  fill_scale <- ggplot2::ggplot_build(pr)$plot$scales$get_scales("fill")
  expect_identical(toupper(fill_scale$map(0)), "#FFFFFF")
  expect_identical(toupper(fill_scale$map(max(abs(lt$fill), na.rm = TRUE))), "#FF0000")
  expect_identical(toupper(fill_scale$map(-max(abs(lt$fill), na.rm = TRUE))), "#0000FF")
})

# Workunit 355373 (order 43856): SAINTexpress, five baits against pooled
# controls, from pStore.
test_that("a SAINTexpress result from pStore gives both plots", {
  recs <- multi_records_from_dataset(new_explore_dataset(fx_proteomics_saint_pooled()$se))
  expect_length(recs, 5L)
  expect_true(multi_has_abundance(recs))
  pair <- multi_pair_table(recs$PPE4_wt, recs$PPE4_deltaMSMEG)
  kept <- multi_pair_table(recs$PPE4_wt, recs$PPE4_deltaMSMEG, keep_missing = TRUE)
  expect_gt(nrow(pair), 3000L)
  expect_identical(nrow(kept), nrow(pair) + attr(pair, "n_missing"))
  feats <- multi_dot_features(recs, n = 5)
  expect_gte(length(feats), 5L)
  tab <- multi_dot_table(recs, feats)
  # avgAbd is log2 there, often negative: Sizes are still 0-1, 1 at each feature's highest
  expect_true(any(tab$abundance < 0))
  expect_true(all(tab$size > 0 & tab$size <= 1))
  expect_true(all(stats::aggregate(size ~ feature_id, tab, max)$size == 1))
  expect_no_warning(ggplot2::ggplot_build(multi_dot_plot(tab, multi_dot_order(tab, feats, names(recs)))))
})
