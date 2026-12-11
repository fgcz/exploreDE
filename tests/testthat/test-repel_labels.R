# Many labels on a small canvas, so ggrepel leaves some out
repel_test_plot <- function(geom = ggrepel::geom_label_repel, max_overlaps = 20) {
  set.seed(1)
  d <- data.frame(x = stats::rnorm(1500, 0, 1.5), y = abs(stats::rnorm(1500, 0, 3)))
  d$lab <- ifelse(abs(d$x) > 1.5 & d$y > 2, paste0("GENE", seq_len(nrow(d))), NA)
  ggplot2::ggplot(d, ggplot2::aes(x, y, label = lab)) +
    ggplot2::geom_point() +
    geom(max.overlaps = max_overlaps, na.rm = TRUE)
}

# Draw `plot` on a device opened by `open` (a function of the file name)
draw_on <- function(plot, open, ext) {
  f <- withr::local_tempfile(fileext = ext)
  open(f)
  on.exit(grDevices::dev.off())
  print(plot)
  invisible()
}

screen_png <- function(f) grDevices::png(f, 500, 350, res = 72)

# Where each drawn label sits, by label
label_positions <- function(env) {
  kids <- unlist(mget(ls(env), envir = env), recursive = FALSE)
  kids <- Filter(function(g) inherits(g, "text"), kids)
  pos <- vapply(kids, function(g) c(as.numeric(g$x), as.numeric(g$y)), numeric(2))
  colnames(pos) <- vapply(kids, function(g) g$label, "")
  pos[, order(colnames(pos)), drop = FALSE]
}

test_that("a download draws the labels the screen drew, where it drew them, on any device", {
  for (geom in list(ggrepel::geom_label_repel, ggrepel::geom_text_repel)) {
    p <- repel_test_plot(geom)
    n_candidates <- sum(!is.na(p$data$lab))
    screen <- new.env()
    draw_on(repel_capture(p, screen), screen_png, ".png")
    drawn <- repel_drawn_labels(screen)
    expect_gt(length(drawn), 0)
    expect_lt(length(drawn), n_candidates)

    dl <- repel_as_drawn(repel_capture(p, screen), screen)
    devices <- list(
      pdf = function(f) grDevices::pdf(f, 500 / 72, 350 / 72),
      png = function(f) grDevices::png(f, 500 / 72, 350 / 72, units = "in", res = 300),
      svg = function(f) grDevices::svg(f, 500 / 72, 350 / 72),
      smaller_pdf = function(f) grDevices::pdf(f, 500 / 80, 350 / 80)
    )
    for (dev in names(devices)) {
      check <- new.env()
      draw_on(repel_capture(dl, check), devices[[dev]], ".out")
      expect_setequal(repel_drawn_labels(check), drawn)
      expect_identical(label_positions(check), label_positions(screen))
    }
  }
})

test_that("the plot itself is unchanged, and a plot not yet drawn downloads as it is", {
  p <- repel_test_plot()
  captured <- repel_capture(p, new.env())
  expect_identical(repel_as_drawn(captured, new.env()), captured)
  expect_identical(repel_as_drawn(captured, NULL), captured)

  env <- new.env()
  draw_on(captured_env <- repel_capture(p, env), screen_png, ".png")
  dl <- repel_as_drawn(captured_env, env)
  # Layers other than ggrepel's are left alone, and the plot drawn still repels
  expect_identical(dl$layers[[1]], p$layers[[1]])
  again <- new.env()
  draw_on(repel_capture(p, again), screen_png, ".png")
  expect_setequal(repel_drawn_labels(again), repel_drawn_labels(env))
})

test_that("a plot with no labels records none and downloads none", {
  p <- repel_test_plot()
  p$data$lab <- NA
  env <- new.env()
  draw_on(repel_capture(p, env), screen_png, ".png")
  expect_length(repel_drawn_labels(env), 0)
  check <- new.env()
  draw_on(repel_capture(repel_as_drawn(p, env), check), function(f) grDevices::pdf(f, 6, 4), ".pdf")
  expect_length(repel_drawn_labels(check), 0)
})
