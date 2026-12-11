#' Repelled labels: download what the screen drew
#'
#' ggrepel decides which labels to leave out (`max.overlaps`) and where to put
#' the rest only when a plot is drawn, from the canvas size and the device's
#' font measurements. A download is another size, on another device (PDF, SVG,
#' or a PNG at another resolution), so it left out other labels and placed
#' them elsewhere: Raising the maximum overlaps added labels on screen, but not
#' the same ones in the file.
#'
#' `repel_capture()` returns the plot with each ggrepel layer recording in
#' `env` what it drew (its labels, boxes, and lines, positioned relative to the
#' panel); give it a new environment each time the plot is built.
#' `repel_as_drawn()` returns the plot with each ggrepel layer drawing that
#' again instead of repelling anew, or the plot unchanged if it has not been
#' drawn yet (e.g. while its tab was hidden). Draw it at the screen's size for
#' the same picture. Neither changes `plot` itself: The layers are replaced by
#' children.
#'
#' @param plot A ggplot.
#' @param env An environment.
#' @return A ggplot.
#' @noRd
repel_capture <- function(plot, env) {
  for (i in which(vapply(plot$layers, is_repel_layer, logical(1)))) {
    layer <- plot$layers[[i]]
    plot$layers[[i]] <- ggplot2::ggproto(NULL, layer, geom = repel_geom(layer$geom, env = env, layer_key = i))
  }
  plot
}

#' @rdname repel_capture
#' @noRd
repel_as_drawn <- function(plot, env) {
  if (!is.environment(env) || length(ls(env)) == 0) {
    return(plot)
  }
  for (i in which(vapply(plot$layers, is_repel_layer, logical(1)))) {
    layer <- plot$layers[[i]]
    parent <- layer$geom$repel_parent %||% layer$geom
    plot$layers[[i]] <- ggplot2::ggproto(NULL, layer, geom = repel_geom(parent, replay = env, layer_key = i))
  }
  plot
}

#' @noRd
is_repel_layer <- function(layer) {
  inherits(layer$geom, c("GeomLabelRepel", "GeomTextRepel"))
}

# The labels drawn, from a record (see makeContent.exploreDE_repel_capture())
#' @noRd
repel_drawn_labels <- function(env) {
  records <- mget(ls(env), envir = env)
  unlist(
    lapply(records, function(children) {
      is_text <- vapply(children, function(g) inherits(g, "text"), logical(1))
      vapply(children[is_text], function(g) as.character(g$label)[1], character(1), USE.NAMES = FALSE)
    }),
    use.names = FALSE
  )
}

# A child of a ggrepel geom whose grob, per panel, records what it draws in
# `env` or draws what `replay` recorded. Its `parameters` are the parent's: Our
# draw_panel() takes `...`, from which ggplot2 would read the wrong names.
#' @noRd
repel_geom <- function(parent, env = NULL, replay = NULL, layer_key = 1L) {
  ggplot2::ggproto(
    NULL,
    parent,
    repel_parent = parent,
    parameters = function(self, extra = FALSE) parent$parameters(extra),
    draw_panel = function(self, data, panel_params, coord, ...) {
      grob <- ggplot2::ggproto_parent(parent, self)$draw_panel(data, panel_params, coord, ...)
      key <- paste0("layer", layer_key, "_panel", data$PANEL[1])
      if (!inherits(grob, "gTree") || inherits(grob, "zeroGrob")) {
        if (!is.null(env)) {
          assign(key, grid::gList(), envir = env)
        }
        return(grob)
      }
      if (!is.null(replay)) {
        grob$exploreDE_children <- get0(key, envir = replay, inherits = FALSE)
        if (!is.null(grob$exploreDE_children)) {
          class(grob) <- c("exploreDE_repel_replay", class(grob))
        }
      }
      if (!is.null(env)) {
        grob$exploreDE_env <- env
        grob$exploreDE_key <- key
        class(grob) <- c("exploreDE_repel_capture", class(grob))
      }
      grob
    }
  )
}

# ggrepel places the labels (and leaves some out) in its makeContent(); the
# children it returns are what is drawn: Labels, boxes, and lines.
#' @exportS3Method grid::makeContent
#' @noRd
makeContent.exploreDE_repel_capture <- function(x) {
  x <- NextMethod()
  assign(x$exploreDE_key, x$children, envir = x$exploreDE_env)
  x
}

# Draw the recorded children instead of repelling again
#' @exportS3Method grid::makeContent
#' @noRd
makeContent.exploreDE_repel_replay <- function(x) {
  grid::setChildren(x, x$exploreDE_children)
}
