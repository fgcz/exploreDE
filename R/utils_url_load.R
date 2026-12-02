# =============================================================================
# Loading an .h5ad from a URL (?data=https://...)
# Used by inst/app/server-initInputData.R. Only .h5ad files are fetched (the
# reader never unserialises R objects stored in them, so a file cannot run
# code), only from the URL prefixes in url_load_sources(),
# without following redirects, and up to a size limit. The file then goes
# through the same checks as an upload.
# =============================================================================

#' URL prefixes exploreDE may load `.h5ad` files from
#'
#' The default list covers APB Export job files and public pStore. Set the
#' environment variable `EXPLOREDE_URL_SOURCES` (comma-separated `https://`
#' prefixes, each ending in `/`) to replace it, e.g. in the ShinyProxy app's
#' `container-env`.
#'
#' @return Character vector of URL prefixes.
#' @noRd
url_load_sources <- function() {
  env <- Sys.getenv("EXPLOREDE_URL_SOURCES", "")
  if (nzchar(env)) {
    return(trimws(strsplit(env, ",", fixed = TRUE)[[1]]))
  }
  c("https://apps-dev.bfabric.org/apb-export/api/jobs/", "https://fgcz-ms.uzh.ch/public/pStore/")
}

# nolint start: cyclocomp_linter. Flat allow-list checks.
#' May exploreDE load this URL?
#'
#' Allowed: An `https://` URL with no user name or password, whose path has no
#' `..` (also not percent-encoded), ends in `.h5ad`, and starts with one of
#' `sources`. The comparison is on the URL text, so a prefix must end in `/`
#' to stop `.../apb-export-other/` matching `.../apb-export/`.
#'
#' @param url Character(1).
#' @param sources URL prefixes, by default `url_load_sources()`.
#' @return `TRUE`, or `FALSE` with attribute `reason`.
#' @noRd
url_load_allowed <- function(url, sources = url_load_sources()) {
  no <- function(reason) structure(FALSE, reason = reason)
  if (!is.character(url) || length(url) != 1L || is.na(url)) {
    return(no("not a URL"))
  }
  m <- regmatches(url, regexec("^https://([A-Za-z0-9.-]+)(:[0-9]+)?(/[^?#]*)$", url))[[1]]
  if (!length(m)) {
    return(no("only plain https:// links to a file are accepted"))
  }
  path <- m[[4]]
  if (grepl("(^|/)\\.\\.?(/|$)|%2e|%2f|%5c|\\\\", path, ignore.case = TRUE)) {
    return(no("the link contains a relative path"))
  }
  if (!grepl("\\.h5ad$", path, ignore.case = TRUE)) {
    return(no("only .h5ad files can be loaded from a link"))
  }
  sources <- sources[startsWith(sources, "https://") & endsWith(sources, "/")]
  if (!any(startsWith(url, sources))) {
    return(no("this site is not on exploreDE's list of data sources"))
  }
  TRUE
}
# nolint end

#' Download an allowed `.h5ad` URL to a file
#'
#' No redirects are followed, the download stops at `max_bytes`, and anything
#' but HTTP 200 is an error.
#'
#' @param url An URL for which `url_load_allowed()` is `TRUE`.
#' @param dest Destination path.
#' @param max_bytes Size limit (1 GB, as for uploads).
#' @param timeout Seconds.
#' @return `dest`, invisibly. Stops with a short message on failure.
#' @noRd
url_load_fetch <- function(url, dest, max_bytes = 1000 * 1024^2, timeout = 600) {
  ok <- url_load_allowed(url)
  if (!isTRUE(ok)) {
    stop(attr(ok, "reason"))
  }
  h <- curl::new_handle(
    followlocation = FALSE,
    timeout = timeout,
    maxfilesize_large = max_bytes,
    protocols_str = "https"
  )
  res <- tryCatch(curl::curl_fetch_disk(url, dest, handle = h), error = function(e) {
    stop("download failed: ", conditionMessage(e))
  })
  if (res$status_code != 200L) {
    unlink(dest)
    stop(sprintf("the server answered %d", res$status_code))
  }
  if (file.size(dest) > max_bytes) {
    unlink(dest)
    stop("the file is larger than the limit")
  }
  invisible(dest)
}

#' The datasets a `?data=` query names
#'
#' `?data=` may name several datasets, as repeated parameters
#' (`?data=a&data=b`), as one comma-separated value (`?data=a,b`), or both.
#' The first opens in the tabs, the others join Multi DE. A value is split at
#' commas only when every piece looks like a dataset on its own (a
#' gStore-relative path `p<digits>/...`, an absolute path, or an `https://`
#' link), so a single path or link holding a comma stays whole and a single
#' `data=` reads exactly as before.
#'
#' @param search The query string, `session$clientData$url_search`.
#' @return Character vector of datasets in the order given; empty when there
#'   is no `data=`.
#' @noRd
url_data_values <- function(search) {
  if (!is.character(search) || length(search) != 1L || is.na(search) || !nzchar(search)) {
    return(character())
  }
  q <- shiny::parseQueryString(search)
  vals <- unlist(q[names(q) == "data"], use.names = FALSE)
  out <- unlist(
    lapply(vals, function(v) {
      pieces <- trimws(strsplit(v, ",", fixed = TRUE)[[1]])
      pieces <- pieces[nzchar(pieces)]
      if (length(pieces) > 1L && all(grepl("^(p[0-9]+/|/|https?://)", pieces))) pieces else v
    }),
    use.names = FALSE
  )
  out %||% character()
}
