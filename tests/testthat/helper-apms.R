# -----------------------------------------------------------------------------
# Toy AP-MS .h5ad: Several methods for one group pair, SAINTexpress with avgAbd
# (test-build_explore_h5ad-contrasts.R, test-ui-multi-contrast-plots.R).
# -----------------------------------------------------------------------------

# Toy AP-MS order: Three groups of three samples, intensities, and the five
# analyses of WT_tuft vs cKO_tuft that o43844 has: prolfquapp's lm and limma,
# each unpaired and paired, and SAINTexpress (its own columns).
apms_pieces <- function() {
  set.seed(11)
  n <- 30L
  m <- matrix(stats::rnorm(n * 9L, 20, 2), nrow = n)
  rownames(m) <- sprintf("P%03d", seq_len(n))
  colnames(m) <- sprintf("S%02d", 1:9)
  coldata <- data.frame(
    row.names = colnames(m),
    G_ = rep(c("WT_tuft", "cKO_tuft", "cKO_crypt"), each = 3L),
    subject = rep(c("m1", "m2", "m3"), 3L)
  )
  rowdata <- data.frame(row.names = rownames(m), gene_name = sprintf("Gene%03d", seq_len(n)))
  prolfqua <- function() {
    data.frame(row.names = rownames(m), diff = stats::rnorm(n), p.value = stats::runif(n), FDR = stats::runif(n))
  }
  saint <- data.frame(
    row.names = rownames(m),
    Bait = "WT_tuft",
    avgAbd = stats::runif(n, 1, 100),
    log2_EFCs = stats::rnorm(n, 2),
    SaintScore = stats::runif(n),
    BFDR = stats::runif(n)
  )
  de <- list(
    WT_tuft_vs_cKO_tuft_lm = prolfqua(),
    WT_tuft_vs_cKO_tuft_paired_lm = prolfqua(),
    WT_tuft_vs_cKO_tuft_limma = prolfqua(),
    WT_tuft_vs_cKO_tuft_paired_limma = prolfqua(),
    WT_tuft_vs_cKO_tuft_SAINT = saint
  )
  pair <- function(model, thresholds = NULL) {
    c(list(factor = "G_", test = "WT_tuft", reference = "cKO_tuft", model = model), list(thresholds = thresholds))
  }
  contrasts <- list(
    WT_tuft_vs_cKO_tuft_lm = pair("lm_impute", list(fdr = 0.05, log2fc = 1)),
    WT_tuft_vs_cKO_tuft_paired_lm = pair("lm_impute paired"),
    WT_tuft_vs_cKO_tuft_limma = pair("limma", list(fdr = 0.05, log2fc = 1)),
    WT_tuft_vs_cKO_tuft_paired_limma = pair("limma paired"),
    WT_tuft_vs_cKO_tuft_SAINT = pair("SAINTexpress", list(fdr = 0.01))
  )
  list(m = m, coldata = coldata, rowdata = rowdata, de = de, contrasts = contrasts)
}

build_apms <- function(p = apms_pieces(), ..., env = parent.frame()) {
  out <- withr::local_tempfile(fileext = ".h5ad", .local_envir = env)
  build_explore_h5ad(
    list(intensities = p$m),
    out = out,
    omics = "proteomics",
    coldata = p$coldata,
    rowdata = p$rowdata,
    de = p$de,
    ...
  )
  out
}
