# Server logic for Multi DE Table

# Reactive expression for the combined table
multiDETableReactive <- reactive({
  req(multiDeReactive$results)
  req(length(multiDeReactive$results) > 0)

  results <- multiDeReactive$results

  # Every feature of any contrast: a linked dataset can have features the
  # first one lacks. Each is annotated by the first contrast that has it.
  ids <- function(seqAnno) as.character(seqAnno$feature_id %||% seqAnno$gene_id)
  allGenes <- unique(unlist(lapply(results, function(r) ids(r$seqAnno))))
  annotation <- function(col) {
    out <- rep(NA_character_, length(allGenes))
    for (r in results) {
      at <- match(allGenes, ids(r$seqAnno))
      fill <- is.na(out) & !is.na(at) & col %in% colnames(r$seqAnno)
      out[fill] <- as.character(r$seqAnno[[col]][at[fill]])
    }
    out
  }
  baseTable <- data.frame(feature_id = allGenes, stringsAsFactors = FALSE)
  for (col in c("gene_id", "description")) {
    if (any(vapply(results, function(r) col %in% colnames(r$seqAnno), logical(1)))) {
      baseTable[[col]] <- annotation(col)
    }
  }
  # What the features are called: label, and for proteomics the gene symbol,
  # protein, peptide and site (metabolomics: the name) next to the id
  baseTable <- export_features(baseTable, multiFeatureLabels())

  # Add columns for each contrast
  for (contrastName in names(results)) {
    seqAnno <- results[[contrastName]]$seqAnno

    # Create a key for matching (feature_id)
    seqAnno$match_key <- if ("feature_id" %in% colnames(seqAnno)) {
      seqAnno$feature_id
    } else if ("gene_id" %in% colnames(seqAnno)) {
      seqAnno$gene_id
    } else {
      NA
    }

    # Match genes
    matchIdx <- match(baseTable$feature_id, seqAnno$match_key)

    # Every record's seqAnno carries log2Ratio, pValue and fdr. Columns are
    # headed by the contrast's label.
    lab <- multiLabel(contrastName)
    baseTable[[paste0(lab, "_log2FC")]] <- seqAnno$log2Ratio[matchIdx]
    baseTable[[paste0(lab, "_pvalue")]] <- seqAnno$pValue[matchIdx]
    baseTable[[paste0(lab, "_padj")]] <- seqAnno$fdr[matchIdx]

    # Base mean
    if ("baseMean" %in% colnames(seqAnno)) {
      baseTable[[paste0(lab, "_baseMean")]] <- seqAnno$baseMean[matchIdx]
    } else if ("AveExpr" %in% colnames(seqAnno)) {
      baseTable[[paste0(lab, "_baseMean")]] <- seqAnno$AveExpr[matchIdx]
    }
  }

  baseTable
})

output$multiDETable <- DT::renderDataTable({
  req(multiDETableReactive())
  combinedData <- multiDETableReactive()

  # Find column names for formatting
  log2fc_cols <- grep("_log2FC$", colnames(combinedData), value = TRUE)
  pval_cols <- grep("_pvalue$", colnames(combinedData), value = TRUE)
  padj_cols <- grep("_padj$", colnames(combinedData), value = TRUE)
  basemean_cols <- grep("_baseMean$", colnames(combinedData), value = TRUE)

  # Render table
  dt <- DT::datatable(
    combinedData,
    filter = "top",
    class = "cell-border stripe",
    rownames = FALSE,
    options = list(
      scrollX = TRUE,
      autoWidth = TRUE,
      pageLength = 25,
      lengthMenu = c(25, 50, 100, 500)
    )
  )

  # Format numeric columns
  if (length(log2fc_cols) > 0) {
    dt <- dt %>% DT::formatSignif(columns = log2fc_cols, digits = 3)
  }
  if (length(pval_cols) > 0) {
    dt <- dt %>% DT::formatSignif(columns = pval_cols, digits = 4)
  }
  if (length(padj_cols) > 0) {
    dt <- dt %>% DT::formatSignif(columns = padj_cols, digits = 4)
  }
  if (length(basemean_cols) > 0) {
    dt <- dt %>% DT::formatSignif(columns = basemean_cols, digits = 2)
  }

  # Apply styling
  if (length(pval_cols) > 0) {
    dt <- dt %>%
      DT::formatStyle(
        columns = pval_cols,
        color = styleInterval(cuts = 0.05, values = c("green", "black")),
        fontWeight = "bold"
      )
  }
  if (length(padj_cols) > 0) {
    dt <- dt %>%
      DT::formatStyle(
        columns = padj_cols,
        color = styleInterval(cuts = 0.05, values = c("green", "black")),
        fontWeight = "bold"
      )
  }
  if (length(log2fc_cols) > 0) {
    dt <- dt %>%
      DT::formatStyle(
        columns = log2fc_cols,
        color = styleInterval(cuts = 0, values = c("blue", "orange")),
        fontWeight = "bold"
      )
  }

  dt
})

# Download handler
output$dlTable_multiDE <- downloadHandler(
  filename = function() {
    generate_filename(
      base_name = input$filename_multiTable,
      design_name = "Multi",
      extension = "xlsx"
    )
  },
  content = function(file) {
    req(multiDETableReactive())
    export_excel_standard(
      df = multiDETableReactive(),
      filename = file,
      sheet_name = "DE Results",
      table_name = "DEResults"
    )
  }
)
