# =============================================================================
# Central Feature Bucket — Single Source of Truth
# =============================================================================
# Sourced BEFORE all tab server files. Provides the shared feature bucket
# reactive, API functions, centralised bucket UI rendering, and reset handling.
#
# Architecture:
#   - featureBucket$features: canonical set of features (insertion order)
#   - Each tab renders its own bucket_list from featureBucket$features
#   - Each tab's consumer reads input$fb_keep_<tab> for LOCAL ordering/exclusion
#   - Reorder/exclude is LOCAL per tab (no cross-tab sync — avoids stale-input loops)
#   - Adding features (selectize, textarea, DEG table, volcano brush) goes through
#     fb_add() which updates the central store → all tabs re-render

eds <- inputDataReactive()$.eds
req(eds)

# --- Central reactive store ---
featureBucket <- reactiveValues(
  features = character(0),
  version = 0L
)

# "Search by" mode (Feature / Gene Symbol / Protein ID) of the bucket tabs
# (fb_input_tabs). ONE app-wide value, like activeContrast: A switch on any tab
# clears the shared bucket and re-points every tab's selectize, so all their
# radios have to show the same mode. By gene symbol where the dataset offers it
# (proteomics, transcripts), else by feature (feature_search_default()).
fbSearchMode <- reactiveVal(feature_search_default(eds$feature_labels()))

# "Label features by" mode (Gene Symbol / Protein ID / Feature ID) of every
# plot. ONE app-wide value too: A feature is called the same on every tab, and
# the radios of all tabs (fb_label_tabs) show the same mode. "gene_name" is the
# gene symbol where there is one, else the accession, else the id, so it is the
# right default for every dataset.
fbLabelMode <- reactiveVal("gene_name")

# =============================================================================
# Feature labels: the ONE place the app takes a feature's name from
# =============================================================================
# Every plot, picker, hover and download goes through the helpers below, which
# read a label table (ExploreDataset$feature_labels(), R/feature_labels.R):
# unique labels per feature, by gene symbol and by accession. Tabs of the
# loaded dataset use its table (fb_labels()). The Multi DE tabs pass
# multiFeatureLabels(), which also knows the features of linked datasets and
# keeps labels unique across all of them.

fb_labels <- function() eds$feature_labels()

multiFeatureLabels <- reactive({
  feature_labels_merge(c(list(fb_labels()), lapply(multiDeReactive$results, function(rec) rec$featureLabels)))
})

# Labels of feature ids in a label mode (default: the app-wide one). An id the
# table does not have (a CRISPR gene, a pathway) is its own label.
label_features <- function(ids, mode = NULL, labels = fb_labels(), width = NULL) {
  feature_label(ids, labels, mode %||% fbLabelMode(), width)
}

# Plotting copy of a matrix with rownames swapped for display labels. Relabels
# rownames rather than passing Heatmap(row_labels = ...) because ComplexHeatmap
# errors on any explicit row_labels for a 0-row matrix (e.g. empty custom bucket).
label_rows <- function(mat, mode = NULL, width = NULL, labels = fb_labels()) {
  if (!NROW(mat)) {
    return(mat)
  }
  rownames(mat) <- label_features(rownames(mat), mode, labels, width)
  mat
}

# The label that stands next to a feature's id in a table: in the Feature ID
# mode the default label, which says more than the id again.
table_labels <- function(ids, labels = fb_labels()) {
  mode <- fbLabelMode()
  label_features(ids, if (identical(mode, "feature_id")) "gene_name" else mode, labels)
}

# Hover text of features: label, id and what else is known of them.
hover_features <- function(ids, labels = fb_labels()) feature_hover(ids, labels, fbLabelMode())

# A table for showing or downloading, with the features' label and annotation
# (gene symbol, protein, peptide, site) next to their id.
export_features <- function(df, labels = fb_labels(), id_col = "feature_id") {
  feature_label_columns(df, labels, fbLabelMode(), id_col)
}

# --- API functions ---
# The session's bucket and lookups around the pure helpers bucket_add(),
# bucket_remove() and resolve_features() (R/). seqAnnoReactive is set by
# server-boxplot.R, sourced after this file; it is read when they run.

# Ids that may enter the bucket: the DE table's, or every feature of a
# counts-only upload (no DE table); for CRISPR also the genes guides collapse to.
fb_known_ids <- function() {
  ids <- if (!is.null(seqAnnoReactive$sa)) seqAnnoReactive$sa$feature_id else eds$feature_ids()
  c(ids, unique(eds$sgrna_to_gene()))
}

# Store a new bucket; the version counts the changes.
fb_set <- function(features) {
  if (!identical(features, isolate(featureBucket$features))) {
    featureBucket$features <- features
    featureBucket$version <- isolate(featureBucket$version) + 1L
  }
}

fb_add <- function(new) fb_set(bucket_add(isolate(featureBucket$features), new, fb_known_ids()))
fb_remove <- function(ids) fb_set(bucket_remove(isolate(featureBucket$features), ids))

# Empty the bucket; the version changes even when it was empty already.
fb_clear <- function() {
  featureBucket$features <- character(0)
  featureBucket$version <- isolate(featureBucket$version) + 1L
}

# Feature ids for names picked or typed: a feature id, or any name features go
# by (label, gene symbol, accession, protein id, peptide), which gives all
# features of that name. `mode` is not needed: the name says what it is. CRISPR
# names stay as entered, since a gene the guides collapse to is a bucket entry
# of its own.
fb_resolve <- function(tokens, mode = NULL, labels = fb_labels()) {
  resolve_features(tokens, if (length(eds$sgrna_to_gene())) NULL else labels)
}

# The same for a text box: names separated by commas, line breaks or spaces.
fb_resolve_text <- function(text, labels = fb_labels()) {
  resolve_feature_text(text, if (length(eds$sgrna_to_gene())) NULL else labels)
}

# The picker entries of all features of the loaded dataset, by feature: one
# table per label mode, shared by all its pickers (tens of MB for 100 000
# peptides).
fbAllChoices <- reactive(feature_choices(fb_labels(), eds$feature_ids(), fbLabelMode()))

# The loaded dataset's features in the order its pickers list gene symbols and
# protein ids: by p-value (the primary contrast's DE table), then the rest.
fb_search_order <- function() {
  ids <- eds$feature_ids()
  if (eds$has_de()) unique(c(eds$de(eds$primary_contrast())$feature_id, ids)) else ids
}

# The "Search by" default of a label table: Gene Symbol where offered.
fb_search_default <- function(labels = fb_labels()) feature_search_default(labels)

# What a picker offers in a "Search by" mode: by feature one entry per feature
# (all of the loaded dataset, or `ids`), shown by its label and found by any of
# its names; else the gene symbols or protein ids of those features
# (feature_search_names()), each standing for all its features. A mode the
# features have no names for lists them by feature.
# The entries' labels follow the label mode only where a caller re-points its
# picker on a switch: reading the mode here must not make the caller re-run.
fb_choices <- function(mode = "feature_id", ids = NULL, labels = fb_labels()) {
  named <- feature_search_names(labels, mode, ids %||% fb_search_order())
  if (!is.null(named)) {
    return(named)
  }
  if (is.null(ids)) isolate(fbAllChoices()) else feature_choices(labels, ids, isolate(fbLabelMode()))
}

# Point a picker at `choices`: fb_choices(), or plain names (values, named by
# what to show). Typing searches the labels and, by feature, all their names.
fb_update_select <- function(input_id, choices, selected = NULL) {
  if (!is.data.frame(choices)) {
    choices <- data.frame(
      value = as.character(choices),
      label = names(choices) %||% as.character(choices),
      keys = rep("", length(choices)),
      stringsAsFactors = FALSE
    )
  }
  updateSelectizeInput(
    session,
    input_id,
    choices = choices,
    selected = selected,
    server = TRUE,
    options = feature_choice_options()
  )
}

# The names a pattern is matched against in a "Search by" mode: by feature
# every name the features go by, else the gene symbols or protein ids.
fb_pattern_names <- function(mode, labels = fb_labels()) {
  feature_search_names(labels, mode) %||% feature_names(labels)
}

# The entries of a bucket (sortable rank list): features shown by their label
# in the app-wide label mode, with the id as tooltip (long ids, e.g. phospho
# sites with several peptides, never fit). Named, so that sortable returns the
# feature_id itself (data-rank-id), not the visible text. The mode is read
# isolated: A switch relabels the drawn buckets in the browser
# (fb_relabel_buckets()) instead of redrawing them, which would lose each
# tab's order and exclusions.
fb_bucket_labels <- function(features, labels = fb_labels()) {
  if (!length(features)) {
    return(NULL)
  }
  shown <- label_features(features, isolate(fbLabelMode()), labels)
  setNames(lapply(seq_along(features), function(i) tags$span(title = features[i], shown[i])), features)
}

# Relabel the entries of every drawn bucket (hidden tabs' too) in the current
# label mode, keeping their order and which list they are in.
fb_relabel_buckets <- function(features = isolate(featureBucket$features)) {
  if (!length(features)) {
    return(invisible())
  }
  shown <- as.list(stats::setNames(label_features(features), features))
  shinyjs::runjs(sprintf(
    paste(
      "(function(m) {",
      "  document.querySelectorAll('.fb-bucket .rank-list-item[data-rank-id]').forEach(function(el) {",
      "    var id = el.getAttribute('data-rank-id'), span = el.querySelector('span');",
      "    if (span && Object.prototype.hasOwnProperty.call(m, id)) span.textContent = m[id];",
      "  });",
      "})(%s);"
    ),
    jsonlite::toJSON(shown, auto_unbox = TRUE)
  ))
}

# --- Centralised bucket UI rendering (one per participating tab) ---
fb_tabs <- c("boxplot", "volcano", "heatmap", "deg")

lapply(fb_tabs, function(tab) {
  observe({
    features <- featureBucket$features
    output[[paste0("fb_bucket_", tab)]] <- renderUI({
      if (length(features) == 0) {
        # Render an empty bucket_list so that input$fb_keep_<tab> is actively
        # set to character(0). A plain div() would leave the old input value
        # cached, causing the debounced reactive to miss changes when the same
        # feature is re-added after a bucket clear (e.g. search mode switch).
        hidden_bucket <- bucket_list(
          header = NULL,
          group_name = paste0("fb_group_", tab),
          orientation = "horizontal",
          add_rank_list(
            text = NULL,
            labels = NULL,
            input_id = paste0("fb_keep_", tab)
          )
        )
        # bucket_list() returns a tagList, which tagAppendAttributes() would
        # print as text; hide it with a wrapper instead.
        hidden_bucket <- div(style = "display:none;", hidden_bucket)
        tagList(
          div(
            class = "text-muted text-center",
            style = "padding: 20px;",
            icon("hand-pointer"),
            " Select features from any tab to populate the bucket."
          ),
          hidden_bucket
        )
      } else {
        labels <- fb_bucket_labels(features)
        div(
          class = "fb-bucket",
          tags$style(HTML(
            ".fb-bucket .rank-list-item { max-width: 16em; overflow: hidden;
               text-overflow: ellipsis; white-space: nowrap; }"
          )),
          bucket_list(
            header = "Drag and drop features (Ctrl/Cmd to select multiple)",
            group_name = paste0("fb_group_", tab),
            orientation = "horizontal",
            add_rank_list(
              text = "Include these features in this order",
              labels = labels,
              input_id = paste0("fb_keep_", tab),
              options = sortable::sortable_options(multiDrag = TRUE)
            ),
            add_rank_list(
              text = "Exclude these features",
              labels = NULL,
              input_id = paste0("fb_exclude_", tab),
              options = sortable::sortable_options(multiDrag = TRUE)
            )
          )
        )
      }
    })
  })
})

# NOTE: No reorder/exclude sync observers. Each tab's drag-drop order and
# exclusions are LOCAL. This avoids infinite loops caused by stale input
# values when bucket_list re-renders (input$fb_keep_* fires with the old
# value before the client receives the new UI, which triggers bucket_replace,
# which drops features, which triggers re-add from DEG table, etc.).
# Consumers read input$fb_keep_<tab> for their local order.

# --- Per-tab input observers (contributors) ---

# Boxplot, volcano and heatmap tabs: selectize + text box + pattern box (the
# volcano brush is handled via the staging area). Each tab remembers what its
# inputs last contributed, so a feature removed from the selectize (its "x"),
# deleted from the text box or no longer matched by the pattern also leaves
# the bucket, not just the input. The pattern is matched against the names
# features go by (ids, labels, gene symbols, accessions, peptides; in the
# gene symbol or protein ID mode only those; gene names when CRISPR guides are
# collapsed), so its matches resolve to feature IDs like typed names do.
lapply(c("boxplot", "volcano", "heatmap"), function(tab) {
  sel_id <- paste0("fb_select_", tab)
  text_id <- paste0("fb_text_", tab)
  collapse_id <- paste0(tab, "CollapseGuides")
  # The pattern box sends on blur where shiny supports it; the debounce covers
  # older shiny, where it sends every keystroke.
  pattern_val <- debounce(reactive(input[[paste0("fb_pattern_", tab)]]), 600)
  regex_val <- debounce(reactive(input[[paste0("fb_pattern_regex_", tab)]]), 600)
  pattern_info <- reactiveVal("")
  contributed <- character(0)
  observeEvent(
    {
      input[[sel_id]]
      input[[text_id]]
      pattern_val()
      regex_val()
    },
    ignoreNULL = FALSE,
    ignoreInit = TRUE,
    {
      pattern <- trimws(pattern_val() %||% "")
      # CRISPR "Per gene (summed)" and "Per gene (all guides)" pick genes; the
      # latter adds all guides of each, as a gene symbol adds all sites of a
      # protein.
      level <- if (eds$data_type() == "CrisprCountQC") input[[collapse_id]] else NULL
      by_gene <- isTRUE(level %in% c("gene", "gene_guides"))
      resolve <- if (identical(level, "gene_guides")) {
        function(x) guides_of_genes(x, eds$sgrna_to_gene())
      } else {
        fb_resolve
      }
      resolve_text <- if (identical(level, "gene_guides")) {
        function(text) resolve(parse_gene_text(text))
      } else {
        fb_resolve_text
      }
      matched <- if (nzchar(pattern)) {
        candidates <- if (by_gene) sort(unique(eds$sgrna_to_gene())) else fb_pattern_names(fbSearchMode())
        match_feature_pattern(pattern, candidates, regex = isTRUE(regex_val()))
      } else {
        character(0)
      }
      # The cap counts features: a protein ID or gene symbol can stand for
      # many peptides or sites, a gene for many guides.
      pattern_ids <- cap_pattern_features(matched, resolve)
      pattern_info(fb_pattern_message(pattern, matched, pattern_ids))
      genes <- unique(c(resolve(input[[sel_id]]), resolve_text(input[[text_id]]), pattern_ids))
      fb_remove(setdiff(contributed, genes))
      fb_add(genes)
      contributed <<- genes
    }
  )
  output[[paste0("fb_pattern_info_", tab)]] <- renderText(pattern_info())
})

# Empty the selectize, text and pattern boxes of every bucket tab; the
# selectize offers the choices of the current search mode (the reset and the
# search-mode handlers below).
fb_clear_inputs <- function() {
  choices <- fb_choices(fbSearchMode())
  for (t in fb_input_tabs) {
    fb_update_select(paste0("fb_select_", t), choices)
    updateTextAreaInput(session, paste0("fb_text_", t), value = "")
    updateTextInput(session, paste0("fb_pattern_", t), value = "")
  }
}

# DEG table tab (row selection)
observeEvent(input$degTable_rows_selected, ignoreNULL = FALSE, ignoreInit = TRUE, {
  sa <- seqAnnoReactive$sa
  if (!eds$data_type() %in% c("CountQC", "CrisprCountQC")) {
    sa <- sa[order(sa$pValue), ]
  }
  selected <- sa$feature_id[input$degTable_rows_selected]
  fb_add(selected)
})

# --- Volcano brush staging area handler ---
observeEvent(input$fb_add_brushed, ignoreInit = TRUE, {
  req(length(volcanoStagedGenes$brushGenes) > 0)
  fb_add(volcanoStagedGenes$brushGenes)
  showNotification(
    paste0("Added ", length(volcanoStagedGenes$brushGenes), " features to bucket"),
    type = "message",
    duration = 3
  )
})

# --- Centralised reset handler ---
fb_input_tabs <- c("boxplot", "volcano", "heatmap")
fb_reset_tabs <- c("boxplot", "volcano", "heatmap", "deg")

lapply(fb_reset_tabs, function(tab) {
  observeEvent(input[[paste0("fb_reset_", tab)]], ignoreInit = TRUE, {
    fb_clear()
    # Clear the inputs of ALL tabs, respecting the current search mode so
    # choices stay consistent
    fb_clear_inputs()
    # Clear volcano staged genes
    volcanoStagedGenes$brushGenes <- character(0)
    # Boxplot / barplot / custom heatmap are NOT nulled here: They follow their
    # own tab's fb_keep_<tab>, which empties when that tab next shows the
    # bucket. Nulling them from here, while their tab is hidden, left them
    # blank for good if the bucket was refilled with the same features
    # (fb_keep_<tab> then never changes, so nothing redraws them).
    figuresDataReactive$volcanoStatic <- NULL
    figuresDataReactive$volcanoMA <- NULL
    figuresDataReactive$volcanoPlotly <- NULL
  })
})

# =============================================================================
# Feature label mode: the "Label features by" radio of each tab that draws
# feature names. Shown when the features can be called more than one way
# (feature_label_modes(): proteomics and metabolomics). All radios set the one
# app-wide fbLabelMode and follow it, so a saved session's radios restore it.
# =============================================================================

fb_label_tabs <- c(
  "boxplot",
  "heatmap",
  "ordination",
  "volcano",
  "multiBoxplot",
  "multiTile",
  "multiScatter",
  "multiDot"
)

lapply(fb_label_tabs, function(tab) {
  radio_id <- paste0("fb_label_by_", tab)
  output[[paste0("fb_label_mode_", tab)]] <- renderUI({
    modes <- feature_label_modes(if (startsWith(tab, "multi")) multiFeatureLabels() else fb_labels())
    req(length(modes) > 1)
    current <- isolate(fbLabelMode())
    radioButtons(
      inputId = radio_id,
      label = "Label features by:",
      choices = modes,
      selected = if (current %in% modes) current else modes[[1]],
      inline = TRUE
    )
  })
  # Render even while its settings tab is hidden, so that the radio a saved
  # session restores exists before its tab is opened.
  outputOptions(output, paste0("fb_label_mode_", tab), suspendWhenHidden = FALSE)

  observeEvent(input[[radio_id]], {
    mode <- input[[radio_id]]
    if (identical(mode, fbLabelMode())) {
      return()
    }
    fbLabelMode(mode)
    for (t in setdiff(fb_label_tabs, tab)) {
      updateRadioButtons(session, paste0("fb_label_by_", t), selected = mode)
    }
  })
})

# The buckets show features by their label: follow the mode.
observeEvent(fbLabelMode(), ignoreInit = TRUE, fb_relabel_buckets())

# The pickers of the bucket tabs show features by their label: follow the mode.
observeEvent(fbLabelMode(), ignoreInit = TRUE, {
  req(identical(fbSearchMode(), "feature_id"))
  choices <- fb_choices("feature_id")
  for (t in fb_input_tabs) {
    fb_update_select(paste0("fb_select_", t), choices, selected = input[[paste0("fb_select_", t)]])
  }
})

# =============================================================================
# "Search by": Feature / Protein ID / Gene Symbol
# =============================================================================

# The "Search by" radio, from the label table (feature_search_modes()). By
# feature a picker lists every feature by its label and finds it by any of its
# names; the other modes list gene symbols or protein IDs, each standing for
# all its features. Gene Symbol is the default where offered. The Multi DE
# tabs read the label table of all their datasets and manage their own
# selectize / clearing (see server-multi-*.R).
lapply(c(fb_input_tabs, "correlation", "multiBoxplot", "multiTile", "multiScatter", "multiDot"), function(tab) {
  output[[paste0("fb_search_mode_", tab)]] <- renderUI({
    labels <- if (startsWith(tab, "multi")) multiFeatureLabels() else fb_labels()
    choices <- feature_search_modes(labels)
    req(length(choices) > 1)
    # Bucket tabs open on the app-wide mode; a radio first drawn later (e.g.
    # Heatmap > Custom) must not reset it.
    current <- if (tab %in% fb_input_tabs) isolate(fbSearchMode()) else feature_search_default(labels)
    radioButtons(
      inputId = paste0("fb_search_by_", tab),
      label = "Search by:",
      choices = choices,
      selected = if (current %in% choices) current else feature_search_default(labels),
      inline = TRUE
    )
  })
})

lapply(fb_input_tabs, function(tab) {
  observeEvent(input[[paste0("fb_search_by_", tab)]], ignoreInit = TRUE, {
    mode <- input[[paste0("fb_search_by_", tab)]]
    if (isTRUE(restoring())) {
      fbSearchMode(mode)
      return()
    } # save-state restore guard
    # Not a switch: The radio was just drawn, or was synced from another tab.
    # (Treating its first draw as a switch emptied the bucket and blanked the
    # boxplot whenever Heatmap > Custom was opened.)
    if (identical(mode, fbSearchMode())) {
      return()
    }
    fbSearchMode(mode)
    for (t in setdiff(fb_input_tabs, tab)) {
      updateRadioButtons(session, paste0("fb_search_by_", t), selected = mode)
    }

    # Clear everything — search mode change invalidates bucket contents.
    # Bucket-driven plots (boxplot, barplot, custom heatmap) follow their own
    # tab's bucket, so they are not nulled here (see the reset handler above).
    fb_clear()
    # Empty every tab's inputs, with the selectize choices of the new mode
    fb_clear_inputs()
    volcanoStagedGenes$brushGenes <- character(0)
  })
})
