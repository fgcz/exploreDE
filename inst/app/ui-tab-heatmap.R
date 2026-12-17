tabItem(
  tabName = "heatmapTab",
  fluidRow(
    column(
      width = 4,
      box(
        title = "Info",
        width = NULL,
        solidHeader = TRUE,
        status = "primary",
        collapsible = TRUE,
        collapsed = TRUE,
        tags$p(
          "These heatmaps show the expression counts of the most variable or
          differentially expressed features across the sample groups selected."
        ),
        tags$p(
          tags$b("For RNA-Seq, proteomics and metabolomics data:"),
          " Features are selected based on
          differential expression p-values. The plots are split into 'Both' (features
          with significant changes in either direction), 'Up' (positive log fold changes),
          and 'Down' (negative log fold changes). The 'Custom' tab allows you to select
          specific features of interest."
        ),
        tags$p(
          tags$b("For CountQC data:"),
          " Features are selected based on standard deviation
          (variability) across all samples, showing the most variable features regardless
          of their association with any particular experimental condition."
        ),
        tags$p(
          "Values on the heatmap can be on a continuous or diverging
          scale. If continuous is selected, the values shown are the 
          normalised and log2-transformed counts for each feature. 
          If diverging is selected, then for each feature, the mean 
          value of that feature across all samples is subtracted from the
          log2-transformed count, meaning some values become negative.
          These diverging log2 counts are not the same as the log2 fold
          change values from the differential expression test.
          If a diverging scale is selected, it is possible to change 
          the limits of this scale, to limit the impact of few features
          having very extreme values. Viewing feature counts on this 
          diverging scale helps to exaggerate differences."
        ),
        tags$p(
          "Increasing the number of features displayed adds additional 
          features in order of lowest p-value from the differential
          expression test."
        ),
        tags$p(
          "Individual sample groups can be added/removed from the 
          plot and reordered by dragging and dropping groups in the bucket
          list."
        ),
        tags$p(
          "By default, features and samples are clustered via Ward's hierarchical 
          clustering. Either clustering can be turned off via the tick 
          boxes, in which case, features will be displayed in order of 
          p-value along the y-axis, and samples in order as they are in 
          the bucket list."
        ),
        tags$p(
          "Sample names from the x-axis can be removed using the tick box."
        ),
        tags$p(
          "Changes to group colours are not yet automatically reflected in the
           heatmaps (or boxplots and correlation plots). You will have to change
           a setting on the heatmaps and change it back again for the new group
           colours to be updated for now."
        )
      ),
      box(
        title = "Settings",
        width = NULL,
        solidHeader = TRUE,
        status = "primary",
        uiOutput(outputId = "contrastSelectorUI_heatmap"),
        tabsetPanel(
          tabPanel(
            title = "Feature settings",
            h4("Feature selection"),
            conditionalPanel(
              condition = "output.test == 'CrisprCountQC'",
              radioButtons(
                inputId = "heatmapCollapseGuides",
                label = "Feature level",
                choices = c(
                  "Per guide" = "guide",
                  "Per gene (summed)" = "gene",
                  "Per gene (all guides)" = "gene_guides"
                ),
                selected = "guide",
                inline = TRUE
              ),
              helpText("Per gene (all guides): Pick a gene to add each of its guides.")
            ),
            conditionalPanel(
              # DE-based feature selection applies to RNA-seq AND every proteomics
              # flavour (proteomics / peptidomics / phosphoproteomics) and metabolomics. Gate as the
              # complement of the SD-based CountQC/CrisprCountQC panel below so new
              # proteomics subtypes never silently lose this UI.
              condition = "output.test != 'CountQC' && output.test != 'CrisprCountQC'",
              helpText(
                "Plot the feature expression per sample of DE features, based on thresholds. If you don't see a plot, start by turning the p-value to raw."
              ),
              numericInput(
                inputId = "heatmapGeneNumber",
                label = "Number of Features on Heatmap",
                min = 5,
                max = 2000,
                value = 50,
                step = 1
              ),
              numericInput(
                inputId = "lfcHeatmap",
                label = "Log2 Fold Change Threshold:",
                value = 0,
                min = 0,
                max = 10,
                step = 0.25
              ),
              selectInput(inputId = "pTypeHeatmap", choices = c("FDR", "Raw"), label = "P-Value:", selected = "Raw"),
              selectInput(
                inputId = "pThresholdHeatmap",
                choices = c(1.0, 0.1, 0.05, 0.01, 0.001, 0.0001, 0.00001),
                label = "P-Value Threshold:",
                selected = 0.05
              ),
              selectInput(
                inputId = "heatmapFeatureDirection",
                label = "Feature DE direction",
                choices = c("Both", "Up-regulated", "Down-regulated"),
                selected = "Both",
                multiple = FALSE
              ),
              uiOutput(outputId = "nrPeptidesHeatmapUI")
            ),
            conditionalPanel(
              condition = "output.test == 'CountQC' || output.test == 'CrisprCountQC'",
              helpText(
                "Features are selected by standard deviation (variability across samples). More variable features will be shown."
              ),
              numericInput(
                inputId = "heatmapGeneNumberCountQC",
                label = "Number of Features on Heatmap",
                min = 5,
                max = 5000,
                value = 2000,
                step = 10
              ),
              helpText("Plotting > 1000 genes will take a few moments...")
            ),
            conditionalPanel(
              condition = "output.test == 'CrisprCountQC'",
              selectizeInput(
                inputId = "heatmapExcludeGuides",
                label = "Exclude genes/guides:",
                multiple = TRUE,
                choices = NULL,
                selected = NULL
              )
            ),

            hr(style = "border-top: 1px solid #000000;"),
            h4(tagList(values_span("Count"), " settings")),
            selectInput(
              inputId = "heatmapCounts",
              label = tagList("Select ", values_span("count method"), " to plot"),
              choices = "",
              selected = ""
            ),
            selectInput(
              inputId = "heatmapBatch",
              label = tagList("Apply a batch-correction to the ", values_span("counts"), "?"),
              choices = "",
              multiple = FALSE
            ),
            selectInput(
              inputId = "heatmapDesign",
              label = "Design factor to preserve during batch correction",
              choices = "",
              multiple = FALSE
            ),
            helpText(
              "The design factor tells removeBatchEffect which biological signal to protect. For two-factor DE this is locked to the primary grouping; for CountQC/Crispr you can pick any factor."
            ),
            checkboxInput(
              inputId = "heatmapLog2",
              label = tagList("Log2 transform ", values_span("counts"), "?"),
              value = TRUE
            ),
            helpText(tagList("Only applies to ", values_span("counts"), " not already in log space.")),
            radioButtons(
              inputId = "heatmapZScore",
              label = "Centre or use Z-Scores?",
              choices = c("None", "Centred", "Z-Score"),
              selected = "Centred"
            ),
            helpText(tagList("Calculates per-gene Z-Scores. Works on any ", values_span("count method"), ".")),

            hr(style = "border-top: 1px solid #000000;"),
            h4("Sample aggregation"),
            checkboxInput(
              inputId = "heatmapShowMeans",
              label = "Show per-condition aggregation (instead of individual samples)",
              value = FALSE
            ),
            conditionalPanel(
              condition = "input.heatmapShowMeans == true",
              radioButtons(
                inputId = "heatmapAggMethod",
                label = "Aggregation method:",
                choices = c("Mean", "Median"),
                selected = "Mean",
                inline = TRUE
              ),
              helpText(
                "When enabled, samples are grouped by the first selected factor and their aggregated expression is displayed."
              ),
              helpText(
                "Additionally, not all secondary factors will be addable to the heatmap annotation (since there can be multiple per merged group)."
              )
            ),
          ),

          tabPanel(
            title = "Sample ratios",
            helpText(
              tagList(
                "A sample ratio is, per feature, the mean log2 value of the numerator samples minus the mean log2 value of the denominator samples, taken from the ",
                values_span("count method"),
                " and batch correction chosen under Feature settings and always on the log2 scale. It carries no statistics. A ratio keeps the settings it was added with. The ratios are plotted on the Ratios heatmap, next to each contrast's log2 fold change."
              )
            ),
            textInput(
              inputId = "heatmapRatioName",
              label = "Ratio name",
              value = "",
              placeholder = "e.g. KO_rep1_vs_WT"
            ),
            selectizeInput(
              inputId = "heatmapRatioNumerator",
              label = "Numerator sample(s)",
              choices = NULL,
              multiple = TRUE,
              options = list(placeholder = "Select samples", plugins = list("remove_button"))
            ),
            selectizeInput(
              inputId = "heatmapRatioDenominator",
              label = "Denominator sample(s)",
              choices = NULL,
              multiple = TRUE,
              options = list(placeholder = "Select samples", plugins = list("remove_button"))
            ),
            actionButton(inputId = "heatmapRatioAdd", label = "Add ratio", icon = icon("plus")),
            hr(style = "border-top: 1px solid #000000;"),
            uiOutput("heatmapRatioListUI"),
            selectizeInput(
              inputId = "heatmapRatioRemove",
              label = "Remove ratio(s)",
              choices = NULL,
              multiple = TRUE
            ),
            actionButton(inputId = "heatmapRatioRemoveBtn", label = "Remove selected", icon = icon("trash"))
          ),

          tabPanel(
            title = "Heatmap settings",
            helpText(
              "Select the factors to add as annotations. Click and drag to change their order. Sample order is determined by sorting in the factor orders. The first factor is considered the 'main' one and you can change order/remove groups using the bucket below."
            ),
            uiOutput(outputId = "heatmapColumnSelectUI", inline = TRUE),
            uiOutput(outputId = "clusterWarningProteomics", inline = TRUE),
            splitLayout(
              checkboxInput(inputId = "clusterColsHeatmap", label = "Cluster samples?", value = TRUE),
              checkboxInput(inputId = "showClusterColDend", label = "Show sample dendrogram?", value = TRUE)
            ),
            splitLayout(
              checkboxInput(inputId = "clusterRowsHeatmap", label = "Cluster features?", value = TRUE),
              checkboxInput(inputId = "showClusterRowDend", label = "Show feature dendrogram?", value = TRUE)
            ),
            tags$b("Turn off/on names of rows/columns"),
            splitLayout(
              checkboxInput(inputId = "colnamesHeatmap", label = "Show sample names?", value = TRUE),
              checkboxInput(inputId = "geneNamesHeatmap", label = "Show feature names?", value = TRUE)
            ),
            uiOutput("fb_label_mode_heatmap"),

            hr(style = "border-top: 1px solid #000000;"),
            h4("Groups to plot"),
            helpText("Drag and drop groups in order to be plotted"),
            lapply(1:10, function(i) {
              uiOutput(paste0("heatmapBucket", i))
            })
          ),

          tabPanel(
            title = "Figure settings",
            h4("Heatmap colours"),
            splitLayout(
              colourpicker::colourInput(
                inputId = "heatmapColourBlue",
                label = "Low",
                value = "dodgerblue4",
                width = "85%"
              ),
              colourpicker::colourInput(inputId = "heatmapColourWhite", label = "Mid", value = "white", width = "85%"),
              colourpicker::colourInput(
                inputId = "heatmapColourRed",
                label = "High",
                value = "firebrick4",
                width = "85%"
              ),
              cellArgs = list(style = "overflow: visible;")
            ),
            splitLayout(
              numericInput(
                inputId = "heatmapAtLow",
                label = "Low break",
                min = -10,
                max = 10,
                value = -1,
                step = 0.5,
                width = "85%"
              ),
              numericInput(
                inputId = "heatmapAtMid",
                label = "Mid break",
                min = -10,
                max = 10,
                value = 0,
                step = 0.5,
                width = "85%"
              ),
              numericInput(
                inputId = "heatmapAtHigh",
                label = "High break",
                min = -10,
                max = 10,
                value = 1,
                step = 0.5,
                width = "85%"
              ),
              cellArgs = list(style = "overflow: visible;")
            ),
            selectInput(
              inputId = "heatmapLimitCPalette",
              label = "Or, select palette",
              choices = c("None", rownames(brewer.pal.info)[which(brewer.pal.info$category %in% c("div", "seq"))]),
              selected = ""
            ),
            checkboxInput(inputId = "heatmapLimitCPaletteRev", "Reverse palette", value = FALSE),
            splitLayout(
              colourpicker::colourInput(
                inputId = "cellBorderColourHeatmap1",
                label = "Anno. border colour",
                value = "black",
                width = "85%",
                palette = "limited"
              ),
              sliderInput(
                inputId = "cellBorderSizeHeatmap1",
                label = "Anno. border size",
                min = 0,
                max = 20,
                value = 5,
                step = 1,
                ticks = F,
                width = "85%"
              ),
            ),
            splitLayout(
              colourpicker::colourInput(
                inputId = "cellBorderColourHeatmap2",
                label = "Cell border colour",
                value = "black",
                width = "85%",
                palette = "limited"
              ),
              sliderInput(
                inputId = "cellBorderSizeHeatmap2",
                label = "Cell border size",
                min = 0,
                max = 20,
                value = 2,
                step = 1,
                ticks = F,
                width = "85%"
              ),
            ),
            splitLayout(
              sliderInput(
                inputId = "textSizeHeatmap",
                label = "Figure Font Size",
                min = 4,
                max = 30,
                value = 12,
                step = 0.5,
                width = "85%",
                ticks = FALSE
              ),
              sliderInput(
                inputId = "figWidthHeatmap",
                label = "Figure Width",
                min = 100,
                max = 2000,
                value = 800,
                step = 10,
                width = "85%",
                ticks = FALSE
              ),
              sliderInput(
                inputId = "figHeightHeatmap",
                label = "Figure Height",
                min = 100,
                max = 2000,
                value = 800,
                step = 10,
                width = "85%",
                ticks = FALSE
              )
            ),
            legend_offset_ui("heatmap")
          ),

          tabPanel(
            title = "Download",
            h4(tagList("Download ", values_span("Count"), " Tables")),
            downloadButton(
              outputId = "dlTable_heatmapDE",
              label = tagList("Download DE Features ", values_span("Counts"))
            ),
            helpText(
              tagList(
                "Downloads ",
                values_span("counts"),
                " from the DE Features heatmap (whichever view you have selected: Both, Up, or Down)."
              )
            ),
            checkboxInput(
              inputId = "includeDEStatsHeatmap",
              label = tagList("Include DE statistics in ", values_span("count"), " downloads?"),
              value = FALSE
            ),
            helpText(tagList("Adds log2FC, p-value, and FDR columns to downloaded ", values_span("count"), " files.")),
            br(),
            downloadButton(
              outputId = "dlTable_heatmapCustom",
              label = tagList("Download Custom Heatmap ", values_span("Counts"))
            ),
            helpText(tagList("Downloads ", values_span("counts"), " from the Custom heatmap.")),
            br(),
            downloadButton(
              outputId = "dlTable_heatmapGO",
              label = tagList("Download GO Heatmap ", values_span("Counts"))
            ),
            helpText(tagList("Downloads ", values_span("counts"), " from the GO term heatmap.")),
            br(),
            downloadButton(
              outputId = "dlTable_heatmapKEGG",
              label = tagList("Download KEGG Heatmap ", values_span("Counts"))
            ),
            helpText(tagList("Downloads ", values_span("counts"), " from the KEGG pathway heatmap.")),
            br(),
            downloadButton(outputId = "dlTable_heatmapRatios", label = "Download Ratio Heatmap Values"),
            helpText("Downloads the log2 ratios shown on the Ratios heatmap."),
            hr(style = "border-top: 1px solid #000000;"),
            h4("Download Heatmap Plots"),
            helpText("Whichever heatmap you are currently viewing will be the one downloaded."),
            downloadButton(outputId = "dlPlot_heatmapDE", label = "Download DE Features Heatmap"),
            br(),
            br(),
            downloadButton(outputId = "dlPlot_heatmapCustom", label = "Download Custom Heatmap"),
            br(),
            br(),
            downloadButton(outputId = "dlPlot_heatmapGO", label = "Download GO Heatmap"),
            br(),
            br(),
            downloadButton(outputId = "dlPlot_heatmapKEGG", label = "Download KEGG Heatmap"),
            br(),
            br(),
            downloadButton(outputId = "dlPlot_heatmapRatios", label = "Download Ratio Heatmap"),
            hr(style = "border-top: 1px solid #000000;"),
            h4("Download Settings"),
            splitLayout(
              selectInput(
                inputId = "heatmapDownloadFormat",
                label = "Format",
                choices = c("PDF", "SVG", "PNG"),
                selected = "PDF"
              ),
              selectInput(inputId = "heatmapDPI", label = "DPI", choices = c(72, 150, 300, 600, 1000), selected = 600)
            ),
            textInput(
              inputId = "heatmapFilename",
              label = "Enter filename",
              value = "heatmap",
              placeholder = "up_regulated_heatmap"
            ),
            selectInput(
              inputId = "heatmapFont",
              label = "Font",
              choices = c("serif", "sans", "mono"),
              selected = "sans"
            )
          )
        )
      )
    ),
    column(
      width = 8,
      box(
        title = "Heatmaps",
        width = NULL,
        solidHeader = TRUE,
        status = "primary",
        tabsetPanel(
          id = "sig",
          tabPanel(
            title = uiOutput("heatmapTabTitle", inline = TRUE),
            textOutput("heatmapDesignBoth Directions"),
            br(),
            withSpinner(
              plotOutput("heatmapDEFeatures", inline = TRUE),
              color = "#6E8D9E"
            ),
            textOutput("hGNDE")
          ),

          tabPanel(
            title = "Custom",
            column(
              width = 3,
              helpText(
                "Plot the expression of any feature detected, irrespective of the DE test. Requires at least three features."
              ),
              conditionalPanel(
                condition = "output.test == 'CrisprCountQC'",
                helpText("Per guide or per gene is set under Settings > Feature settings > Feature level.")
              ),
              uiOutput("fb_search_mode_heatmap"),
              selectizeInput(
                inputId = "fb_select_heatmap",
                label = "Features to heatmap:",
                multiple = TRUE,
                choices = NULL,
                selected = NULL,
                options = list(
                  placeholder = 'Select features',
                  plugins = list('remove_button', 'drag_drop', 'restore_on_backspace', 'clear_button')
                )
              ),
              textAreaInput(
                inputId = "fb_text_heatmap",
                label = "Or, paste list of features:",
                placeholder = "feature1 feature2 feature3 feature4 ",
                cols = 1
              ),
              fb_pattern_ui("heatmap"),
              textAreaInput(
                inputId = "heatmapCustomTitle",
                label = "Enter a title for the heatmap",
                value = "Custom Heatmap"
              ),
              hr(style = "border-top: 1px solid #000000;"),
              h4("Feature Bucket"),
              uiOutput("fb_bucket_heatmap"),
              actionButton(inputId = "fb_reset_heatmap", label = "Empty the bucket?", icon = icon("bucket")),
            ),
            column(
              width = 9,
              withSpinner(
                plotOutput(paste0("heatmapCustom"), inline = TRUE),
                color = "#6E8D9E"
              )
            )
          ),
          tabPanel(
            title = "Ratios",
            column(
              width = 3,
              helpText(
                "Plot the sample ratios defined under Settings > Sample ratios and the contrasts' log2 fold changes, for the features that vary most across them or have the largest ratio. Requires at least two features."
              ),
              selectizeInput(
                inputId = "heatmapRatioPlot",
                label = "Ratios to plot",
                choices = NULL,
                multiple = TRUE
              ),
              numericInput(
                inputId = "heatmapRatioTopN",
                label = "Number of features",
                value = 50,
                min = 2,
                max = 2000,
                step = 1
              ),
              selectInput(
                inputId = "heatmapRatioRank",
                label = "Rank features by",
                choices = c("Variance across ratios" = "variance", "Largest absolute ratio" = "absolute"),
                selected = "variance"
              ),
              numericInput(
                inputId = "heatmapRatioLimit",
                label = "Colour scale limit (+/- log2 ratio)",
                value = 2,
                min = 0.1,
                step = 0.5
              ),
              helpText("The colours and palette follow Figure settings; the breaks are symmetric around 0.")
            ),
            column(
              width = 9,
              withSpinner(
                plotOutput("heatmapRatios", inline = TRUE),
                color = "#6E8D9E"
              )
            )
          ),
          tabPanel(
            title = "GO",
            column(
              width = 3,
              helpText(
                "Plot the expression of features annotated to a given GO term (irrespective of p-value from the DE test)."
              ),
              selectizeInput(
                inputId = "heatmapGoInput",
                label = "Select the GO Term you wish to plot",
                choices = NULL,
                selected = NULL
              ),
              actionButton(
                inputId = "heatmapGoGo",
                label = "Fetch GO term genes",
                icon = icon("search")
              ),
              uiOutput("heatmapGoInfo"),
              hr(),
              h5("Subsetting"),
              conditionalPanel(
                condition = "output.test == 'RNASeq'",
                checkboxInput(
                  inputId = "heatmapGoDEOnly",
                  label = "Show only DE genes",
                  value = FALSE
                ),
                conditionalPanel(
                  condition = "input.heatmapGoDEOnly == true",
                  numericInput(
                    inputId = "heatmapGoLFC",
                    label = "Log2 Fold Change Threshold:",
                    value = 0,
                    min = 0,
                    max = 10,
                    step = 0.25
                  ),
                  selectInput(
                    inputId = "heatmapGoPType",
                    choices = c("FDR", "Raw"),
                    label = "P-Value:",
                    selected = "FDR"
                  ),
                  selectInput(
                    inputId = "heatmapGoPThreshold",
                    choices = c(1.0, 0.1, 0.05, 0.01, 0.001, 0.0001, 0.00001),
                    label = "P-Value Threshold:",
                    selected = 0.05
                  )
                )
              ),
              uiOutput("heatmapGOUI2")
            ),
            column(
              width = 9,
              withSpinner(
                plotOutput(paste0("heatmapGO"), inline = TRUE),
                color = "#6E8D9E"
              )
            )
          ),
        )
      )
    )
  )
)
