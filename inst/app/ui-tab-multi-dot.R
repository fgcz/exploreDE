tabItem(
  tabName = "multiDotTab",
  fluidRow(
    column(
      width = 3,
      box(
        title = "Info",
        width = NULL,
        solidHeader = TRUE,
        status = "success",
        collapsible = TRUE,
        collapsed = TRUE,
        tags$p(
          "A dot per feature and contrast, as ProHits-Viz draws them for AP-MS
          data. A contrast that does not report a feature has no dot."
        ),
        tags$p(
          "ProHits-Viz encoding (SAINTexpress results, which have avgAbd): The
          fill is the abundance (avgAbd, capped at 'Abundance cap'), the size
          the abundance relative to the feature's highest across the contrasts
          shown, and the border the FDR (BFDR) tier. prolfquapp runs SAINTexpress
          on log2 intensities, so avgAbd is on the log2 scale, and the size is
          2^(avgAbd - the highest): 1 for the highest, 0.25 for a quarter of it."
        ),
        tags$p(
          "Otherwise: The fill is the log2 ratio, the size -log10 FDR (an FDR of
          0 is taken as a tenth of the smallest FDR above 0), and the border the
          FDR tier. The log2 ratio colours diverge around 0, so the sign shows:
          SAINTexpress log2 ratios are nearly all above 0, so its dots are mostly
          the high colour."
        ),
        tags$p(
          "Border: The FDR tier, set by 'FDR tier 1' and 'FDR tier 2' (BFDR for
          SAINTexpress). Black: FDR at most tier 1; grey: at most tier 2; light
          grey: above. Its colours and width are under 'Size & Colours', where
          the border can be turned off, as can the grid lines."
        ),
        tags$p(
          "Features: The top N of each contrast, by FDR, then by absolute log2
          ratio; or a list of your own."
        )
      ),
      box(
        title = "Settings",
        width = NULL,
        solidHeader = TRUE,
        status = "success",
        tabsetPanel(
          tabPanel(
            title = "Main settings",
            radioButtons(
              inputId = "multiDotSource",
              label = "Features:",
              choices = c("Top N per contrast" = "top", "My list" = "custom"),
              selected = "top",
              inline = TRUE
            ),
            conditionalPanel(
              condition = "input.multiDotSource == 'top'",
              numericInput(
                inputId = "multiDotN",
                label = "Features per contrast",
                value = 10,
                min = 1,
                max = 200,
                step = 1,
                width = "60%"
              ),
              checkboxInput(
                inputId = "multiDotOnlySig",
                label = "Only features with FDR at most the lower tier",
                value = FALSE
              )
            ),
            conditionalPanel(
              condition = "input.multiDotSource == 'custom'",
              uiOutput("fb_search_mode_multiDot"),
              selectizeInput(
                inputId = "multiDotGenes",
                label = "Features:",
                multiple = TRUE,
                choices = NULL,
                selected = NULL,
                options = list(
                  placeholder = "Select features",
                  plugins = list("remove_button", "drag_drop", "restore_on_backspace", "clear_button")
                )
              ),
              textAreaInput(
                inputId = "multiDotGenesText",
                label = "Or, paste list of features:",
                placeholder = "feature1 feature2 feature3",
                cols = 1,
                rows = 2,
                resize = "vertical"
              )
            ),
            uiOutput("fb_label_mode_multiDot"),
            hr(),
            uiOutput("multiDotProhitsUI"),
            splitLayout(
              numericInput(
                inputId = "multiDotTier1",
                label = "FDR tier 1",
                value = 0.01,
                min = 0,
                max = 1,
                step = 0.01,
                width = "90%"
              ),
              numericInput(
                inputId = "multiDotTier2",
                label = "FDR tier 2",
                value = 0.05,
                min = 0,
                max = 1,
                step = 0.01,
                width = "90%"
              )
            ),
            checkboxInput(inputId = "multiDotClusterRows", label = "Cluster features", value = TRUE),
            checkboxInput(inputId = "multiDotClusterCols", label = "Cluster contrasts", value = FALSE)
          ),
          tabPanel(
            title = "Size & Colours",
            numericInput(
              inputId = "multiDotCap",
              label = "Abundance cap (empty: 95th centile)",
              value = NA,
              min = 0,
              width = "60%"
            ),
            selectInput(
              inputId = "multiDotPalette",
              label = "Abundance colours (ProHits-Viz)",
              choices = c("Blues", "Reds", "Greens", "Purples", "Oranges", "Greys", "YlOrRd", "YlGnBu"),
              selected = "Blues",
              width = "60%"
            ),
            tags$b("log2 ratio colours (without ProHits-Viz), around 0"),
            splitLayout(
              colourpicker::colourInput(inputId = "multiDotRatioLow", label = "Low", value = "#2166AC", width = "85%"),
              colourpicker::colourInput(inputId = "multiDotRatioMid", label = "0", value = "#FFFFFF", width = "85%"),
              colourpicker::colourInput(
                inputId = "multiDotRatioHigh",
                label = "High",
                value = "#B2182B",
                width = "85%"
              ),
              cellArgs = list(style = "overflow: visible;")
            ),
            hr(),
            checkboxInput(inputId = "multiDotBorder", label = "Border shows the FDR tier", value = TRUE),
            conditionalPanel(
              condition = "input.multiDotBorder",
              splitLayout(
                colourpicker::colourInput(
                  inputId = "multiDotBorder1",
                  label = "\u2264 tier 1",
                  value = "#000000",
                  width = "85%"
                ),
                colourpicker::colourInput(
                  inputId = "multiDotBorder2",
                  label = "\u2264 tier 2",
                  value = "#737373",
                  width = "85%"
                ),
                colourpicker::colourInput(
                  inputId = "multiDotBorder3",
                  label = "Above",
                  value = "#D9D9D9",
                  width = "85%"
                ),
                cellArgs = list(style = "overflow: visible;")
              ),
              numericInput(
                inputId = "multiDotBorderWidth",
                label = "Border width",
                value = 1,
                min = 0,
                max = 5,
                step = 0.25,
                width = "60%"
              )
            ),
            hr(),
            radioButtons(
              inputId = "multiDotGrid",
              label = "Grid lines:",
              choices = c("Both" = "both", "Rows" = "rows", "Columns" = "columns", "None" = "none"),
              selected = "both",
              inline = TRUE
            ),
            conditionalPanel(
              condition = "input.multiDotGrid != 'none'",
              splitLayout(
                colourpicker::colourInput(
                  inputId = "multiDotGridColour",
                  label = "Grid colour",
                  value = "#EBEBEB",
                  width = "85%"
                ),
                numericInput(
                  inputId = "multiDotGridWidth",
                  label = "Grid width",
                  value = 0.5,
                  min = 0.1,
                  max = 3,
                  step = 0.1,
                  width = "85%"
                ),
                cellArgs = list(style = "overflow: visible;")
              )
            ),
            hr(),
            sliderInput(
              inputId = "multiDotMaxSize",
              label = "Largest dot",
              min = 1,
              max = 20,
              value = 6,
              step = 0.5,
              width = "85%",
              ticks = FALSE
            ),
            splitLayout(
              sliderInput(
                inputId = "multiDotTextSize",
                label = "Figure Font Size",
                min = 4,
                max = 30,
                value = 12,
                step = 0.5,
                width = "85%",
                ticks = FALSE
              ),
              sliderInput(
                inputId = "multiDotWidth",
                label = "Figure Width",
                min = 200,
                max = 2000,
                value = 600,
                step = 10,
                width = "85%",
                ticks = FALSE
              ),
              sliderInput(
                inputId = "multiDotHeight",
                label = "Figure Height",
                min = 200,
                max = 3000,
                value = 800,
                step = 10,
                width = "85%",
                ticks = FALSE
              )
            )
          ),
          tabPanel(
            title = "Download",
            selectInput(
              inputId = "multiDotDlFormat",
              label = "Select format",
              choices = c("PDF", "SVG", "PNG"),
              selected = "PDF"
            ),
            selectInput(
              inputId = "multiDotDlDPI",
              label = "PNG DPI",
              choices = c(72, 150, 300, 600, 1000),
              selected = 600
            ),
            textInput(inputId = "multiDotDlName", label = "Enter filename", value = "DotPlot"),
            downloadButton(outputId = "multiDotDlPlot", label = "Download Dot Plot"),
            br(),
            br(),
            downloadButton(outputId = "multiDotDlTable", label = "Download Data (Excel)")
          )
        )
      )
    ),
    column(
      width = 9,
      box(
        title = "Dot Plot",
        width = NULL,
        solidHeader = TRUE,
        status = "success",
        plotOutput(outputId = "multiDotPlot", inline = TRUE)
      )
    )
  )
)
