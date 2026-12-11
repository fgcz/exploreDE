tabItem(
  tabName = "multiScatterTab",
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
          "Plots one contrast's log2 ratios against another's, one point per
          feature. For SAINTexpress results, the log2 ratio is log2_EFCs and the
          FDR is BFDR. The dashed line is where both contrasts agree."
        ),
        tags$p(
          "Colour by significance class: A feature is significant in a contrast
          when its FDR is at most the cut-off and its absolute log2 ratio at
          least the log2 cut-off. Colour by lower FDR shades each feature by the
          smaller of its two FDRs."
        ),
        tags$p(
          "Click and drag over points on the Static plot to label them; the table
          under the plot lists them. 'Keep brushed labels' adds them to the
          features to label, so they stay when the box is cleared or moved."
        ),
        tags$p(
          "SAINTexpress reports only the proteins seen with each bait, so some
          features are in one contrast only. They are left out unless 'Show
          features in one contrast only' is ticked; then they are drawn hollow,
          at 0 on the axis of the contrast without them."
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
            selectInput(inputId = "multiScatterX", label = "Contrast on the x axis:", choices = NULL),
            selectInput(inputId = "multiScatterY", label = "Contrast on the y axis:", choices = NULL),
            splitLayout(
              numericInput(
                inputId = "multiScatterFDR",
                label = "FDR cut-off",
                value = 0.05,
                min = 0,
                max = 1,
                step = 0.01,
                width = "90%"
              ),
              numericInput(
                inputId = "multiScatterLFC",
                label = "|log2 ratio| cut-off",
                value = 0,
                min = 0,
                step = 0.5,
                width = "90%"
              )
            ),
            radioButtons(
              inputId = "multiScatterColourBy",
              label = "Colour by:",
              choices = c("Significance class" = "class", "Lower FDR" = "fdr"),
              selected = "class",
              inline = TRUE
            ),
            checkboxInput(
              inputId = "multiScatterKeepMissing",
              label = "Show features in one contrast only (on its axis)",
              value = FALSE
            ),
            hr(),
            uiOutput("fb_search_mode_multiScatter"),
            uiOutput("fb_label_mode_multiScatter"),
            selectizeInput(
              inputId = "multiScatterGenes",
              label = "Features to label:",
              multiple = TRUE,
              choices = NULL,
              selected = NULL,
              options = list(
                placeholder = "Select features",
                plugins = list("remove_button", "restore_on_backspace", "clear_button")
              )
            ),
            textAreaInput(
              inputId = "multiScatterGenesText",
              label = "Or, paste list of features:",
              placeholder = "feature1 feature2 feature3",
              cols = 1,
              rows = 2,
              resize = "vertical"
            ),
            numericInput(
              inputId = "multiScatterLabelMaxOverlap",
              label = "Number of max overlapping labels",
              min = 1,
              max = 1e4,
              value = 10,
              step = 1,
              width = "50%"
            ),
            helpText(
              "Labels overlapping more than this many others are left out. Raising it labels more
              features, but can take a very long time to draw when many are brushed."
            )
          ),
          tabPanel(
            title = "Size & Colours",
            h4("Significance class colours"),
            splitLayout(
              colourpicker::colourInput(
                inputId = "multiScatterColBoth",
                label = "Significant in both",
                value = "#7B3294",
                width = "85%"
              ),
              colourpicker::colourInput(
                inputId = "multiScatterColNeither",
                label = "Neither",
                value = "#B3B3B3",
                width = "85%"
              )
            ),
            splitLayout(
              colourpicker::colourInput(
                inputId = "multiScatterColX",
                label = "x-axis contrast only",
                value = "#D95F02",
                width = "85%"
              ),
              colourpicker::colourInput(
                inputId = "multiScatterColY",
                label = "y-axis contrast only",
                value = "#1B9E77",
                width = "85%"
              )
            ),
            h4("Lower FDR colours"),
            splitLayout(
              selectInput(
                inputId = "multiScatterFdrPalette",
                label = "Palette",
                choices = c("Plasma", "Viridis", "Inferno", "YlOrRd", "Reds", "Blues", "Purples", "Greens"),
                selected = "Plasma",
                width = "85%"
              ),
              checkboxInput(inputId = "multiScatterFdrReverse", label = "Reverse", value = FALSE)
            ),
            helpText("From the least significant to the most: Plasma runs from yellow to dark purple."),
            hr(),
            splitLayout(
              sliderInput(
                inputId = "multiScatterPointSize",
                label = "Point size",
                min = 0.2,
                max = 6,
                value = 1.5,
                step = 0.1,
                width = "85%",
                ticks = FALSE
              ),
              sliderInput(
                inputId = "multiScatterAlpha",
                label = "Opacity",
                min = 0.1,
                max = 1,
                value = 0.7,
                step = 0.05,
                width = "85%",
                ticks = FALSE
              )
            ),
            splitLayout(
              sliderInput(
                inputId = "multiScatterTextSize",
                label = "Figure Font Size",
                min = 4,
                max = 30,
                value = 12,
                step = 0.5,
                width = "85%",
                ticks = FALSE
              ),
              sliderInput(
                inputId = "multiScatterWidth",
                label = "Figure Width",
                min = 200,
                max = 2000,
                value = 750,
                step = 10,
                width = "85%",
                ticks = FALSE
              ),
              sliderInput(
                inputId = "multiScatterHeight",
                label = "Figure Height",
                min = 200,
                max = 2000,
                value = 600,
                step = 10,
                width = "85%",
                ticks = FALSE
              )
            )
          ),
          tabPanel(
            title = "Download",
            selectInput(
              inputId = "multiScatterDlFormat",
              label = "Select format",
              choices = c("PDF", "SVG", "PNG"),
              selected = "PDF"
            ),
            selectInput(
              inputId = "multiScatterDlDPI",
              label = "PNG DPI",
              choices = c(72, 150, 300, 600, 1000),
              selected = 600
            ),
            textInput(inputId = "multiScatterDlName", label = "Enter filename", value = "ContrastScatter"),
            downloadButton(outputId = "multiScatterDlPlot", label = "Download Scatter"),
            br(),
            br(),
            downloadButton(outputId = "multiScatterDlTable", label = "Download Data (Excel)")
          )
        )
      )
    ),
    column(
      width = 9,
      box(
        title = "Contrast Scatter",
        width = NULL,
        solidHeader = TRUE,
        status = "success",
        tabsetPanel(
          tabPanel(
            title = "Static",
            helpText(
              "Click and drag over points to label them. 'Keep brushed labels' adds them to the
              features to label (the paste box); 'Clear labels' empties it and the picker."
            ),
            actionButton(inputId = "multiScatterKeepBrushed", label = "Keep brushed labels", icon = icon("thumbtack")),
            actionButton(inputId = "multiScatterClearLabels", label = "Clear labels", icon = icon("eraser")),
            br(),
            br(),
            plotOutput(
              outputId = "multiScatterPlot",
              inline = TRUE,
              brush = brushOpts(id = "multiScatterBrush", resetOnNew = FALSE)
            ),
            DT::dataTableOutput(outputId = "multiScatterBrushTable")
          ),
          tabPanel(
            title = "Interactive",
            helpText("Hover over a point for the feature and both contrasts' values."),
            plotly::plotlyOutput(outputId = "multiScatterPlotly", inline = TRUE, height = "auto")
          )
        )
      ),
      box(
        title = "Data",
        width = NULL,
        solidHeader = TRUE,
        status = "success",
        collapsible = TRUE,
        DT::dataTableOutput(outputId = "multiScatterTable")
      )
    )
  )
)
