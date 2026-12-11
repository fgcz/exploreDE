## Sys.setenv(SHINYPROXY_USERNAME=Sys.getenv("USER"))

# JLR 2025 employee and project restrictions, username coming from app.R, projectFromUrl from above, be careful that ldap-utils in installed in bash and you can access LDAP (certificate installed?)
username <- Sys.getenv("SHINYPROXY_USERNAME")

cat("loading packages...\n\n")
packagesToLoad <- c(
  "shiny",
  "shinydashboard",
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2",
  "ggpubr",
  "plotly",
  "SummarizedExperiment",
  "DESeq2",
  "RColorBrewer",
  "grid",
  "ComplexHeatmap",
  "clusterProfiler",
  "DT",
  "colourpicker",
  "circlize",
  "kableExtra",
  "ggrepel",
  "sortable",
  "waiter",
  "ggprism",
  "ggbeeswarm",
  "rstatix",
  "parallel",
  "shinycssloaders",
  "shinyjs",
  "GGally",
  "Matrix",
  "matrixStats",
  "fresh",
  "openxlsx",
  "dendextend",
  "officer"
)
invisible(lapply(packagesToLoad, function(pkg) {
  suppressPackageStartupMessages(suppressWarnings(library(pkg, character.only = TRUE, quietly = TRUE)))
}))
cat("... packages loaded!")
# Ensure shiny::validate is not masked by jsonlite::validate
validate <- shiny::validate
# Allow larger uploads for user-supplied .h5ad datasets (BYO data, M2).
options(shiny.maxRequestSize = 1000 * 1024^2)
if (file.exists("/srv/shiny-server/fgcz_apps/telemetry_module.R")) {
  source("/srv/shiny-server/fgcz_apps/telemetry_module.R")
}

# Source package R/ helpers at startup (dev mode — no install required).
# Provides global definitions of the conversion / plotting helpers.
# server-*.R files are source()d with local = TRUE; they pass session state
# (input, the feature bucket) to these helpers as arguments.
r_dir <- if (dir.exists("../../R")) {
  "../../R"
} else if (dir.exists("R")) {
  "R"
} else {
  NULL
}
if (!is.null(r_dir)) {
  r_files <- list.files(r_dir, pattern = "\\.R$", full.names = TRUE)
  invisible(lapply(r_files, source))
  cat("sourced", length(r_files), "R/ helper file(s) from", r_dir, "\n")
} else if (
  nzchar(system.file("app", package = "exploreDE")) &&
    identical(normalizePath(getwd()), normalizePath(system.file("app", package = "exploreDE")))
) {
  # The installed package's own app (exploreDE(), or runApp() on system.file("app", package = "exploreDE")): R/ is
  # not shipped, so put the package's functions, internal helpers included, on the search path instead.
  # A run that ended before onStop leaves its copy behind; drop it, so this run sees the installed version only.
  while ("exploreDE:app" %in% search()) {
    detach("exploreDE:app", character.only = TRUE)
  }
  # Without the namespace's own metadata: with .__NAMESPACE__. on the search path, R takes the attached copy for a
  # namespace, and with the byte-code compiler on the app then spends most of its time in full garbage collections
  # (a dataset load 5 times slower, minutes on a slow machine).
  local({
    ns <- asNamespace("exploreDE")
    objects <- setdiff(ls(ns, all.names = TRUE), c(".__NAMESPACE__.", ".__S3MethodsTable__.", ".packageName"))
    attach(mget(objects, envir = ns), name = "exploreDE:app", warn.conflicts = FALSE)
  })
  shiny::onStop(function() {
    if ("exploreDE:app" %in% search()) detach("exploreDE:app", character.only = TRUE)
  })
}

# ═══════════════════════════════════════════════════════════════════════════
# CONTAINER RESOURCE USAGE (header badge)
# ═══════════════════════════════════════════════════════════════════════════

#' First line of a file, or NULL when it cannot be read.
first_line <- function(file) {
  if (!file.exists(file)) {
    return(NULL)
  }
  tryCatch(readLines(file, n = 1L, warn = FALSE), error = function(e) NULL)
}

#' Numeric value of `key` in a "key value" file such as memory.stat or cpu.stat.
keyed_value <- function(file, key) {
  lines <- tryCatch(readLines(file, warn = FALSE), error = function(e) character(0))
  hit <- grep(paste0("^", key, " "), lines, value = TRUE)
  if (length(hit) == 0) {
    return(NA_real_)
  }
  suppressWarnings(as.numeric(sub(paste0("^", key, " "), "", hit[1])))
}

#' Number of CPUs in a cpuset list such as "0-7,16-23".
cpuset_count <- function(x) {
  if (is.null(x) || !nzchar(x)) {
    return(NA_real_)
  }
  parts <- strsplit(strsplit(x, ",", fixed = TRUE)[[1]], "-", fixed = TRUE)
  sum(vapply(
    parts,
    function(p) {
      p <- as.integer(p)
      if (length(p) == 2) p[2] - p[1] + 1 else 1
    },
    numeric(1)
  ))
}

#' One cgroup v2 sample of this container's memory and CPU; NULL outside a container.
container_usage_sample <- function(root = "/sys/fs/cgroup") {
  current <- suppressWarnings(as.numeric(first_line(file.path(root, "memory.current"))))
  if (length(current) == 0 || is.na(current)) {
    return(NULL)
  }
  inactive <- keyed_value(file.path(root, "memory.stat"), "inactive_file")
  used <- if (is.na(inactive)) current else max(0, current - inactive)
  limit <- suppressWarnings(as.numeric(first_line(file.path(root, "memory.max"))))
  limited <- length(limit) == 1 && !is.na(limit)
  if (!limited) {
    total <- first_line("/proc/meminfo")
    limit <- if (is.null(total)) {
      NA_real_
    } else {
      suppressWarnings(as.numeric(sub("^MemTotal:\\s+(\\d+).*$", "\\1", total))) * 1024
    }
  }
  quota <- strsplit(first_line(file.path(root, "cpu.max")) %||% "max", " ", fixed = TRUE)[[1]]
  cores <- if (length(quota) == 2 && quota[1] != "max") {
    as.numeric(quota[1]) / as.numeric(quota[2])
  } else {
    cpuset_count(first_line(file.path(root, "cpuset.cpus.effective")))
  }
  if (is.na(cores) || cores <= 0) {
    cores <- parallel::detectCores()
  }
  list(
    time = Sys.time(),
    used = used,
    limit = limit,
    limited = limited,
    cpu_usec = keyed_value(file.path(root, "cpu.stat"), "usage_usec"),
    cores = cores
  )
}

format_gb <- function(bytes) {
  gb <- bytes / 1024^3
  if (is.na(gb)) {
    "?"
  } else if (gb < 10) {
    sprintf("%.1f", gb)
  } else {
    sprintf("%.0f", gb)
  }
}


my_theme <- create_theme(
  adminlte_color(
    light_blue = "#527085"
  )
)

ui <- dashboardPage(
  dashboardHeader(
    title = "Explore DE",
    tags$li(class = "dropdown", uiOutput("container_usage")),
    tags$li(
      title = "Please include the URL to the dataset in your email.",
      a(
        href = "mailto:sequencing@fgcz.ethz.ch?subject=exploreDE-shiny-app-feedback&body=Please%20include%20the%20URL%20you%20are%20having%20issues%20with.%20Thanks!%0A%0A",
        "Request Features/Report Bugs"
      ),
      class = "dropdown"
    ),
    tags$li(
      a(
        href = "http://www.fgcz.ch",
        target = "_blank",
        img(src = "fgcz_logo.png", title = "FGCZ", height = "30px"),
        style = "padding-top:10px; padding-bottom:5px;"
      ),
      class = "dropdown"
    ),
    tags$li(
      a(
        href = "http://www.ethz.ch/en.html",
        target = "_blank",
        img(src = "eth_logo.png", title = "FGCZ", height = "22px"),
        style = "padding-top:13px; padding-bottom:10px;"
      ),
      class = "dropdown"
    ),
    tags$li(
      a(
        href = "http://www.uzh.ch/en.html",
        target = "_blank",
        img(src = "University_of_Zurich_Logo.png", title = "FGCZ", height = "30px"),
        style = "padding-top:10px; padding-bottom:5px;"
      ),
      class = "dropdown"
    )
  ),
  dashboardSidebar(
    shinyjs::useShinyjs(),
    sidebarMenuOutput("sidebarMenu")
  ),
  dashboardBody(
    if (exists("use_telemetry_js")) use_telemetry_js(),
    use_theme(my_theme),
    tags$head(
      tags$link(rel = "shortcut icon", href = "sushi.png"),
      tags$head(
        tags$style(
          HTML(
            "
            .shiny-split-layout > div {
              overflow: visible;
            }
            .box {
              box-shadow: 0 4px 8px rgba(0,0,0,0.1);
              transition: all 0.3s ease;
            }
            .box:hover {
              box-shadow: 0 8px 16px rgba(0,0,0,0.2);
            }
            .box.box-solid.box-primary>.box-header {
              color:#fff;
              background: linear-gradient(135deg, #527085 0%, #8FA9B8 100%);
            }
            .box.box-solid.box-primary{
              border-bottom-color:#527085;
              border-left-color:#527085;
              border-right-color:#527085;
              border-top-color:#527085;
            }
            .skin-blue .box.box-solid.box-success>.box-header {
              color:#fff !important;
              background: #2d7a3e !important;
              background: linear-gradient(135deg, #2d7a3e 0%, #3a9950 100%) !important;
            }
            .skin-blue .box.box-solid.box-success{
              border-bottom-color:#2d7a3e !important;
              border-left-color:#2d7a3e !important;
              border-right-color:#2d7a3e !important;
              border-top-color:#2d7a3e !important;
            }
            .content-wrapper .box.box-solid.box-success>.box-header {
              color:#fff !important;
              background: #2d7a3e !important;
              background: linear-gradient(135deg, #2d7a3e 0%, #3a9950 100%) !important;
            }
            .content-wrapper .box.box-solid.box-success{
              border-bottom-color:#2d7a3e !important;
              border-left-color:#2d7a3e !important;
              border-right-color:#2d7a3e !important;
              border-top-color:#2d7a3e !important;
            }
            .skin-blue .main-sidebar .sidebar .sidebar-menu a:hover{
              background-color: #6E8D9E;
              transition: background-color 0.3s ease;
            }
            .skin-blue .sidebar-menu > li:hover > a {
              border-left-color: #3A5060;
            }
            /* Main Header Gradient */
            .skin-blue .main-header .logo {
              background: linear-gradient(135deg, #527085 0%, #8FA9B8 100%) !important;
            }
            .skin-blue .main-header .navbar {
              background: linear-gradient(135deg, #527085 0%, #8FA9B8 100%) !important;
            }
            /* body */
            .content-wrapper, .right-side {
              background-color: #FFFFFF;
            }
            .sidebar-menu > li.header {
              font-size: 16px;
              font-weight: bold;
              color: #b8c7ce;
              padding: 10px 25px 10px 15px;
              text-shadow: 1px 1px 2px rgba(0,0,0,0.1);
            }
            /* FORCE GREEN BOXES - Must be last! */
            .box.box-success > .box-header,
            .box.box-solid.box-success > .box-header {
              background: linear-gradient(135deg, #2d7a3e 0%, #3a9950 100%) !important;
            }
            .box.box-success,
            .box.box-solid.box-success {
              border-color: #2d7a3e !important;
              border-top-color: #2d7a3e !important;
            }
            /* Green hover for multi-menu items only */
            .skin-blue .sidebar-menu li.multi-menu-item:hover > a {
              background-color: #2d7a3e !important;
              border-left-color: #2d7a3e !important;
            }
            .skin-blue .sidebar-menu li.multi-menu-item.active > a {
              background-color: #2d7a3e !important;
              border-left-color: #2d7a3e !important;
            }
            /* Green header when on multi tabs */
            body.multi-active.skin-blue .main-header .logo {
              background: linear-gradient(135deg, #2d7a3e 0%, #3a9950 100%) !important;
            }
            body.multi-active.skin-blue .main-header .navbar {
              background: linear-gradient(135deg, #2d7a3e 0%, #3a9950 100%) !important;
            }
            "
          )
        ),
        tags$script(HTML(
          "
          $(document).on('shiny:inputchanged', function(event) {
            if (event.name === 'tabs') {
              var multiTabs = ['multiDataSelectionTab', 'multiDETableTab', 'multiBoxplotTab',
                               'multiUpsetPlotTab', 'multiTilePlotTab', 'multiScatterTab', 'multiDotTab', 'multiBubbleTab',
                               'multiPathwaySelectTab', 'multiHeatmapTab', 'multiKeggTab'];
              if (multiTabs.indexOf(event.value) !== -1) {
                $('body').addClass('multi-active');
              } else {
                $('body').removeClass('multi-active');
              }
            }
          });

          // Hidden easter egg: triple-click the footer heart (#bananaHeart)
          // within 1.2s to toggle banana mode (server: input$bananaToggle).
          (function () {
            var n = 0, t = null;
            $(document).on('click', '#bananaHeart', function () {
              clearTimeout(t);
              if (++n >= 3) { n = 0; Shiny.setInputValue('bananaToggle', Date.now()); }
              t = setTimeout(function () { n = 0; }, 1200);
            });
            console.log('%c🍌  …there is a banana in here somewhere', 'font-size:13px');
          })();
        "
        ))
      )
    ),
    use_waiter(),
    # Hide the full-page loading spinner the instant the summary page's primary
    # table (settingsTable) actually renders on the client. This is a UI helper:
    # it injects a document-level `shiny:value` listener that calls
    # waiter.hide() when that output paints — event-driven, no fixed delay.
    # (Must live in the UI; called server-side it only builds an unused tag.)
    waiter::waiter_hide_on_render("settingsTable"),
    tabItems(
      source("ui-tab-landing.R", local = TRUE)$value,
      source("ui-tab-summary.R", local = TRUE)$value,
      source("ui-tab-boxplot.R", local = TRUE)$value,
      source("ui-tab-heatmap.R", local = TRUE)$value,
      source("ui-tab-ordination.R", local = TRUE)$value,
      source("ui-tab-correlation.R", local = TRUE)$value,
      source("ui-tab-colour.R", local = TRUE)$value,
      source("ui-tab-DEGTable.R", local = TRUE)$value,
      source("ui-tab-volcano.R", local = TRUE)$value,
      source("ui-tab-deQc.R", local = TRUE)$value,
      source("ui-tab-hypergeo2.R", local = TRUE)$value,
      source("ui-tab-gsea2.R", local = TRUE)$value,
      source("ui-tab-goTile.R", local = TRUE)$value,
      source("ui-tab-kegg.R", local = TRUE)$value,
      source("ui-tab-replicability.R", local = TRUE)$value,
      source("ui-tab-countQc.R", local = TRUE)$value,
      source("ui-tab-multi-data-selection.R", local = TRUE)$value,
      source("ui-tab-multi-de-table.R", local = TRUE)$value,
      source("ui-tab-multi-boxplot.R", local = TRUE)$value,
      source("ui-tab-multi-upset.R", local = TRUE)$value,
      source("ui-tab-multi-tile.R", local = TRUE)$value,
      source("ui-tab-multi-scatter.R", local = TRUE)$value,
      source("ui-tab-multi-dot.R", local = TRUE)$value,
      source("ui-tab-multi-bubble.R", local = TRUE)$value,
      source("ui-tab-multi-pathway-select.R", local = TRUE)$value,
      source("ui-tab-multi-heatmap.R", local = TRUE)$value,
      source("ui-tab-multi-kegg.R", local = TRUE)$value,
      source("ui-tab-saveState.R", local = TRUE)$value
    ),
    tags$footer(
      style = "text-align: center; padding: 20px; color: #999; font-size: 16px; border-top: 1px solid #eee; margin-top: 20px;",
      HTML("Made with "),
      # Bigger click target via padding cancelled by an equal negative margin,
      # so the footer text doesn't shift; no :hover styling, so nothing moves.
      tags$span(
        id = "bananaHeart",
        style = paste(
          "display:inline-block;",
          "padding:.35em .7em;",
          "margin:-.35em -.7em;",
          "cursor:pointer;",
          "user-select:none; -webkit-user-select:none;"
        ),
        HTML("&hearts;")
      ),
      HTML(" in Switzerland 🇨🇭")
    )
  )
)

server <- function(input, output, session) {
  # ── Container resource usage (header badge) ──
  usage_prev <- NULL
  output$container_usage <- renderUI({
    invalidateLater(5000, session)
    now <- container_usage_sample()
    if (is.null(now)) {
      return(NULL)
    }
    prev <- usage_prev
    usage_prev <<- now
    cpu <- NA_real_
    if (!is.null(prev) && !is.na(now$cpu_usec) && !is.na(prev$cpu_usec)) {
      wall <- as.numeric(difftime(now$time, prev$time, units = "secs")) * 1e6
      if (wall > 0) cpu <- 100 * (now$cpu_usec - prev$cpu_usec) / (wall * now$cores)
    }
    mem_pct <- 100 * now$used / now$limit
    high <- isTRUE(mem_pct >= 85) || isTRUE(cpu >= 90)
    tags$span(
      style = paste0(
        "display:block; padding:15px 12px; line-height:20px; font-size:13px; color:#fff;",
        if (high) " background:#a93226; font-weight:bold;" else ""
      ),
      title = paste0(
        "This app's container, all its open sessions together, refreshed every 5 s. ",
        "Memory leaves out reclaimable file cache",
        if (now$limited) "." else ", and the container has no memory limit, so it is shown against the host's RAM.",
        " CPU is the share of the ",
        format(round(now$cores, 1)),
        " cores available to it."
      ),
      icon("memory"),
      sprintf(" RAM %s of %s GB", format_gb(now$used), format_gb(now$limit)),
      HTML("&nbsp;&nbsp;"),
      icon("microchip"),
      if (is.na(cpu)) " CPU \u2026" else sprintf(" CPU %.0f%%", max(0, cpu))
    )
  })

  # ── Session save/restore primitives ────────────────────────────────────────
  # `restoring` is TRUE only while a saved-state bundle is being applied (set in
  # server-saveState.R). `restore_seed` holds the saved input snapshot so widgets
  # rebuilt mid-restore can seed their saved value. `restore_default()` is the
  # single convention: during a restore it returns the saved value for `id`
  # (optionally intersected with `valid` = the widget's current choices), else the
  # computed default — a no-op outside restore, so live behaviour is unchanged.
  # isolate() so reading the store never adds a reactive dependency to the caller.
  restoring <- reactiveVal(FALSE)
  restore_seed <- reactiveValues()
  # Thin closure over this session's reactives; logic lives in the exported,
  # unit-tested restore_default_value() (R/utils_savestate.R).
  restore_default <- function(id, computed_default, valid = NULL) {
    restore_default_value(id, computed_default, valid, restoring, restore_seed)
  }

  # ── Banana mode (hidden easter egg) ────────────────────────────────────────
  # Swaps p-value significance markers for a pile of banana images across
  # boxplots and tile/GO-tile heatmaps. Triple-click the footer heart (JS in
  # dashboardBody) or append ?banana=1. Defined here so it's in scope for every
  # lazily-source()d server-*.R module. Rendering logic: R/banana_mode.R.
  bananaMode <- reactiveVal(FALSE)
  observeEvent(
    input$bananaToggle,
    {
      on <- !bananaMode()
      bananaMode(on)
      showNotification(
        if (on) "\U0001F34C Banana mode engaged" else "Banana mode off",
        duration = 2,
        type = "message"
      )
    },
    ignoreInit = TRUE
  )
  observe({
    q <- parseQueryString(session$clientData$url_search)
    if (identical(q[["banana"]], "1")) bananaMode(TRUE)
  })

  # Multi DE Reactives (defined early so they're available to server-initInputData.R)
  multiProjectInfo <- reactiveValues(projectDir = NULL)
  multiDeReactive <- reactiveValues(
    results = list(), # the contrasts compared, in order
    pool = list(), # every contrast loaded, so the picker can bring back removed ones
    available = NULL,
    menuUpdateTrigger = 0 # Add trigger to reactive values so it's accessible everywhere
  )

  source("server-initInputData.R", local = TRUE)
  source("server-landing.R", local = TRUE)

  # Telemetry (skipped when DB directory is unavailable, e.g. local dev)
  telemetry_app_name <- telemetry_name(if (exists("dataType")) dataType)
  telemetry_db_dir <- "/srv/shiny-server/fgcz_apps/telemetry_reader/apps_data"
  telemetry_ready <- dir.exists(telemetry_db_dir) ||
    dir.create(telemetry_db_dir, recursive = TRUE, showWarnings = FALSE)
  if (exists("setup_telemetry_global") && telemetry_ready) {
    telemetry <- setup_telemetry_global(
      telemetry_app_name,
      data_dir = "/srv/shiny-server/fgcz_apps/telemetry_reader/apps_data"
    )
    start_telemetry_server(input, session, telemetry)
  }
  # Data-dependent server modules run `eds <- inputDataReactive()$.eds; req(eds)`
  # at source time, so they can only be sourced once a dataset exists (otherwise
  # req() aborts the whole server function and the app never starts). Defer them
  # to the first moment edsState is populated — a ?data= URL fires this on the
  # first flush; an upload/demo fires it later. Sourced ONCE, all into the same
  # handler environment so cross-module references resolve, and into a scope that
  # still sees the server's output/input/session and the reactives below.
  .dataModulesSourced <- FALSE
  observeEvent(
    edsState(),
    {
      if (.dataModulesSourced || is.null(edsState())) {
        return()
      }
      .dataModulesSourced <<- TRUE
      # Keep the loading spinner up across module sourcing (the landing observers
      # show it on click; a ?data= URL has no click, so ensure it's shown here).
      waiter::waiter_show(
        html = tagList(
          waiter::spin_fading_circles(),
          tags$h4("Preparing your dataset…", style = "color:#fff; margin-top:1em;")
        ),
        color = "#527085"
      )
      # NB: the spinner is hidden client-side by the waiter_hide_on_render() helper
      # wired into the UI (see dashboardBody) — it fires when settingsTable paints,
      # which is exactly "summary is ready". Nothing to hide here: hiding on exit
      # would drop the overlay the instant module-sourcing finishes (several
      # flushes before any output renders), flashing the landing screen through.
      source("server-featureBucket.R", local = TRUE)
      source("server-summary.R", local = TRUE)
      source("server-DEGTable.R", local = TRUE)
      source("server-volcano2.R", local = TRUE)
      source("server-deQc.R", local = TRUE)
      source("server-heatmap2.R", local = TRUE)
      source("server-ordination.R", local = TRUE)
      source("server-boxplot.R", local = TRUE)
      source("server-correlation.R", local = TRUE)
      source("server-hypergeo2.R", local = TRUE)
      source("server-gsea2.R", local = TRUE)
      source("server-goTile.R", local = TRUE)
      source("server-kegg.R", local = TRUE)
      source("server-replicability.R", local = TRUE)
      source("server-countQc.R", local = TRUE)
      source("server-multi-data-selection.R", local = TRUE)
      source("server-multi-de-table.R", local = TRUE)
      source("server-multi-upset.R", local = TRUE)
      source("server-multi-bubble.R", local = TRUE)
      source("server-multi-pathway-select.R", local = TRUE)
      source("server-multi-heatmap.R", local = TRUE)
      source("server-multi-boxplot.R", local = TRUE)
      source("server-multi-tile.R", local = TRUE)
      source("server-multi-scatter.R", local = TRUE)
      source("server-multi-dot.R", local = TRUE)
      source("server-multi-kegg.R", local = TRUE)
      source("server-saveState.R", local = TRUE)
    },
    ignoreNULL = TRUE
  )

  # Reactive to track if we have multi-DE results
  hasMultiData <- reactive({
    length(multiDeReactive$results) > 0
  })

  output$sidebarMenu <- renderMenu({
    # No data yet (opened without ?data=): show only the landing/upload entry.
    if (is.null(edsState())) {
      return(sidebarMenu(
        id = "tabs",
        menuItem(text = "Load data", tabName = "landingTab", icon = icon("upload"))
      ))
    }
    eds <- inputDataReactive()$.eds
    dataType <- eds$data_type()
    # Column-presence check: cheap, no DB lookup. True when the features carry
    # any GO annotation column (GO BP / MF / CC).
    has_go <- length(go_annotation_columns(eds$features())) > 0
    # Create dependency on menuUpdateTrigger for manual updates
    multiDeReactive$menuUpdateTrigger
    # Use isolate to check hasMultiData without automatic re-rendering
    hasData <- isolate(hasMultiData())

    # 0. Tabs
    menuItems <- list(
      # 0. Session (always shown, all data types)
      tags$li(class = "header", "Session"),
      menuItem(text = "Results Summary", tabName = "summaryTab", icon = icon("list")),
      menuItem(text = "Colours / Labels", tabName = "colourTab", icon = icon("palette")),
      menuItem(text = "Save / Load Session", tabName = "saveStateTab", icon = icon("floppy-disk")),

      # 1. Count tabs (Always shown)
      tags$li(class = "header", values_word(dataType)),
      menuItem(text = "Ordination", tabName = "ordinationTab", icon = icon("meteor")),
      menuItem(text = "Heatmaps", tabName = "heatmapTab", icon = icon("map")),
      menuItem(text = "Boxplots", tabName = "boxplotTab", icon = icon("box-open")),
      menuItem(text = "Correlations", tabName = "correlationsTab", icon = icon("chart-line")),
      menuItem(text = "Replicability", tabName = "replicabilityTab", icon = icon("copy"))
    )
    # Count QC — RNASeq / CountQC / CrisprCountQC only (hidden for proteomics)
    if (dataType %in% c("RNASeq", "CountQC", "CrisprCountQC")) {
      menuItems <- c(
        menuItems,
        list(
          menuItem(text = "Count QC", tabName = "countQcTab", icon = icon("chart-bar"))
        )
      )
    }

    # 2. DE tabs (Shown if NOT CountQC, and only when DE results exist —
    #    a counts-only BYO upload carries no contrasts)
    if (!dataType %in% c("CountQC", "CrisprCountQC") && eds$has_de()) {
      deMenuItems <- list(
        tags$li(class = "header", "DE Results"),
        menuItem(text = "DE Table", tabName = "degTableTab", icon = icon("table")),
        menuItem(text = "Volcano Plots", tabName = "volcanoTab", icon = icon("wifi")),
        menuItem(text = "DE QC", tabName = "deQcTab", icon = icon("chart-line"))
      )
      menuItems <- c(menuItems, deMenuItems)
    }

    # 3. Pathway tabs (Shown ONLY if RNASeq with DE results)
    if (dataType == "RNASeq" && eds$has_de()) {
      # Check if species is supported for KEGG (human, mouse, rat)
      keggSpeciesSupported <- kegg_installed() && !is.null(kegg_org_code(eds$ref_build()))

      pathwayItems <- list(
        tags$li(class = "header", "Pathway Analyses"),
        menuItem(text = "Over-Representation Analysis", tabName = "oraTab", icon = icon("hubspot")),
        menuItem(text = "Gene Set Enrichment Analysis", tabName = "gseaTab", icon = icon("hubspot"))
      )
      # Tiles come from GO terms and/or a KEGG pathway: Shown when either is available.
      if (has_go || keggSpeciesSupported) {
        pathwayItems <- c(
          pathwayItems,
          list(
            menuItem(text = "Pathway Tile Plots", tabName = "goTileTab", icon = icon("table"))
          )
        )
      }
      if (keggSpeciesSupported) {
        pathwayItems <- c(
          pathwayItems,
          list(
            menuItem(text = "KEGG Pathway Plots", tabName = "keggTab", icon = icon("egg"))
          )
        )
      }
      menuItems <- c(menuItems, pathwayItems)
    }

    # 4. Multi DE Analysis (NOT shown for CountQC)
    if (!dataType %in% c("CountQC", "CrisprCountQC")) {
      menuItems <- c(
        menuItems,
        list(
          tags$li(class = "header", "Multi DE Analysis")
        )
      )

      # Add multi menu items with custom class attribute
      multiDataItem <- menuItem(text = "Data Selection", tabName = "multiDataSelectionTab", icon = icon("database"))
      multiDataItem$attribs$class <- paste(multiDataItem$attribs$class, "multi-menu-item")
      menuItems <- c(menuItems, list(multiDataItem))

      if (hasData) {
        # Generic tabs (always shown if data exists)
        multiDETableItem <- menuItem(text = "Integrated DE Table", tabName = "multiDETableTab", icon = icon("table"))
        multiDETableItem$attribs$class <- paste(multiDETableItem$attribs$class, "multi-menu-item")

        multiBoxplotItem <- menuItem(
          text = "Multi-Contrast Boxplots",
          tabName = "multiBoxplotTab",
          icon = icon("chart-bar")
        )
        multiBoxplotItem$attribs$class <- paste(multiBoxplotItem$attribs$class, "multi-menu-item")

        multiUpsetItem <- menuItem(text = "Upset/Venn Plots", tabName = "multiUpsetPlotTab", icon = icon("ellipsis-h"))
        multiUpsetItem$attribs$class <- paste(multiUpsetItem$attribs$class, "multi-menu-item")

        multiTileItem <- menuItem(text = "DE Tile Plots", tabName = "multiTilePlotTab", icon = icon("th"))
        multiTileItem$attribs$class <- paste(multiTileItem$attribs$class, "multi-menu-item")

        multiScatterItem <- menuItem(text = "Contrast Scatter", tabName = "multiScatterTab", icon = icon("braille"))
        multiScatterItem$attribs$class <- paste(multiScatterItem$attribs$class, "multi-menu-item")

        multiDotItem <- menuItem(text = "Dot Plot", tabName = "multiDotTab", icon = icon("circle-dot"))
        multiDotItem$attribs$class <- paste(multiDotItem$attribs$class, "multi-menu-item")

        menuItems <- c(
          menuItems,
          list(multiDETableItem, multiBoxplotItem, multiUpsetItem, multiTileItem, multiScatterItem, multiDotItem)
        )

        # Pathway tabs (only for RNASeq)
        if (dataType == "RNASeq") {
          multiBubbleItem <- menuItem(text = "Pathway Bubble Plots", tabName = "multiBubbleTab", icon = icon("circle"))
          multiBubbleItem$attribs$class <- paste(multiBubbleItem$attribs$class, "multi-menu-item")

          multiPathwaySelectItem <- menuItem(
            text = "Pathway Selection",
            tabName = "multiPathwaySelectTab",
            icon = icon("diagram-project")
          )
          multiPathwaySelectItem$attribs$class <- paste(multiPathwaySelectItem$attribs$class, "multi-menu-item")

          multiHeatmapItem <- menuItem(text = "Pathway Heatmaps", tabName = "multiHeatmapTab", icon = icon("fire"))
          multiHeatmapItem$attribs$class <- paste(multiHeatmapItem$attribs$class, "multi-menu-item")

          multiPathwayItems <- list(multiBubbleItem, multiPathwaySelectItem, multiHeatmapItem)

          if (keggSpeciesSupported) {
            multiKeggItem <- menuItem(text = "KEGG Pathway Plots", tabName = "multiKeggTab", icon = icon("egg"))
            multiKeggItem$attribs$class <- paste(multiKeggItem$attribs$class, "multi-menu-item")
            multiPathwayItems <- c(multiPathwayItems, list(multiKeggItem))
          }

          menuItems <- c(menuItems, multiPathwayItems)
        }
      }
    }

    # Use isolate(input$tabs) to preserve selection without creating a dependency loop.
    # Arriving from the landing screen (or first load): land on the summary tab.
    currentTab <- isolate(input$tabs)
    if (is.null(currentTab) || currentTab == "landingTab") {
      currentTab <- "summaryTab"
    }
    sidebarMenu(id = "tabs", .list = menuItems, selected = currentTab)
  })
}

shinyApp(ui = ui, server = server)
