# ==============================================================================
#  SCS Curve Number rainfall-runoff for a delineated basin
#  Author: Dr. Josept David Revuelta Acosta
#  Date:10/24/2026
#  Email: jrevuelta@uv.mx
#  Version: 1.0.1
# ------------------------------------------------------------------------------
#  Inputs : 1) Curve Number raster (.tif) clipped to the basin (NoData outside)
#           2) Rainfall CSV: column 1 = time, column 2 = incremental rainfall
#  Outputs: cumulative rainfall, hyetograph, initial abstraction (Ia),
#           continuing abstraction / infiltration (Fa), runoff (Q),
#           runoff map, runoff volume, downloadable tables.
#
#  How to run:  install.packages(c("shiny","bslib","terra","plotly","DT"))
#               then open this file in RStudio and press "Run App",
#               or in the console:  shiny::runApp("path/to/this/folder")
# ==============================================================================

library(shiny)
library(bslib)
library(terra)
library(plotly)
library(DT)

options(shiny.maxRequestSize = 500 * 1024^2)   # allow uploads up to 500 MB


# ==============================================================================
# 1. HYDROLOGY - the SCS Curve Number equations (all depths in mm internally)
# ==============================================================================

# Factor to convert each rainfall unit to millimetres
to_mm <- c(mm = 1, cm = 10, `in` = 25.4)

# Potential maximum retention S (mm). For lambda = 0.05 S is converted with
# Hawkins et al. (2002):  S0.05 = 1.33 * S0.20^1.15   (S in inches)
retention_mm <- function(cn, lambda) {
  s <- 25400 / cn - 254
  if (lambda == 0.05) s <- 25.4 * 1.33 * (s / 25.4)^1.15
  s
}

# Antecedent moisture condition (AMC) adjustment of CN (Chow et al., 1988)
cn_amc1 <- function(cn) 4.2 * cn / (10 - 0.058 * cn)   # dry
cn_amc3 <- function(cn) 23  * cn / (10 + 0.13  * cn)   # wet

# Runoff depth Q (mm) for an accumulated rainfall P (mm)
scs_q <- function(P, S, Ia) ifelse(P > Ia, (P - Ia)^2 / (P - Ia + S), 0)


# ==============================================================================
# 2. EXAMPLE DATA (so the app can be tried without your own files)
# ==============================================================================

# The example basin is the file CN_BASIN.tif, saved in the same folder as app.R
# (a real basin, WGS 84 / UTM 15N, ~255 m cells). The example buttons read it.
example_raster_file <- "CN_BASIN.tif"

make_example_storm <- function() {
  # 24-h, 150 mm design storm at 15-min steps, peak near hour 12 (Type-II like)
  t  <- seq(0.25, 24, by = 0.25)
  Fc <- 0.5 + 0.5 * sign(t - 12) * (1 - exp(-abs(t - 12) / 1.6))
  Fc <- (Fc - min(Fc)) / (max(Fc) - min(Fc))
  inc <- round(diff(c(0, Fc)) * 150, 2)
  f <- file.path(tempdir(), "example_storm.csv")
  write.csv(data.frame(time_h = t, rain_mm = inc), f, row.names = FALSE)
  f
}

make_example_daily <- function() {
  d <- seq(as.Date("2025-01-01"), as.Date("2025-12-31"), by = "day")
  set.seed(7)
  doy  <- as.numeric(format(d, "%j"))
  pwet <- 0.15 + 0.45 * pmax(0, sin((doy - 120) / 365 * 2 * pi))   # wet summer
  wet  <- runif(length(d)) < pwet
  rain <- ifelse(wet, round(rgamma(length(d), shape = 0.8, scale = 18), 1), 0)
  f <- file.path(tempdir(), "example_daily.csv")
  write.csv(data.frame(date = format(d), rain_mm = rain), f, row.names = FALSE)
  f
}


# ==============================================================================
# 3. USER INTERFACE  (a navbar page that looks like a website)
# ==============================================================================

app_theme <- bs_theme(
  version   = 5,
  bg        = "#ffffff",
  fg        = "#1d2b36",
  primary   = "#0b6e8a",
  secondary = "#5c7080",
  success   = "#2a9d8f",
  info      = "#3d8bfd",
  base_font = font_collection("Segoe UI", "Roboto", "Helvetica Neue", "Arial", "sans-serif"),
  "border-radius" = "0.6rem"
)

app_css <- "
  body { background:#f4f7f9; }
  .navbar { box-shadow:0 2px 10px rgba(0,0,0,.15); }
  .navbar-brand { font-weight:700; letter-spacing:.3px; }
  .hero { background:linear-gradient(135deg,#0b3c5d 0%,#0b6e8a 55%,#2a9d8f 100%);
          color:#fff; border-radius:18px; padding:60px 48px; margin:10px 0 28px 0;
          box-shadow:0 10px 30px rgba(11,60,93,.25); }
  .hero h1 { font-weight:800; font-size:2.6rem; }
  .hero p  { font-size:1.15rem; opacity:.92; max-width:780px; }
  .hero .btn-light { font-weight:600; padding:10px 26px; border-radius:30px; }
  .hero .btn-outline-light { padding:10px 26px; border-radius:30px; }
  .feature { background:#fff; border-radius:14px; padding:26px; height:100%;
             box-shadow:0 2px 12px rgba(0,0,0,.06); border-top:4px solid #0b6e8a; }
  .feature .num { display:inline-block; width:38px; height:38px; line-height:38px;
                  text-align:center; border-radius:50%; background:#e3f2f6;
                  color:#0b6e8a; font-weight:700; margin-bottom:10px; }
  .card { border:none; box-shadow:0 2px 12px rgba(0,0,0,.06); }
  .card-header { background:#fff; font-weight:600; border-bottom:1px solid #eef2f5; }
  .section-title { font-weight:700; color:#0b3c5d; margin:8px 0 14px 0; }
  .run-btn { font-size:1.1rem; font-weight:600; padding:12px; border-radius:30px; }
  .site-footer { text-align:center; color:#7a8a97; font-size:.85rem; padding:26px 0 18px 0; }
  .eq { background:#f7fafc; border-left:4px solid #2a9d8f; padding:10px 16px; border-radius:6px; }
"

# ---- 3a. Home page ----
home_page <- nav_panel(
  "Home", value = "home", icon = icon("house"),
  div(class = "container-xl",
    div(class = "hero",
      h1("Rainfall-Runoff with the SCS Curve Number"),
      p("Upload the Curve Number raster of a delineated basin and a storm or daily rainfall record.",
        "Get cumulative rainfall, the hyetograph, initial and continuing abstractions,",
        "infiltration and runoff - per time step, for the whole basin and as a runoff map."),
      br(),
      actionButton("go_inputs", "Get started", class = "btn-light me-2", icon = icon("arrow-right")),
      actionButton("go_methods", "Read the method", class = "btn-outline-light", icon = icon("book"))
    ),
    layout_columns(col_widths = c(4, 4, 4),
      div(class = "feature", div(class = "num", "1"), h5("Basin CN raster"),
          p("A GeoTIFF with one CN value (0-100) per cell. Cells outside the basin must be NoData.",
            "Projected or geographic CRS: cell areas are computed either way.")),
      div(class = "feature", div(class = "num", "2"), h5("Rainfall record"),
          p("A comma-separated file with time and incremental rainfall.",
            "Either a storm at any time step (minutes, hours, date-time) or a daily series.")),
      div(class = "feature", div(class = "num", "3"), h5("Results"),
          p("Hyetograph partitioned into Ia, Fa and Q, cumulative curves, infiltration and runoff",
            "rates, runoff volume, runoff coefficient and a distributed runoff map."))
    ),
    div(class = "site-footer", "Rainfall-Runonff methods - SCS-CN (USDA NRCS, NEH Part 630, Ch. 10)")
  )
)

# ---- 3b. Data & settings page ----
inputs_page <- nav_panel(
  "Data & settings", value = "inputs", icon = icon("upload"),
  div(class = "container-xl",
    h3(class = "section-title", "1. Load your data"),
    layout_columns(col_widths = c(4, 4, 4),

      card(card_header(icon("layer-group"), " Curve Number raster"),
        fileInput("cn_file", "GeoTIFF (.tif / .tiff)", accept = c(".tif", ".tiff")),
        radioButtons("cn_method", "How to apply CN over the basin",
          choices = c("Distributed (runoff computed for every CN, then area-weighted)" = "dist",
                      "Lumped (one area-weighted mean CN)" = "lump")),
        selectInput("lambda", "Initial abstraction ratio  λ  (Ia = λS)",
          choices = c("0.20 (standard NRCS)" = "0.2", "0.05 (Hawkins et al. 2002)" = "0.05"))
      ),

      card(card_header(icon("cloud-rain"), " Rainfall file"),
        fileInput("rain_file", "Comma-separated file (.csv / .txt)", accept = c(".csv", ".txt")),
        checkboxInput("header", "First row is a header", TRUE),
        radioButtons("mode", "Type of record",
          choices = c("Storm event (sub-daily or any step)" = "storm",
                      "Daily time series (each day is a separate event)" = "daily")),
        selectInput("rain_unit", "Rainfall units in the file",
          choices = c("Millimetres (mm)" = "mm", "Centimetres (cm)" = "cm", "Inches (in)" = "in"))
      ),

      card(card_header(icon("clock"), " Time column"),
        selectInput("time_type", "Time column contains",
          choices = c("Elapsed time (numbers)" = "numeric",
                      "Date / date-time (text)" = "datetime")),
        conditionalPanel("input.time_type == 'numeric'",
          selectInput("time_unit", "Elapsed time units",
            choices = c("Minutes" = "min", "Hours" = "h", "Days" = "d"), selected = "h")),
        conditionalPanel("input.time_type == 'datetime'",
          textInput("time_format", "Date-time format (R strptime codes)", "%Y-%m-%d %H:%M"),
          helpText("Examples: %Y-%m-%d   |   %d/%m/%Y   |   %Y-%m-%d %H:%M   |   %d/%m/%Y %H:%M:%S")),
        helpText("Each rainfall value is the depth that fell during the interval ending at its time stamp.")
      )
    ),

    h3(class = "section-title", "2. Output options"),
    layout_columns(col_widths = c(4, 4, 4),
      card(card_header(icon("ruler"), " Output units"),
        selectInput("out_unit", "Depth units for results",
          choices = c("Millimetres (mm)" = "mm", "Inches (in)" = "in")),
        selectInput("vol_unit", "Volume units",
          choices = c("Cubic metres (m³)" = "m3", "Hectare-metres (ha·m)" = "ham",
                      "Acre-feet (ac·ft)" = "acft"))
      ),
      card(card_header(icon("droplet"), " Antecedent moisture (daily mode)"),
        selectInput("amc", "AMC adjustment",
          choices = c("None - use CN as given (AMC II)" = "none",
                      "Adjust each day from 5-day antecedent rainfall" = "auto")),
        conditionalPanel("input.amc == 'auto'",
          selectInput("season", "Season thresholds",
            choices = c("Growing season (35.6 / 53.3 mm)" = "growing",
                        "Dormant season (12.7 / 27.9 mm)" = "dormant")))
      ),
      card(card_header(icon("flask"), " Try it"),
        p("No files at hand? Load the example basin (CN_BASIN.tif) with an example record."),
        actionButton("ex_storm", "Example: 24-h storm", class = "btn-outline-primary w-100 mb-2"),
        actionButton("ex_daily", "Example: daily year", class = "btn-outline-primary w-100 mb-3"),
        actionButton("run", "Compute runoff", class = "btn-primary w-100 run-btn", icon = icon("play"))
      )
    ),

    h3(class = "section-title", "3. Check your inputs"),
    layout_columns(col_widths = c(7, 5),
      card(full_screen = TRUE, card_header("Curve Number map"),
           plotlyOutput("cn_map", height = "430px")),
      card(full_screen = TRUE, card_header("Basin summary"),
           tableOutput("basin_table"),
           plotlyOutput("cn_hist", height = "220px"))
    ),
    layout_columns(col_widths = c(7, 5),
      card(full_screen = TRUE, card_header("Rainfall preview"),
           plotlyOutput("rain_preview", height = "300px")),
      card(card_header("First rows read from the file"), tableOutput("rain_head"))
    ),
    div(class = "site-footer", "CN Method - Watershed Hydrology")
  )
)

# ---- 3c. Results page ----
results_page <- nav_panel(
  "Results", value = "results", icon = icon("chart-area"),
  div(class = "container-xl",
    h3(class = "section-title", "Basin water balance"),
    uiOutput("boxes"),
    br(),
    layout_columns(col_widths = c(12),
      card(full_screen = TRUE,
        card_header(div(class = "d-flex justify-content-between align-items-center flex-wrap",
          span("Hyetograph"),
          div(class = "d-flex gap-3",
            radioButtons("hyeto_y", NULL, inline = TRUE,
                         choices = c("Depth" = "depth", "Intensity" = "rate")),
            checkboxInput("hyeto_split", "Split into Ia / Fa / Q", TRUE),
            checkboxInput("hyeto_flip", "Bars from top", FALSE)))),
        plotlyOutput("hyeto", height = "380px"))
    ),
    layout_columns(col_widths = c(6, 6),
      card(full_screen = TRUE, card_header("Cumulative rainfall, abstractions and runoff"),
           plotlyOutput("cumul", height = "380px")),
      card(full_screen = TRUE, card_header("Infiltration and runoff per time step"),
           plotlyOutput("rates", height = "380px"))
    ),
    layout_columns(col_widths = c(6, 6),
      card(full_screen = TRUE, card_header("Runoff depth map (total of the record)"),
           plotlyOutput("q_map", height = "420px"),
           downloadButton("dl_qmap", "Download runoff GeoTIFF", class = "btn-sm btn-outline-primary")),
      card(full_screen = TRUE, card_header("Runoff by Curve Number class"),
           plotlyOutput("q_by_cn", height = "420px"))
    ),
    card(full_screen = TRUE,
      card_header(div(class = "d-flex justify-content-between align-items-center",
        span("Time-step table"),
        downloadButton("dl_table", "Download CSV", class = "btn-sm btn-primary"))),
      DTOutput("res_table")),
    div(class = "site-footer", "CN Method - Watershed Hydrology")
  )
)

# ---- 3d. Method page ----
methods_page <- nav_panel(
  "Method", value = "methods", icon = icon("book"),
  div(class = "container-xl", style = "max-width:960px;",
    withMathJax(),
    card(card_body(
      h3(class = "section-title", "SCS Curve Number method"),
      p("For accumulated rainfall \\(P\\) since the start of the event:"),
      div(class = "eq",
        "$$S = \\frac{25400}{CN} - 254 \\quad (mm) \\qquad I_a = \\lambda S$$",
        "$$Q = \\frac{(P - I_a)^2}{P - I_a + S} \\;\\; \\text{for } P > I_a, \\quad Q = 0 \\text{ otherwise}$$",
        "$$F_a = P - I_a - Q$$"),
      p(),
      tags$ul(
        tags$li(strong("Ia"), " - initial abstraction: interception, depression storage and infiltration before runoff starts."),
        tags$li(strong("Fa"), " - continuing abstraction after runoff begins; reported here as ", em("infiltration"), "."),
        tags$li(strong("Abstractions"), " = Ia + Fa = P - Q."),
        tags$li(strong("Q"), " - direct runoff (rainfall excess).")),
      h5("Storm mode"),
      p("Cumulative P is built from the incremental values; Ia, Fa and Q are computed on the cumulative curve,",
        "and per-step values are the differences between consecutive steps (Chow, Maidment & Mays, 1988)."),
      h5("Daily mode"),
      p("Every day is treated as an independent event with its own Ia. Optionally the CN of each day is",
        "converted to AMC I (dry) or AMC III (wet) from the rainfall of the 5 previous days:"),
      div(class = "eq",
        "$$CN_I = \\frac{4.2\\,CN_{II}}{10 - 0.058\\,CN_{II}} \\qquad CN_{III} = \\frac{23\\,CN_{II}}{10 + 0.13\\,CN_{II}}$$"),
      p("Thresholds (5-day rainfall): dormant season < 12.7 mm dry, > 27.9 mm wet; growing season < 35.6 mm dry, > 53.3 mm wet."),
      h5("Distributed vs lumped"),
      p("Because Q is non-linear in CN, computing Q for each CN and then area-weighting (distributed) usually",
        "gives more runoff than using the mean CN (lumped). Cell areas come from the raster (terra::cellSize),",
        "so geographic (lon/lat) rasters are handled correctly."),
      h5("λ = 0.05"),
      p("S is converted with \\(S_{0.05} = 1.33\\,S_{0.20}^{1.15}\\) (S in inches), Hawkins et al. (2002)."),
      h5("Rainfall file format"),
      tags$pre("time,rain\n0.25,0.4\n0.50,0.6\n0.75,1.1\n...\n\n# or, daily:\ndate,rain\n2025-01-01,0\n2025-01-02,12.5"),
      p("Only the first two columns are used. Missing rainfall values are treated as zero.")
    )),
    div(class = "site-footer", "CN Method - Watershed Hydrology")
  )
)

ui <- page_navbar(
  id       = "nav",
  title    = span(icon("water"), "CN Method - Watershed Hydrology"),
  theme    = app_theme,
  bg       = "#0b3c5d",
  inverse  = TRUE,
  header   = tags$head(tags$style(HTML(app_css))),
  home_page, inputs_page, results_page, methods_page,
  nav_spacer(),
  nav_item(tags$span(class = "navbar-text small", "SCS-CN - Hydrology - Universidad Veracruzana - Dr. Josept Revuelta-Acosta"))
)


# ==============================================================================
# 4. SERVER
# ==============================================================================

server <- function(input, output, session) {

  # ---- 4a. Navigation buttons on the home page ----
  observeEvent(input$go_inputs,  nav_select("nav", "inputs"))
  observeEvent(input$go_methods, nav_select("nav", "methods"))

  # ---- 4b. Where the files are (uploaded or example) ----
  files <- reactiveValues(raster = NULL, rain = NULL)
  observeEvent(input$cn_file,   files$raster <- input$cn_file$datapath)
  observeEvent(input$rain_file, files$rain   <- input$rain_file$datapath)

  observeEvent(input$ex_storm, {
    files$raster <- make_example_raster()
    files$rain   <- make_example_storm()
    updateCheckboxInput(session, "header", value = TRUE)
    updateRadioButtons(session, "mode", selected = "storm")
    updateSelectInput(session, "rain_unit", selected = "mm")
    updateSelectInput(session, "time_type", selected = "numeric")
    updateSelectInput(session, "time_unit", selected = "h")
    showNotification("Example basin and 24-h storm loaded.", type = "message")
  })
  observeEvent(input$ex_daily, {
    files$raster <- make_example_raster()
    files$rain   <- make_example_daily()
    updateCheckboxInput(session, "header", value = TRUE)
    updateRadioButtons(session, "mode", selected = "daily")
    updateSelectInput(session, "rain_unit", selected = "mm")
    updateSelectInput(session, "time_type", selected = "datetime")
    updateTextInput(session, "time_format", value = "%Y-%m-%d")
    showNotification("Example basin and one year of daily rainfall loaded.", type = "message")
  })

  # ---- 4c. Read the CN raster and build the area table of CN classes ----
  basin <- reactive({
    req(files$raster)
    r <- rast(files$raster)[[1]]
    names(r) <- "CN"

    # cell areas in m2 (works for projected and lon/lat rasters)
    a <- cellSize(r, mask = TRUE, unit = "m")
    v  <- values(r, mat = FALSE)
    av <- values(a, mat = FALSE)
    ok <- !is.na(v) & !is.na(av)
    n_bad <- sum(ok & (v <= 0 | v > 100))
    ok <- ok & v > 0 & v <= 100
    validate(need(any(ok), "The raster has no valid CN values (0 < CN <= 100)."))

    # group cells into CN classes (0.1 resolution) and sum their areas
    cn_round <- round(v[ok], 1)
    cls <- aggregate(av[ok], by = list(cn = cn_round), FUN = sum)
    names(cls) <- c("cn", "area_m2")
    cls$w <- cls$area_m2 / sum(cls$area_m2)

    list(r = r, cls = cls, area_m2 = sum(cls$area_m2), n_cells = sum(ok),
         n_bad = n_bad, cn_mean = sum(cls$cn * cls$w))
  })

  # Smaller copy of a raster for drawing (max ~ 400 x 400 cells)
  display_raster <- function(r, fun = "mean") {
    f <- ceiling(max(nrow(r), ncol(r)) / 400)
    if (f > 1) r <- aggregate(r, fact = f, fun = fun, na.rm = TRUE)
    r
  }
  raster_heatmap <- function(r, title, colors, unit_label) {
    m <- as.matrix(r, wide = TRUE)
    x <- xFromCol(r, 1:ncol(r))
    y <- yFromRow(r, 1:nrow(r))
    plot_ly(x = x, y = y, z = m, type = "heatmap", colors = colors,
            colorbar = list(title = unit_label),
            hovertemplate = paste0("x: %{x:.0f}<br>y: %{y:.0f}<br>", title, ": %{z:.1f}<extra></extra>")) |>
      layout(xaxis = list(title = "", showgrid = FALSE),
             yaxis = list(title = "", showgrid = FALSE, scaleanchor = "x"),
             margin = list(t = 10))
  }

  output$cn_map <- renderPlotly({
    b <- basin()
    raster_heatmap(display_raster(b$r), "CN",
                   c("#2a9d8f", "#e9c46a", "#f4a261", "#e76f51", "#9d0208"), "CN")
  })

  output$cn_hist <- renderPlotly({
    cls <- basin()$cls
    plot_ly(cls, x = ~cn, y = ~w * 100, type = "bar", marker = list(color = "#0b6e8a"),
            hovertemplate = "CN %{x}: %{y:.2f}% of area<extra></extra>") |>
      layout(xaxis = list(title = "CN"), yaxis = list(title = "% of basin area"),
             bargap = 0.05, margin = list(t = 5))
  })

  output$basin_table <- renderTable({
    b <- basin()
    r <- b$r
    crs_name <- if (crs(r) == "") "not defined" else crs(r, describe = TRUE)$name
    data.frame(
      Item = c("Basin area", "Valid cells", "Cell size", "CRS",
               "CN min / mean / max", "Cells ignored (CN outside 0-100)"),
      Value = c(sprintf("%.3f km²  (%.1f ha)", b$area_m2 / 1e6, b$area_m2 / 1e4),
                format(b$n_cells, big.mark = ","),
                paste(signif(res(r), 4), collapse = " x "),
                crs_name,
                sprintf("%.1f / %.1f / %.1f", min(b$cls$cn), b$cn_mean, max(b$cls$cn)),
                b$n_bad))
  }, striped = TRUE, width = "100%")

  # ---- 4d. Read the rainfall CSV ----
  rain <- reactive({
    req(files$rain)
    d <- tryCatch(read.csv(files$rain, header = input$header, stringsAsFactors = FALSE,
                           strip.white = TRUE),
                  error = function(e) NULL)
    validate(need(!is.null(d) && ncol(d) >= 2,
                  "Could not read the file as comma-separated values with at least 2 columns."))

    time_raw <- d[[1]]
    p <- suppressWarnings(as.numeric(d[[2]]))
    n_na <- sum(is.na(p))
    p[is.na(p)] <- 0
    validate(need(all(p >= 0), "Rainfall values must be zero or positive."))
    p_mm <- p * to_mm[[input$rain_unit]]

    # --- time axis ---
    if (input$time_type == "numeric") {
      t <- suppressWarnings(as.numeric(time_raw))
      validate(need(!anyNA(t), "Some time values are not numbers. Choose 'Date / date-time' if they are dates."))
      hours_per_unit <- c(min = 1 / 60, h = 1, d = 24)[[input$time_unit]]
      t_hours <- t * hours_per_unit
      x <- t
      x_label <- paste0("Time (", input$time_unit, ")")
      is_date <- FALSE
    } else {
      fmt <- input$time_format
      t <- as.POSIXct(as.character(time_raw), format = fmt, tz = "UTC")
      validate(need(!anyNA(t), paste0("Some dates do not match the format '", fmt,
                                      "'. First value in the file: '", time_raw[1], "'.")))
      t_hours <- as.numeric(difftime(t, t[1], units = "hours"))
      x <- t
      x_label <- "Date / time"
      is_date <- TRUE
    }
    validate(need(length(t) >= 2, "The file needs at least 2 rows."))
    validate(need(all(diff(t_hours) > 0), "Time values must be strictly increasing (check order and duplicates)."))

    # duration of each interval (hours); the first one takes the second's length
    dt_h <- diff(t_hours)
    dt_h <- c(dt_h[1], dt_h)

    list(x = x, t_hours = t_hours, dt_h = dt_h, p_mm = p_mm, raw = d,
         x_label = x_label, is_date = is_date, n_na = n_na)
  })

  output$rain_head <- renderTable({
    d <- rain()$raw
    utils::head(d, 10)
  }, striped = TRUE)

  output$rain_preview <- renderPlotly({
    rr <- rain()
    plot_ly(x = rr$x, y = rr$p_mm, type = "bar", marker = list(color = "#3d8bfd"),
            hovertemplate = "%{x}<br>%{y:.2f} mm<extra></extra>") |>
      layout(xaxis = list(title = rr$x_label), yaxis = list(title = "Rainfall (mm)"),
             margin = list(t = 5))
  })

  # ---- 4e. THE COMPUTATION (runs when "Compute runoff" is pressed) ----
  results <- eventReactive(input$run, {
    b  <- basin()
    rr <- rain()
    lambda <- as.numeric(input$lambda)
    P <- rr$p_mm
    n <- length(P)

    if (rr$n_na > 0)
      showNotification(paste(rr$n_na, "missing rainfall values were set to 0."), type = "warning")

    # CN classes and their area weights (lumped = one class with the mean CN)
    cls <- b$cls
    if (input$cn_method == "lump") cls <- data.frame(cn = b$cn_mean, area_m2 = b$area_m2, w = 1)

    Q_inc  <- numeric(n)          # basin-average values per time step (mm)
    Ia_inc <- numeric(n)
    q_total_class <- numeric(nrow(cls))   # total runoff of the record, per CN class
    amc <- rep("II", n)

    if (input$mode == "storm") {
      # ---------- STORM: SCS on the cumulative rainfall curve ----------
      Pc <- cumsum(P)
      Qc <- numeric(n); Iac <- numeric(n)
      for (k in seq_len(nrow(cls))) {
        S  <- retention_mm(cls$cn[k], lambda)
        Ia <- lambda * S
        Qk <- scs_q(Pc, S, Ia)
        Qc  <- Qc  + cls$w[k] * Qk
        Iac <- Iac + cls$w[k] * pmin(Pc, Ia)
        q_total_class[k] <- Qk[n]
      }
      Q_inc  <- diff(c(0, Qc))
      Ia_inc <- diff(c(0, Iac))

    } else {
      # ---------- DAILY: every day is an independent event ----------
      if (input$amc == "auto") {
        # 5-day antecedent rainfall, using the real calendar if dates are given
        if (rr$is_date) {
          day <- as.numeric(as.Date(rr$x)) - as.numeric(as.Date(rr$x[1])) + 1
        } else {
          day <- round(rr$t_hours / 24) - round(rr$t_hours[1] / 24) + 1
        }
        full <- numeric(max(day))
        full[day] <- P
        cs <- c(0, cumsum(full))                    # cs[i+1] = rain up to day i
        p5 <- cs[day] - cs[pmax(day - 5, 1)]        # rain of the 5 previous days
        lims <- if (input$season == "growing") c(35.6, 53.3) else c(12.7, 27.9)
        amc[p5 < lims[1]] <- "I"
        amc[p5 > lims[2]] <- "III"
      }
      for (k in seq_len(nrow(cls))) {
        cn_day <- rep(cls$cn[k], n)
        cn_day[amc == "I"]   <- cn_amc1(cls$cn[k])
        cn_day[amc == "III"] <- min(cn_amc3(cls$cn[k]), 100)
        S  <- retention_mm(cn_day, lambda)
        Ia <- lambda * S
        Qk <- scs_q(P, S, Ia)
        Q_inc  <- Q_inc  + cls$w[k] * Qk
        Ia_inc <- Ia_inc + cls$w[k] * pmin(P, Ia)
        q_total_class[k] <- sum(Qk)
      }
    }

    Fa_inc <- P - Ia_inc - Q_inc
    Fa_inc[abs(Fa_inc) < 1e-10] <- 0

    tab <- data.frame(
      x = rr$x, t_hours = rr$t_hours, dt_h = rr$dt_h, AMC = amc,
      P = P, Ia = Ia_inc, Fa = Fa_inc, Q = Q_inc,
      P_cum = cumsum(P), Ia_cum = cumsum(Ia_inc), Fa_cum = cumsum(Fa_inc), Q_cum = cumsum(Q_inc))

    # runoff map: put the total runoff of each CN class back on its cells
    if (input$cn_method == "dist") {
      r_round <- round(b$r, 1)
      qmap <- classify(r_round, cbind(cls$cn, q_total_class), others = NA)
    } else {
      qmap <- b$r * 0 + q_total_class[1]
    }
    names(qmap) <- "Q_mm"

    list(tab = tab, cls = cls, q_class = q_total_class, qmap = qmap,
         area_m2 = b$area_m2, x_label = rr$x_label, is_date = rr$is_date,
         mode = input$mode)
  })

  # jump to the Results page when "Compute runoff" is pressed
  observeEvent(input$run, nav_select("nav", "results"))

  # ---- 4f. Unit helpers for display ----
  dfac  <- reactive(if (input$out_unit == "mm") 1 else 1 / 25.4)
  dlab  <- reactive(input$out_unit)
  vol <- function(q_mm, area_m2) {
    m3 <- q_mm / 1000 * area_m2
    switch(input$vol_unit,
           m3   = paste(format(round(m3), big.mark = ","), "m³"),
           ham  = paste(format(round(m3 / 1e4, 2), big.mark = ","), "ha·m"),
           acft = paste(format(round(m3 / 1233.48, 2), big.mark = ","), "ac·ft"))
  }

  # ---- 4g. Summary boxes ----
  output$boxes <- renderUI({
    res <- results()
    tb <- res$tab
    f <- dfac(); u <- dlab()
    Ptot <- sum(tb$P); Iatot <- sum(tb$Ia); Fatot <- sum(tb$Fa); Qtot <- sum(tb$Q)
    fmt <- function(v) paste(formatC(v * f, format = "f", digits = ifelse(u == "mm", 1, 2)), u)
    imax <- max(tb$P / tb$dt_h) * f
    layout_columns(col_widths = c(2, 2, 2, 2, 2, 2),
      value_box("Total rainfall", fmt(Ptot), showcase = icon("cloud-rain"), theme = "primary"),
      value_box("Initial abstraction Ia", fmt(Iatot), showcase = icon("leaf"), theme = "secondary"),
      value_box("Infiltration Fa", fmt(Fatot), showcase = icon("arrow-down"), theme = "success"),
      value_box("Runoff Q", fmt(Qtot), showcase = icon("water"), theme = "info"),
      value_box("Runoff coefficient", sprintf("%.3f", ifelse(Ptot > 0, Qtot / Ptot, 0)),
                showcase = icon("percent"), theme = "dark"),
      value_box("Runoff volume", vol(Qtot, res$area_m2),
                p(sprintf("Peak intensity %.1f %s/h", imax, u)),
                showcase = icon("cube"), theme = "warning")
    )
  })

  # ---- 4h. Hyetograph ----
  bar_geometry <- function(tb, is_date) {
    # bars centred on each interval, as wide as the interval
    if (is_date) {
      list(x = tb$x - tb$dt_h * 3600 / 2, width = tb$dt_h * 3600 * 1000)
    } else {
      dt_x <- c(diff(tb$x)[1], diff(tb$x))
      list(x = tb$x - dt_x / 2, width = dt_x)
    }
  }

  output$hyeto <- renderPlotly({
    res <- results(); tb <- res$tab
    f <- dfac(); u <- dlab()
    by_rate <- input$hyeto_y == "rate"
    div_by <- if (by_rate) tb$dt_h else 1
    ylab <- if (by_rate) paste0("Intensity (", u, "/h)") else paste0("Rainfall (", u, ")")
    g <- bar_geometry(tb, res$is_date)
    p <- plot_ly()
    if (input$hyeto_split) {
      parts <- list(list("Ia", "Initial abstraction", "#8d99ae"),
                    list("Fa", "Infiltration (Fa)", "#2a9d8f"),
                    list("Q",  "Runoff (Q)", "#e76f51"))
      for (pp in parts) {
        p <- add_bars(p, x = g$x, y = tb[[pp[[1]]]] * f / div_by, width = g$width,
                      name = pp[[2]], marker = list(color = pp[[3]]),
                      hovertemplate = paste0(pp[[2]], ": %{y:.3f}<extra></extra>"))
      }
      p <- layout(p, barmode = "stack")
    } else {
      p <- add_bars(p, x = g$x, y = tb$P * f / div_by, width = g$width, name = "Rainfall",
                    marker = list(color = "#3d8bfd"))
    }
    layout(p, xaxis = list(title = res$x_label),
           yaxis = list(title = ylab, autorange = if (input$hyeto_flip) "reversed" else TRUE),
           legend = list(orientation = "h", y = 1.12), hovermode = "x unified",
           margin = list(t = 30))
  })

  # ---- 4i. Cumulative curves ----
  output$cumul <- renderPlotly({
    res <- results(); tb <- res$tab
    f <- dfac(); u <- dlab()
    # add a starting point with zero accumulation
    x0 <- if (res$is_date) tb$x[1] - tb$dt_h[1] * 3600 else tb$x[1] - (tb$x[2] - tb$x[1])
    x <- c(x0, tb$x)
    z <- function(v) c(0, v) * f
    plot_ly(x = x) |>
      add_lines(y = z(tb$P_cum),  name = "Rainfall P",           line = list(color = "#3d8bfd", width = 3)) |>
      add_lines(y = z(tb$Ia_cum + tb$Fa_cum), name = "Abstractions (Ia + Fa)",
                line = list(color = "#6c757d", dash = "dash")) |>
      add_lines(y = z(tb$Ia_cum), name = "Initial abstraction Ia", line = list(color = "#8d99ae")) |>
      add_lines(y = z(tb$Fa_cum), name = "Infiltration Fa",      line = list(color = "#2a9d8f")) |>
      add_lines(y = z(tb$Q_cum),  name = "Runoff Q",             line = list(color = "#e76f51", width = 3)) |>
      layout(xaxis = list(title = res$x_label), yaxis = list(title = paste0("Cumulative depth (", u, ")")),
             legend = list(orientation = "h", y = -0.25), hovermode = "x unified", margin = list(t = 10))
  })

  # ---- 4j. Infiltration and runoff per step ----
  output$rates <- renderPlotly({
    res <- results(); tb <- res$tab
    f <- dfac(); u <- dlab()
    if (res$mode == "storm") {
      ylab <- paste0("Rate (", u, "/h)")
      plot_ly(x = tb$x) |>
        add_lines(y = tb$P  * f / tb$dt_h, name = "Rainfall intensity", line = list(color = "#3d8bfd", shape = "vh")) |>
        add_lines(y = (tb$Ia + tb$Fa) * f / tb$dt_h, name = "Loss rate (Ia + Fa)",
                  line = list(color = "#6c757d", dash = "dot", shape = "vh")) |>
        add_lines(y = tb$Fa * f / tb$dt_h, name = "Infiltration rate Fa", line = list(color = "#2a9d8f", shape = "vh")) |>
        add_lines(y = tb$Q  * f / tb$dt_h, name = "Runoff rate Q",        line = list(color = "#e76f51", shape = "vh")) |>
        layout(xaxis = list(title = res$x_label), yaxis = list(title = ylab),
               legend = list(orientation = "h", y = -0.25), hovermode = "x unified", margin = list(t = 10))
    } else {
      plot_ly(x = tb$x) |>
        add_bars(y = (tb$Ia + tb$Fa) * f, name = "Abstractions (Ia + Fa)", marker = list(color = "#2a9d8f")) |>
        add_bars(y = tb$Q * f, name = "Runoff Q", marker = list(color = "#e76f51")) |>
        layout(barmode = "stack", xaxis = list(title = res$x_label),
               yaxis = list(title = paste0("Daily depth (", u, ")")),
               legend = list(orientation = "h", y = -0.25), hovermode = "x unified", margin = list(t = 10))
    }
  })

  # ---- 4k. Runoff map and runoff by CN ----
  output$q_map <- renderPlotly({
    res <- results()
    raster_heatmap(display_raster(res$qmap * dfac()), paste0("Q (", dlab(), ")"),
                   c("#f1faee", "#a8dadc", "#457b9d", "#1d3557"), dlab())
  })

  output$q_by_cn <- renderPlotly({
    res <- results()
    d <- data.frame(cn = res$cls$cn, q = res$q_class * dfac(), w = res$cls$w)
    plot_ly(d, x = ~cn, y = ~q, type = "scatter", mode = "markers",
            marker = list(size = ~pmax(4, sqrt(w) * 60), color = "#e76f51", opacity = 0.7),
            hovertemplate = "CN %{x}<br>Q = %{y:.2f}<extra></extra>") |>
      layout(xaxis = list(title = "Curve Number"),
             yaxis = list(title = paste0("Total runoff (", dlab(), ")")),
             annotations = list(list(text = "marker size = share of basin area", showarrow = FALSE,
                                     x = 0, y = 1.05, xref = "paper", yref = "paper", xanchor = "left",
                                     font = list(size = 11, color = "#7a8a97"))),
             margin = list(t = 30))
  })

  # ---- 4l. Results table and downloads ----
  table_out <- reactive({
    res <- results(); tb <- res$tab
    f <- dfac(); u <- dlab()
    out <- data.frame(
      time = if (!res$is_date) tb$x else
               if (all(format(tb$x, "%H:%M:%S") == "00:00:00")) format(tb$x, "%Y-%m-%d")
               else format(tb$x, "%Y-%m-%d %H:%M"),
      dt_h = round(tb$dt_h, 4))
    if (res$mode == "daily") out$AMC <- tb$AMC
    for (v in c("P", "Ia", "Fa", "Q", "P_cum", "Ia_cum", "Fa_cum", "Q_cum")) {
      out[[paste0(v, "_", u)]] <- round(tb[[v]] * f, 4)
    }
    out[[paste0("Intensity_", u, "_h")]] <- round(tb$P * f / tb$dt_h, 4)
    out
  })

  output$res_table <- renderDT({
    datatable(table_out(), rownames = FALSE, extensions = "Scroller",
              options = list(scrollX = TRUE, scrollY = 350, scroller = TRUE, dom = "ftir"))
  })

  output$dl_table <- downloadHandler(
    filename = function() paste0("cn_runoff_results_", Sys.Date(), ".csv"),
    content  = function(file) write.csv(table_out(), file, row.names = FALSE))

  output$dl_qmap <- downloadHandler(
    filename = function() paste0("runoff_depth_", dlab(), ".tif"),
    content  = function(file) writeRaster(results()$qmap * dfac(), file, overwrite = TRUE))
}

shinyApp(ui, server)
