library(shiny)
library(leaflet)
library(sf)
library(spocc)
library(data.table)
library(dplyr)
library(readr)
library(geodata)
library(stringr)

# --------- Helpers ----------
fetch_species_data <- function(species_name, geometry_wkt, year_range) {
  occ_data <- tryCatch(
    spocc::occ(
      query    = species_name,
      geometry = geometry_wkt,
      from     = c("gbif","inat","obis","idigbio"), # drop ebird: not useful for elephants; speeds up
      limit    = 5000
    ),
    error = function(e) NULL
  )
  if (is.null(occ_data)) return(NULL)
  
  occ_df <- spocc::occ2df(occ_data)
  if (nrow(occ_df) == 0) return(NULL)
  
  dt <- as.data.table(occ_df)
  dt[, `Date Collected` := as.character(date)]
  dt[, year := suppressWarnings(as.integer(substr(as.character(date), 1, 4)))]
  dt[, longitude := as.numeric(longitude)]
  dt[, latitude  := as.numeric(latitude)]
  dt <- dt[!is.na(year) & year >= year_range[1] & year <= year_range[2]]
  dt <- dt[!is.na(longitude) & !is.na(latitude)]
  dt <- dt[, .(Species = name, `Date Collected`, year, longitude, latitude, source = prov)]
  unique(dt)
}

country_polygon <- function(country_name) {
  shp <- geodata::gadm(country = country_name, level = 0, path = tempdir())
  sf::st_as_sf(shp)
}

make_geometry_wkt <- function(sf_obj) {
  sf_obj |>
    st_make_valid() |>
    st_union() |>
    st_convex_hull() |>
    st_as_text()
}

# --------- UI ----------
ui <- fluidPage(
  titlePanel("Loxodonta africana – Occurrence Query by Country / AOI"),
  
  sidebarLayout(
    sidebarPanel(
      textInput("species", "Species (scientific name)", "Loxodonta africana"),
      selectInput("input_type", "Input Type", choices = c("Upload Shapefile", "Select Countries")),
      conditionalPanel(
        condition = "input.input_type == 'Upload Shapefile'",
        fileInput("shapefile", "Upload Study Area Shapefile (.shp, .shx, .dbf, .prj)",
                  multiple = TRUE, accept = c(".shp", ".shx", ".dbf", ".prj"))
      ),
      conditionalPanel(
        condition = "input.input_type == 'Select Countries'",
        selectInput("countries", "Select Countries (multiple)", choices = NULL, multiple = TRUE)
      ),
      sliderInput("year_range", "Year Range", min = 1900, max = 2025, value = c(1974, 2025), sep = ""),
      actionButton("fetch_btn", "Fetch Data", class = "btn-primary"),
      tags$hr(),
      
      h4("Export CSVs"),
      textInput("base_name", "Base filename (no extension)",
                value = paste0("loxodonta_africana_", format(Sys.Date(), "%Y%m%d"))),
      helpText("You’ll pick the folder when you click each download button."),
      downloadButton("dl_records", "Download Records CSV"),
      tags$br(), tags$br(),
      downloadButton("dl_summary", "Download Summary CSV")
    ),
    
    mainPanel(
      leafletOutput("map", height = "520px"),
      tags$br(),
      strong("Status:"), textOutput("fetch_status"),
      tags$hr(),
      h4("Summary by Country"),
      tableOutput("summary_table"),
      tags$hr(),
      h4("Sample of Records (first 10)"),
      tableOutput("data_table")
    )
  )
)

# --------- Server ----------
server <- function(input, output, session) {
  
  # Populate countries
  observe({
    cn <- geodata::country_codes()$NAME
    updateSelectInput(session, "countries", choices = sort(unique(cn)))
  })
  
  # Build AOI geometry (uploaded shapefile or selected countries)
  study_area_geom_wkt <- reactive({
    if (input$input_type == "Upload Shapefile") {
      req(input$shapefile)
      tmp_dir <- dirname(input$shapefile$datapath[1])
      file.rename(input$shapefile$datapath, file.path(tmp_dir, input$shapefile$name))
      shp_path <- file.path(tmp_dir, input$shapefile$name)
      shp_path <- shp_path[grepl("\\.shp$", shp_path, ignore.case = TRUE)]
      req(length(shp_path) == 1)
      aoi <- sf::st_read(shp_path, quiet = TRUE)
      make_geometry_wkt(aoi)
    } else {
      req(input$countries)
      polys <- lapply(input$countries, country_polygon)
      aoi   <- do.call(rbind, polys)
      make_geometry_wkt(aoi)
    }
  })
  
  species_data <- reactiveVal(NULL)
  
  observeEvent(input$fetch_btn, {
    req(input$species)
    withProgress(message = "Fetching data…", value = 0, {
      geom_wkt <- study_area_geom_wkt()
      if (is.null(geom_wkt) || !nzchar(geom_wkt)) {
        output$fetch_status <- renderText("Error: invalid AOI geometry."); species_data(NULL); return()
      }
      
      if (input$input_type == "Select Countries" && length(input$countries) > 0) {
        per_country <- list(); n <- length(input$countries)
        for (i in seq_along(input$countries)) {
          incProgress(1/n, detail = paste("Country", i, "of", n))
          ctry <- input$countries[i]
          ctry_wkt <- tryCatch(make_geometry_wkt(country_polygon(ctry)), error = function(e) NA_character_)
          if (is.na(ctry_wkt)) next
          dt <- fetch_species_data(input$species, ctry_wkt, input$year_range)
          if (!is.null(dt) && nrow(dt)) { dt[, Country := ctry]; per_country[[length(per_country)+1]] <- dt }
        }
        data <- if (length(per_country)) rbindlist(per_country, use.names = TRUE, fill = TRUE) else NULL
      } else {
        data <- fetch_species_data(input$species, geom_wkt, input$year_range)
        if (!is.null(data) && nrow(data)) data[, Country := NA_character_]
      }
      
      if (is.null(data) || nrow(data) == 0) {
        output$fetch_status <- renderText("No data found for the selected inputs."); species_data(NULL); return()
      }
      
      species_data(unique(data))
      output$fetch_status <- renderText(sprintf(
        "Fetched %s records (%s–%s).",
        format(nrow(data), big.mark = ","), input$year_range[1], input$year_range[2]
      ))
    })
  })
  
  # Summary (per-country counts + unique coordinate pairs)
  summary_dt <- reactive({
    dt <- species_data(); req(dt)
    dt[, .(n_records = .N, n_unique_points = uniqueN(paste(longitude, latitude))),
       by = .(Country)][order(Country)]
  })
  
  output$summary_table <- renderTable({ summary_dt() })
  output$data_table    <- renderTable({ head(req(species_data()), 10) })
  
  output$map <- renderLeaflet({
    dt <- species_data(); req(dt)
    leaflet() %>%
      addTiles() %>%
      addCircleMarkers(
        data = dt, lng = ~longitude, lat = ~latitude,
        popup = ~paste0("<b>", Species, "</b>",
                        ifelse(!is.na(Country), paste0("<br/>Country: ", Country), ""),
                        "<br/>Year: ", year,
                        "<br/>Source: ", source),
        radius = 3, color = "red", opacity = 0.9, fillOpacity = 0.6
      )
  })
  
  # ---- Downloads (robust, no shinyFiles needed) ----
  output$dl_records <- downloadHandler(
    filename = function() {
      paste0(ifelse(nzchar(input$base_name), input$base_name, "records"), "_records.csv")
    },
    content = function(file) {
      dt <- species_data(); validate(need(!is.null(dt), "No data to save"))
      readr::write_csv(dt, file)
    }
  )
  
  output$dl_summary <- downloadHandler(
    filename = function() {
      paste0(ifelse(nzchar(input$base_name), input$base_name, "summary"), "_summary.csv")
    },
    content = function(file) {
      s <- summary_dt(); validate(need(!is.null(s), "No summary to save"))
      readr::write_csv(s, file)
    }
  )
}

shinyApp(ui, server)
