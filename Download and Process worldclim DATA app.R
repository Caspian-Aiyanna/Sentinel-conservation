library(shiny)
library(geodata)
library(raster)
library(leaflet)
library(sf)
library(terra)
library(shinyFiles)

#UI----
ui <- fluidPage(
  titlePanel("Download and Process Bioclimatic Data"),
  
  sidebarLayout(
    sidebarPanel(
      selectInput("input_type", "Select Input Type",
                  choices = c("Upload Shapefile", "Select Country")),
      
      conditionalPanel(
        condition = "input.input_type == 'Upload Shapefile'",
        fileInput("shapefile", "Upload Study Area Shapefile (.shp)", 
                  multiple = TRUE, 
                  accept = c(".shp", ".shx", ".dbf", ".prj"))
      ),
      
      conditionalPanel(
        condition = "input.input_type == 'Select Country'",
        selectInput("country", "Select Country", 
                    choices = geodata::country_codes()$NAME)
      ),
      
      selectInput("model", "Select Climate Model", 
                  choices = c("ACCESS-CM2", "ACCESS-ESM1-5", "AWI-CM-1-1-MR", "BCC-CSM2-MR", 
                              "CanESM5", "CanESM5-CanOE", "CMCC-ESM2", "CNRM-CM6-1", "CNRM-CM6-1-HR", 
                              "CNRM-ESM2-1", "EC-Earth3-Veg", "EC-Earth3-Veg-LR", "FIO-ESM-2-0", 
                              "GFDL-ESM4", "GISS-E2-1-G", "GISS-E2-1-H", "HadGEM3-GC31-LL", "INM-CM4-8", 
                              "INM-CM5-0", "IPSL-CM6A-LR", "MIROC-ES2L", "MIROC6", "MPI-ESM1-2-HR", 
                              "MPI-ESM1-2-LR", "MRI-ESM2-0", "UKESM1-0-LL")),
      
      selectInput("ssp", "Select SSP Scenario", choices = c("126", "245", "370", "585")),
      
      selectInput("time", "Select Time Period", 
                  choices = c("2021-2040", "2041-2060", "2061-2080")),
      
      selectInput("resolution", "Select Resolution (km)", 
                  choices = c("10", "5", "2.5")),
      
      shinyDirButton("dir", "Browse Output Directory", "Select folder to save outputs"),
      
      actionButton("download_btn", "Download and Process Data"),
      
      selectInput("layer_select", "Select Bioclimatic Variable to Display",
                  choices = paste0("Bio_", 1:19))
    ),
    
    mainPanel(
      leafletOutput("map", height = "600px"),
      textOutput("layer_info")
    )
  )
)

#Server----
server <- function(input, output, session) {
  volumes <- getVolumes()()
  shinyDirChoose(input, "dir", roots = volumes, session = session)
  
  output_dir <- reactive({
    req(input$dir)
    parseDirPath(roots = volumes, input$dir)
  })
  
  processed_rasters <- reactiveVal(NULL)
  
  study_area <- reactive({
    if (input$input_type == "Upload Shapefile") {
      req(input$shapefile)
      temp_dir <- dirname(input$shapefile$datapath[1])
      orig_names <- input$shapefile$name
      new_paths <- file.path(temp_dir, orig_names)
      file.rename(input$shapefile$datapath, new_paths)
      shp_path <- new_paths[grep("\\.shp$", new_paths)]
      return(sf::st_read(shp_path, quiet = TRUE))
    } else {
      req(input$country)
      country_shape <- geodata::gadm(country = input$country, level = 0, path = tempdir())
      return(sf::st_as_sf(country_shape))
    }
  })
  
  observeEvent(input$download_btn, {
    req(study_area())
    req(input$model, input$ssp, input$time, input$resolution, output_dir())
    
    if (!dir.exists(output_dir())) {
      dir.create(output_dir(), recursive = TRUE)
    }
    
    withProgress(message = 'Processing...', value = 0, {
      clim_fut <- geodata::cmip6_world(
        model = input$model,
        ssp = input$ssp,
        time = input$time,
        var = "bioc",
        res = as.numeric(input$resolution),
        path = tempdir()
      )
      
      study_area_vect <- vect(study_area())
      raster_list <- list()
      n_layers <- terra::nlyr(clim_fut)
      
      for (i in 1:n_layers) {
        incProgress(1/n_layers)
        band <- clim_fut[[i]]
        cropped_band <- terra::crop(band, study_area_vect)
        masked_band <- terra::mask(cropped_band, study_area_vect)
        output_file <- file.path(output_dir(), paste0("Bio_", i, ".tif"))
        terra::writeRaster(masked_band, filename = output_file, overwrite = TRUE)
        raster_list[[i]] <- raster(output_file)
      }
      
      processed_rasters(raster_list)
      updateSelectInput(session, "layer_select",
                        choices = paste0("Bio_", 1:19))
      
      showNotification("Processing complete! Select a layer to visualize.", type = "message")
    })
  })
  
  bio_descriptions <- c(
    "Annual Mean Temperature",
    "Mean Diurnal Range",
    "Isothermality",
    "Temperature Seasonality",
    "Max Temperature of Warmest Month",
    "Min Temperature of Coldest Month",
    "Temperature Annual Range",
    "Mean Temperature of Wettest Quarter",
    "Mean Temperature of Driest Quarter",
    "Mean Temperature of Warmest Quarter",
    "Mean Temperature of Coldest Quarter",
    "Annual Precipitation",
    "Precipitation of Wettest Month",
    "Precipitation of Driest Month",
    "Precipitation Seasonality",
    "Precipitation of Wettest Quarter",
    "Precipitation of Driest Quarter",
    "Precipitation of Warmest Quarter",
    "Precipitation of Coldest Quarter"
  )
  
  output$map <- renderLeaflet({
    req(processed_rasters())
    req(input$layer_select)
    
    layer_num <- as.numeric(gsub("Bio_", "", input$layer_select))
    current_raster <- processed_rasters()[[layer_num]]
    
    pal <- colorNumeric(c("#0C2C84", "#41B6C4", "#FFFFCC"), 
                        values(current_raster),
                        na.color = "transparent")
    
    leaflet() %>%
      addProviderTiles(providers$CartoDB.Positron) %>%
      addRasterImage(current_raster, 
                     colors = pal, 
                     opacity = 0.7) %>%
      addLegend(pal = pal, 
                values = values(current_raster),
                title = bio_descriptions[layer_num])
  })
  
  output$layer_info <- renderText({
    req(input$layer_select)
    layer_num <- as.numeric(gsub("Bio_", "", input$layer_select))
    paste("Currently displaying:", bio_descriptions[layer_num])
  })
}

#Shiny App----
shinyApp(ui, server)
