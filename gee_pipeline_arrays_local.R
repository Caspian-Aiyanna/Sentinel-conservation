# gee_pipeline_rgee_style.R
# Pipeline patterned after rgee repo & examples:
# - Setup: ee_install(), ee_Initialize()
# - sf->EE via sf_as_ee()
# - Downloads via ee_as_raster(), ee_imagecollection_to_local()
# - Arrays via Image$toArray()
# - Drive-as-staging for robust local writes (per rgee docs)

# ----------------------------
# 0) Setup (mirrors rgee README / vignettes)
# 0) Disable uv so reticulate doesn’t attach to the temp uv env
options(reticulate.use_uv = FALSE)

# 1) Pin reticulate to your real Python 3.11 BEFORE anything else loads Python
Sys.setenv(RETICULATE_PYTHON = "C:/Users/lenovo/AppData/Local/Programs/Python/Python311/python.exe")

# 2) Sanity checks
reticulate::py_config()                  # should show Python311 path above
reticulate::py_module_available("ee")    # should be TRUE; if FALSE, run next line:
# reticulate::py_install("earthengine-api", python = Sys.getenv("RETICULATE_PYTHON"))

# 3) Register that Python with rgee and initialize
rgee::ee_Initialize(email = NULL, local = TRUE, gcs = FALSE)
options(reticulate.use_uv = FALSE)

# If you haven’t authenticated this machine/account yet:
rgee::ee_Authenticate()   # browser opens → pick the same Google account you use for Earth Engine

# Then initialize (correct args for rgee 1.1.8):
rgee::ee_Initialize(drive = TRUE, gcs = FALSE)

# ----------------------------
req <- c("rgee","sf","dplyr","purrr","tibble","readr","glue","stringr","fs")
inst <- req[!sapply(req, requireNamespace, quietly=TRUE)]
if (length(inst)) install.packages(inst)
invisible(lapply(req, library, character.only = TRUE))


# ----------------------------
# 1) User controls
# ----------------------------
SHP_DIR        <- "central_africa_study_area"   # folder with .shp (from your CDS list)
YEARS          <- 2021:2024
DOWNLOAD_MODE  <- "local"               # "local" or "drive" (Drive tasks)
DRIVE_FOLDER   <- "GEE_Exports"
OUT_DIR        <- "outputs_rgee_style"
CLOUD_PCT_MAX  <- 20
AREA_TILE_ON_SQKM <- 2500               # if AOI > 2,500 km² -> tile local downloads
LOCAL_TILE_M   <- 50000                 # 50-km tiles for local pulls
USE_CLIMATE    <- FALSE                 # extend later if needed

# ----------------------------
# 2) Helper functions (shaped like rgee examples)
# ----------------------------

# Per rgee examples: convert sf to EE, filter collections, build reducers, etc.
mask_s2_clouds <- function(img) {
  qa <- img$select("QA60")
  cm <- qa$bitwiseAnd(bitwShiftL(1,10))$eq(0)
  ci <- qa$bitwiseAnd(bitwShiftL(1,11))$eq(0)
  img$updateMask(cm$And(ci))$copyProperties(img, img$propertyNames())
}

get_s2_ic <- function(year, roi) {
  ee$ImageCollection("COPERNICUS/S2_HARMONIZED")$
    filterBounds(roi)$
    filterDate(ee$Date$fromYMD(year,1,1), ee$Date$fromYMD(year,12,31))$
    filter(ee$Filter$lt("CLOUDY_PIXEL_PERCENTAGE", CLOUD_PCT_MAX))$
    map(mask_s2_clouds)$
    select(c("B2","B4","B8"))
}

ndvi_year <- function(year, roi) {
  get_s2_ic(year, roi)$map(function(i) i$normalizedDifference(c("B8","B4"))$rename("NDVI"))$
    median()$clip(roi)$rename("NDVI")
}

evi_year <- function(year, roi) {
  get_s2_ic(year, roi)$map(function(i){
    i$expression("2.5*((NIR-RED)/(NIR + 6*RED - 7.5*BLUE + 1))",
                 list(NIR=i$select("B8"), RED=i$select("B4"), BLUE=i$select("B2")))$rename("EVI")
  })$median()$clip(roi)$rename("EVI")
}

topography_img <- function(roi){
  dem <- ee$Image("USGS/SRTMGL1_003")$clip(roi)$rename("elevation")
  slope <- ee$Terrain$slope(dem)$rename("Slope")
  aspect <- ee$Terrain$aspect(dem)$rename("Aspect")
  dem$addBands(slope)$addBands(aspect)
}

esa_worldcover <- function(year, roi){
  id <- if (year==2020) "ESA/WorldCover/v100" else glue("ESA/WorldCover/v200/{year}")
  tryCatch(ee$Image(id)$select("Map")$clip(roi)$rename(glue("WorldCover_{year}")), error=function(e) NULL)
}

mcd12q1_year <- function(year, roi){
  ic <- ee$ImageCollection("MODIS/061/MCD12Q1")$
    filterDate(ee$Date$fromYMD(year,1,1), ee$Date$fromYMD(year,12,31))
  tryCatch(ic$first()$select("LC_Type1")$clip(roi)$rename(glue("LULC_{year}")), error=function(e) NULL)
}

# Stats for ImageCollection (pattern from examples site)
ic_stats <- function(ic){
  n <- tryCatch(ic$size()$getInfo(), error=function(e) NA)
  if (is.na(n) || n==0) return(list(count=0,start=NA,end=NA))
  f <- ic$sort("system:time_start")$first()
  l <- ic$sort("system:time_start", FALSE)$first()
  list(
    count = n,
    start = tryCatch(ee$Date(f$get("system:time_start"))$format("YYYY-MM-dd")$getInfo(), error=function(e) NA),
    end   = tryCatch(ee$Date(l$get("system:time_start"))$format("YYYY-MM-dd")$getInfo(), error=function(e) NA)
  )
}

# rgee-native download helpers (match docs):
# - ee_as_raster(): single Image → local via "drive" staging (recommended for big rasters)
# - ee_imagecollection_to_local(): bulk IC export (uses the same machinery)
download_image_local <- function(img, region_sf, out_path, scale, maxPixels=1e13){
  ee_as_raster(
    image = img,
    region = sf_as_ee(region_sf),
    dsn = out_path,
    via = "drive",            # per docs: robust path (Drive staging) for large downloads
    scale = scale,
    maxPixels = maxPixels
  )
}

download_image_drive_task <- function(img, description, scale, region, folder, maxPixels=1e13){
  ee_image_to_drive(
    image = img, description = description, folder = folder,
    fileFormat = "GeoTIFF", region = region, scale = scale, maxPixels = maxPixels
  )$start()
}

# Simple fishnet tiler (only when AOI is large and DOWNLOAD_MODE == "local")
make_grid_tiles <- function(roi_sf, tile_size_m = 50000) {
  bb <- sf::st_transform(roi_sf, 3857) |> sf::st_bbox()
  xs <- seq(bb["xmin"], bb["xmax"], by = tile_size_m)
  ys <- seq(bb["ymin"], bb["ymax"], by = tile_size_m)
  cells <- purrr::map2(rep(xs[-length(xs)], each=length(ys)-1), rep(ys[-length(ys)], times=length(xs)-1),
                       ~ sf::st_polygon(list(rbind(
                         c(.x,         .y),
                         c(.x+tile_size_m, .y),
                         c(.x+tile_size_m, .y+tile_size_m),
                         c(.x,         .y+tile_size_m),
                         c(.x,         .y)
                       ))))
  grid <- sf::st_as_sf(sf::st_sfc(cells, crs=3857)) |> sf::st_transform(sf::st_crs(roi_sf))
  sf::st_intersection(grid, sf::st_make_valid(roi_sf))
}

download_tiled_local <- function(img, region_sf, out_path, scale, tile_m, maxPixels=1e13){
  tiles <- make_grid_tiles(region_sf, tile_m)
  for (k in seq_len(nrow(tiles))){
    part <- sub("\\.tif$", glue("_tile{sprintf('%03d',k)}.tif"), out_path)
    ee_as_raster(
      image = img,
      region = sf_as_ee(tiles[k,]),
      dsn = part,
      via = "drive",
      scale = scale,
      maxPixels = maxPixels
    )
  }
}

# ----------------------------
# 3) AOI loop (per rgee examples: sf -> sf_as_ee -> operations -> export)
# ----------------------------
fs::dir_create(OUT_DIR)
shps <- fs::dir_ls(SHP_DIR, glob = "*.shp")
if (!length(shps)) stop("No .shp files found in SHP_DIR")

for (shp in shps){
  aoi_sf   <- suppressWarnings(sf::st_read(shp, quiet = TRUE)) |> sf::st_make_valid()
  aoi_name <- fs::path_ext_remove(fs::path_file(shp)) |> stringr::str_squish()
  aoi_dirs <- list(
    base = fs::path(OUT_DIR, aoi_name),
    overview = fs::path(OUT_DIR, aoi_name, "overview"),
    ndvi = fs::path(OUT_DIR, aoi_name, "rasters","ndvi"),
    evi  = fs::path(OUT_DIR, aoi_name, "rasters","evi"),
    topo = fs::path(OUT_DIR, aoi_name, "rasters","topo"),
    wc   = fs::path(OUT_DIR, aoi_name, "rasters","worldcover"),
    lulc = fs::path(OUT_DIR, aoi_name, "rasters","lulc_modis"),
    arrays = fs::path(OUT_DIR, aoi_name, "arrays")
  )
  lapply(aoi_dirs, fs::dir_create, recurse=TRUE)
  
  roi <- sf_as_ee(aoi_sf)$geometry()
  
  # Decide tiling threshold for local downloads
  area_km2 <- as.numeric(sum(sf::st_area(sf::st_transform(aoi_sf, 6933))))/1e6
  use_tiles <- (DOWNLOAD_MODE=="local") && (area_km2 > AREA_TILE_ON_SQKM)
  message(glue("AOI {aoi_name}: ~{round(area_km2)} km² | local tiles: {use_tiles}"))
  
  # ---- Overview BEFORE exports (pattern: get IC stats, then write CSV)
  overview_rows <- list()
  for (yr in YEARS){
    s2_ic   <- get_s2_ic(yr, roi)
    s2_meta <- ic_stats(s2_ic)
    overview_rows[[length(overview_rows)+1]] <- tibble::tibble(
      product_group="Sentinel-2", collection_id="COPERNICUS/S2_HARMONIZED",
      year=yr, count=s2_meta$count, date_start=s2_meta$start, date_end=s2_meta$end,
      nominal_scale=10, bands="B2,B4,B8→NDVI,EVI", note=NA_character_
    )
    mcd_ic <- ee$ImageCollection("MODIS/061/MCD12Q1")$
      filterDate(ee$Date$fromYMD(yr,1,1), ee$Date$fromYMD(yr,12,31))
    mcd_meta <- ic_stats(mcd_ic)
    overview_rows[[length(overview_rows)+1]] <- tibble::tibble(
      product_group="MODIS LULC", collection_id="MODIS/061/MCD12Q1",
      year=yr, count=mcd_meta$count, date_start=mcd_meta$start, date_end=mcd_meta$end,
      nominal_scale=500, bands="LC_Type1", note=NA_character_
    )
    wc_id <- if (yr==2020) "ESA/WorldCover/v100" else glue("ESA/WorldCover/v200/{yr}")
    wc    <- esa_worldcover(yr, roi)
    overview_rows[[length(overview_rows)+1]] <- tibble::tibble(
      product_group="ESA WorldCover", collection_id=wc_id, year=yr,
      count=if (is.null(wc)) 0 else 1, date_start=NA_character_, date_end=NA_character_,
      nominal_scale=10, bands=if (is.null(wc)) NA_character_ else "Map",
      note=if (is.null(wc)) "Dataset not available for this year" else NA_character_
    )
  }
  overview_rows[[length(overview_rows)+1]] <- tibble::tibble(
    product_group="Topography", collection_id="USGS/SRTMGL1_003",
    year=NA_integer_, count=1, date_start=NA_character_, date_end=NA_character_,
    nominal_scale=30, bands="elevation,Slope,Aspect", note=NA_character_
  )
  ov <- dplyr::bind_rows(overview_rows) |> dplyr::arrange(product_group, year)
  ov_path <- fs::path(aoi_dirs$overview, glue("gee_overview_{format(Sys.time(),'%Y%m%d_%H%M%S')}.csv"))
  readr::write_csv(ov, ov_path)
  message(glue("Overview saved: {ov_path}"))
  
  # ---- Build images (per year + static)
  topo <- topography_img(roi)
  ndvi_imgs <- purrr::map(YEARS, ~ ndvi_year(.x, roi)) |> rlang::set_names(YEARS)
  evi_imgs  <- purrr::map(YEARS, ~ evi_year(.x, roi))  |> rlang::set_names(YEARS)
  wc_imgs   <- purrr::map(YEARS, ~ esa_worldcover(.x, roi)) |> rlang::set_names(YEARS)
  lulc_imgs <- purrr::map(YEARS, ~ mcd12q1_year(.x, roi))   |> rlang::set_names(YEARS)
  
  # Array “cube” (rgee style: Image$toArray). Order: NDVI_yr1, EVI_yr1, NDVI_yr2, EVI_yr2, ...
  s2_pair_ic <- purrr::map(YEARS, function(yr) ee$Image$cat(ndvi_imgs[[as.character(yr)]],
                                                            evi_imgs[[as.character(yr)]])) |>
    purrr::reduce(ee$Image$addBands)
  s2_array   <- s2_pair_ic$toArray()$rename("S2_metrics")  # single array band (per EE API)
  
  # Friendlier multiband stack for GIS
  s2_multiband <- NULL
  for (yr in YEARS){
    pair <- ee$Image$cat(
      ndvi_imgs[[as.character(yr)]]$rename(glue("NDVI_{yr}")),
      evi_imgs[[as.character(yr)]]$rename(glue("EVI_{yr}"))
    )
    s2_multiband <- if (is.null(s2_multiband)) pair else s2_multiband$addBands(pair)
  }
  
  # ----------------------------
  # 4) Exports (matching rgee download helpers / Drive tasks)
  # ----------------------------
  if (DOWNLOAD_MODE == "drive"){
    # Topography
    download_image_drive_task(topo$select("elevation"), glue("{aoi_name}_DEM_30m"), 30, roi, DRIVE_FOLDER)
    download_image_drive_task(topo$select("Slope"),     glue("{aoi_name}_Slope_30m"), 30, roi, DRIVE_FOLDER)
    download_image_drive_task(topo$select("Aspect"),    glue("{aoi_name}_Aspect_30m"),30, roi, DRIVE_FOLDER)
    # S2 metrics per year
    for (yr in YEARS){
      download_image_drive_task(ndvi_imgs[[as.character(yr)]], glue("{aoi_name}_NDVI_{yr}_10m"), 10, roi, DRIVE_FOLDER)
      download_image_drive_task(evi_imgs[[as.character(yr)]],  glue("{aoi_name}_EVI_{yr}_10m"),  10, roi, DRIVE_FOLDER)
    }
    # ESA WorldCover / MODIS LULC
    for (yr in YEARS){
      if (!is.null(wc_imgs[[as.character(yr)]]))
        download_image_drive_task(wc_imgs[[as.character(yr)]], glue("{aoi_name}_WorldCover10m_{yr}"), 10, roi, DRIVE_FOLDER)
      if (!is.null(lulc_imgs[[as.character(yr)]]))
        download_image_drive_task(lulc_imgs[[as.character(yr)]], glue("{aoi_name}_MODIS_LULC_{yr}_500m"), 500, roi, DRIVE_FOLDER)
    }
    # Array + multiband
    download_image_drive_task(s2_array,    glue("{aoi_name}_S2_metrics_2021_2024_array"),     10, roi, DRIVE_FOLDER)
    download_image_drive_task(s2_multiband,glue("{aoi_name}_S2_metrics_2021_2024_multiband"), 10, roi, DRIVE_FOLDER)
    message("Drive export tasks submitted; monitor with ee_monitoring().")
    
  } else if (DOWNLOAD_MODE == "local"){
    # Decide tiling for big AOIs
    tile <- use_tiles
    # Topography
    dem_path <- fs::path(aoi_dirs$topo, "DEM_30m.tif")
    slp_path <- fs::path(aoi_dirs$topo, "Slope_30m.tif")
    asp_path <- fs::path(aoi_dirs$topo, "Aspect_30m.tif")
    if (tile){
      download_tiled_local(topo$select("elevation"), aoi_sf, dem_path, 30, LOCAL_TILE_M)
      download_tiled_local(topo$select("Slope"),     aoi_sf, slp_path, 30, LOCAL_TILE_M)
      download_tiled_local(topo$select("Aspect"),    aoi_sf, asp_path, 30, LOCAL_TILE_M)
    } else {
      download_image_local(topo$select("elevation"), aoi_sf, dem_path, 30)
      download_image_local(topo$select("Slope"),     aoi_sf, slp_path, 30)
      download_image_local(topo$select("Aspect"),    aoi_sf, asp_path, 30)
    }
    
    # S2 metrics per year
    for (yr in YEARS){
      ndvi_path <- fs::path(aoi_dirs$ndvi, glue("NDVI_{yr}_10m.tif"))
      evi_path  <- fs::path(aoi_dirs$evi,  glue("EVI_{yr}_10m.tif"))
      if (tile){
        download_tiled_local(ndvi_imgs[[as.character(yr)]], aoi_sf, ndvi_path, 10, LOCAL_TILE_M)
        download_tiled_local(evi_imgs[[as.character(yr)]],  aoi_sf, evi_path,  10, LOCAL_TILE_M)
      } else {
        download_image_local(ndvi_imgs[[as.character(yr)]], aoi_sf, ndvi_path, 10)
        download_image_local(evi_imgs[[as.character(yr)]],  aoi_sf, evi_path,  10)
      }
    }
    
    # ESA WorldCover / MODIS LULC
    for (yr in YEARS){
      if (!is.null(wc_imgs[[as.character(yr)]])){
        wc_path <- fs::path(aoi_dirs$wc, glue("WorldCover10m_{yr}.tif"))
        if (tile) download_tiled_local(wc_imgs[[as.character(yr)]], aoi_sf, wc_path, 10, LOCAL_TILE_M)
        else      download_image_local(wc_imgs[[as.character(yr)]], aoi_sf, wc_path, 10)
      }
      if (!is.null(lulc_imgs[[as.character(yr)]])){
        lu_path <- fs::path(aoi_dirs$lulc, glue("MODIS_LULC_{yr}_500m.tif"))
        if (tile) download_tiled_local(lulc_imgs[[as.character(yr)]], aoi_sf, lu_path, 500, LOCAL_TILE_M)
        else      download_image_local(lulc_imgs[[as.character(yr)]], aoi_sf, lu_path, 500)
      }
    }
    
    # Arrays + multiband stacks
    arr_path <- fs::path(aoi_dirs$arrays, "S2_metrics_2021_2024_array.tif")
    mb_path  <- fs::path(aoi_dirs$arrays, "S2_metrics_2021_2024_multiband.tif")
    if (tile){
      download_tiled_local(s2_array,    aoi_sf, arr_path, 10, LOCAL_TILE_M)
      download_tiled_local(s2_multiband,aoi_sf, mb_path,  10, LOCAL_TILE_M)
    } else {
      download_image_local(s2_array,     aoi_sf, arr_path, 10)
      download_image_local(s2_multiband, aoi_sf, mb_path,  10)
    }
    message(glue("Local downloads complete for AOI: {aoi_name}"))
  } else {
    stop('DOWNLOAD_MODE must be "local" or "drive"')
  }
}
