

library(terra)
library(tidyverse)

bbox <- ext(-130, -100, 25, 50)

prep_topo <- function(dir = "/srv/projects/regenmapper/input_data"){
  # load landfire elevation raster
  # elevation <- rast("~/data/landfire/LF2020_Elev_CONUS/Tif/LF2020_Elev_CONUS.tif")
  # writeRaster(elevation, "data/elev.tif")
  elevation <- rast(file.path(dir, "elev.tif"))
  NAflag(elevation) <- -9999
  
  # crop to focal area, project to lonlat
  bbox_vect <- vect(bbox)
  crs(bbox_vect) <- crs("EPSG:4269")
  bbox_vect <- project(bbox_vect, crs(elevation))
  
  # derive hd topo vars
  topo <- elevation %>%
    crop(bbox_vect) %>%
    terrain(v = c("slope", "aspect"))
  
  slope <- topo$slope * (pi / 180)
  aspect <- topo$aspect * (pi / 180)
  writeRaster(c(slope, aspect), "big_data/slope_aspect.tif")
  
  sa <- rast("big_data/slope_aspect.tif")
  ss <- sin(sa$slope)
  ca <- cos(sa$aspect)
  sa <- sin(sa$aspect)
  ne <- rast(c(northness = ca * ss,
               eastness = sa * ss))
  writeRaster(ne, "big_data/northness_eastness.tif", overwrite = T)
  
  ne <- rast("big_data/northness_eastness.tif")
  ne <- ne %>%
    project(crs("EPSG:4269"),
            filename = "big_data/northness_eastness_lonlat.tif")
}

prep_topo()