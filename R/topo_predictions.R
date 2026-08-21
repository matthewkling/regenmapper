

library(sf)
library(analogs)
library(terra)
library(tidyverse)
library(tidyterra)


# prep topo data ---------------------------------
bbox <- ext(-130, -100, 25, 50)

prep_topo <- function(){
      # load landfire elevation raster
      # elevation <- rast("~/data/landfire/LF2020_Elev_CONUS/Tif/LF2020_Elev_CONUS.tif")
      # writeRaster(elevation, "data/elev.tif")
      elevation <- rast("data/elev.tif")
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

# prep_topo()

ne <- rast("big_data/northness_eastness_lonlat.tif")



# prep regression inputs ----------------------------------------

# load FIA and CHELSA data
fia_topoclim <- read_csv("big_data/fia.csv") %>% # version w topo and climate
      select(x, y, northness:tmaxwm) %>%
      distinct()
fia <- read_csv("../treeshift/data/fia.csv") %>% # version w regen
      left_join(fia_topoclim)

clim <- rast("../treeshift/data/clim_historical.tif")
fut <- rast("../treeshift/data/clim_future/ssp370_2071-2100_gfdl-esm4.tif")

vars <- c("cwd", "tmincm", "tmaxwm", "ppt")
x <- clim[[vars]] %>% crop(bbox)
# x2 <- fut[[vars]] %>% crop(bbox)



predict_species <- function(spp){

      message(spp)

      ## prep FIA data ------------------
      fia_spp <- fia %>%
            filter(between(x, bbox$xmin, bbox$xmax),
                   between(y, bbox$ymin, bbox$ymax)) %>%
            group_by(x, y) %>%
            summarize(cwd = mean(cwd),
                      aet = mean(aet),
                      tmincm = mean(tmincm),
                      tmaxwm = mean(tmaxwm),
                      ppt = mean(ppt),
                      northness = mean(northness, na.rm = T),
                      eastness = mean(eastness, na.rm = T),
                      species_pres = any(species == spp, na.rm = T),
                      seedling_pres = any(species == spp & n_seedlings > 0, na.rm = T),
                      .groups = "drop") %>%
            na.omit()
      pool <- fia_spp %>% select(x, y, all_of(vars))
      covariates <- fia_spp %>% select(northness, eastness)
      y <- as.matrix(select(fia_spp, species_pres, seedling_pres)) * 1

      ## optimize bandwidths via LOOCV ------------------------
      message("optimizing...")
      test <- function(e, g, l){
            analog_cv(analog_regression,
                      pool = pool, y = y, covariates = as.data.frame(covariates),
                      env = kernel("gaussian", e, e*5),
                      geog = kernel("gaussian", g, g*5),
                      lambda = l) %>%
                  cv_performance() %>%
                  mutate(env = e, geog = g, lambda = l)
      }
      eval <- expand_grid(e = c(.1, .2, .4),
                          g = c(10, 20, 40),
                          l = c(.3, 1, 3, 10)) %>%
            pmap_dfr(test)
      optimal <- eval %>%
            filter(metric != "n", metric != "tss_threshold") %>%
            mutate(value = ifelse(metric == "brier", -value, value)) %>% # lower is better for brier
            group_by(variable, metric) %>%
            filter(value == max(value)) %>%
            arrange(metric, variable)
      env <- median(optimal$env)
      geog <- median(optimal$geog)
      lambda <- median(optimal$lambda)
      if(any(env %in% range(eval$e),
             geog %in% range(eval$g),
             lambda %in% range(eval$l))) stop("boundary hit, no internal optimum")
      message("    clim bandwidth = ", env, "; geog bandwidth = ", geog, "; lambda = ", lambda)

      ## fit analog model ---------------------
      message("fitting...")
      fit_topo <- analog_regression(x, pool, y = y, covariates = as.data.frame(covariates),
                                    env = kernel("gaussian", env, env*5),
                                    geog = kernel("gaussian", geog, geog*5),
                                    lambda = lambda)

      ## predict at high res --------------------
      message("predicting...")
      predict <- function(fit, northness, eastness, out = "fitted.tif", tmp = "fit_hd.tif") {

            terraOptions(threads = 8, memfrac = 0.7)
            gopt <- c("COMPRESS=ZSTD", "TILED=YES", "BIGTIFF=YES")

            fit_hd <- terra::resample(fit, northness, method = "bilinear", threads = TRUE,
                                      filename = tmp, overwrite = TRUE,
                                      wopt = list(gdal = gopt))
            crs(fit_hd) <- crs(northness)

            x <- c(fit_hd[[c("coef_intercept_species_pres",
                             "coef_northness_species_pres",
                             "coef_eastness_species_pres",
                             "coef_intercept_seedling_pres",
                             "coef_northness_seedling_pres",
                             "coef_eastness_seedling_pres")]],
                   northness, eastness)

            fitted <- lapp(x,
                           fun = function(i1, n1, e1, i2, n2, e2, N, E) {
                                 cbind(pmin(pmax(i1 + N * n1 + E * e1, 0), 1),
                                       pmin(pmax(i2 + N * n2 + E * e2, 0), 1))
                           },
                           filename = out, overwrite = TRUE,
                           wopt = list(names = c("species", "seedling"), gdal = gopt))

            unlink(tmp)
            fitted
      }
      outfile <- paste0("data/westwide/", str_replace(spp, " ", "_"),
                        "_e", env, "_g", geog, "_l", lambda, ".tif")
      fitted <- predict(fit_topo, ne$northness, ne$eastness, out = outfile)
}

species <- c("Pinus ponderosa", "Pseudotsuga menziesii")

map(species, predict_species)


f <- list.files("data/westwide", pattern = "g20", full.names = T)
for(i in f){
      r <- rast(i)
      gopt <- c("COMPRESS=ZSTD", "TILED=YES", "BIGTIFF=YES")
      writeRaster(r$species, gsub("\\.tif", "_species.tif", i),
                  wopt = list(gdal = gopt))
      writeRaster(r$seedling, gsub("\\.tif", "_seedling.tif", i),
                  wopt = list(gdal = gopt))
}


