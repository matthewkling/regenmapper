
# this script generates:
  # - occurrence probability predictions for focal species
  # - 30 m resolution, topography-adjusted, western CONUS
  # - current era
  # - free params optimized for accuracy via cross-validation
  # - 2 models sper species: output rasters have a layer for all life stages, and a seedling-only layer


library(sf)
library(analogs)
library(terra)
library(tidyverse)
library(tidyterra)



# parameters you might want to change -------------------------

# directory paths for inputs and results
indir <- "/srv/projects/regenmapper/input_data"
outdir <- "/srv/projects/regenmapper/output_data"

# climate variables used for prediction
# see details and additional options in treshift app
vars <- c("cwd", "tmincm", "tmaxwm", "ppt")

# geographic bounding box for output rasters
bbox <- ext(-130, -100, 25, 50)

# species to model
species <- c("Pinus ponderosa", "Pseudotsuga menziesii")



# load and prep input data ----------------------------------------

# FIA
fia_topoclim <- read_csv(file.path(indir, "fia_topo.csv")) %>% # version w topo and climate
  select(x, y, northness:tmaxwm) %>%
  distinct()
fia <- read_csv(file.path(indir, "fia_treeshift.csv")) %>% # version w regen
  left_join(fia_topoclim, relationship = "many-to-many")

# topography (30 m, from prep_topo_rasters.R)
ne <- rast(file.path(indir, "northness_eastness_lonlat.tif"))

# CHELSA climate (1 km)
clim <- rast(file.path(indir, "clim_historical.tif"))
x <- clim[[vars]] %>% crop(bbox)



# function to fit and predict model for a single species -----------------------

predict_species <- function(spp, redo = FALSE){
  
  message(spp)
  
  if(!redo && any(grepl(str_replace(spp, " ", "_"), list.files(outdir)))){
    message("... result already exists; skipping ...")
    return("skipped")
  }
  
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
  message("... optimizing parameters ...")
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
         lambda %in% range(eval$l))) warning("boundary hit, no internal optimum")
  message("        clim bandwidth = ", env, "; geog bandwidth = ", geog, "; lambda = ", lambda)
  
  ## fit analog model ---------------------
  message("...fitting analog model...")
  fit_topo <- analog_regression(x, pool, y = y, covariates = as.data.frame(covariates),
                                env = kernel("gaussian", env, env*5),
                                geog = kernel("gaussian", geog, geog*5),
                                lambda = lambda)
  
  ## predict at high res --------------------
  predict <- function(fit, northness, eastness, out = "fitted.tif",
                      tmp = "fit_hd.tif", reuse_tmp = TRUE) {
    
    terraOptions(memfrac = 0.5, memmax = 64)
    gopt <- c("COMPRESS=ZSTD", "TILED=YES", "BIGTIFF=YES", "NUM_THREADS=8")
    
    if (is.na(crs(fit)) || crs(fit) == "") crs(fit) <- crs(northness)
    
    message("... resampling coefs to 30 m ...")
    fit_hd <- terra::resample(fit, northness, method = "bilinear",
                              filename = tmp, overwrite = TRUE, threads = TRUE,
                              wopt = list(datatype = "FLT4S", gdal = gopt))
    
    
    message("... computing fitted values ...")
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
         wopt = list(names = c("species", "seedling"),
                     datatype = "FLT4S", gdal = gopt))
    unlink(tmp)
    fitted
    
  }
  outfile <- paste0(outdir, "/", str_replace(spp, " ", "_"),
                    "_e", env, "_g", geog, "_l", lambda, ".tif")
  fitted <- predict(fit_topo, ne$northness, ne$eastness, out = outfile)
  fitted
}

# apply function to focal species
map(species, predict_species)


