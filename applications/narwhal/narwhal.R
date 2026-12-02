#remotes::install_github('bmcclintock/langevinSSM')
library(langevinSSM)
library(terra)
library(readr)
library(dplyr)
library(ggplot2)

set.seed(1,kind="Mersenne-Twister",normal.kind = "Inversion")

source("applications/narwhal/getCovs.R")
origextent <- ext(c(469606.176308853, 628137.927473616, 7968123.93718224, 8212082.12420781))

scaleFactor <- 1000

model <- "underdamped"

# expand raster boundaries by 200 kilometers in every direction
covs_buffered <- getCovs(buffer_meters = 200000, target_res = 821.408)

# Land: full-resolution GSHHG coastline polygons (level 1) instead of the ETOPO 1' land mask (elevation > 0).
# ETOPO misses the inner 1-4 km of the narrow fjords: 172 of the 182 GPS fixes more than one cell inside the ETOPO
# land are in water by the GSHHG polygons. Only the polygons in the study area are read (from the zip on GitHub,
# without downloading all 150 MB) and saved once
library(sf)
sf_use_s2(FALSE)
box <- st_as_sfc(st_bbox(covs_buffered$bathy))
gshhg <- "applications/narwhal/GSHHS_f_L1_narwhal.gpkg"
if (!file.exists(gshhg)) {
  url <- "https://github.com/GenericMappingTools/gshhg-gmt/releases/download/2.3.7/gshhg-shp-2.3.7.zip"
  ll <- st_as_text(st_as_sfc(st_bbox(st_transform(st_segmentize(box, 10000), 4326))))
  land <- try(st_read(paste0("/vsizip//vsicurl/", url, "/GSHHS_shp/f/GSHHS_f_L1.shp"), wkt_filter = ll, quiet = TRUE), silent = TRUE)
  if (inherits(land, "try-error")) {                           # GDAL without remote access: download the zip once
    zipfile <- tempfile(fileext = ".zip")
    options(timeout = max(3600, getOption("timeout")))
    download.file(url, zipfile, mode = "wb")
    land <- st_read(paste0("/vsizip/", zipfile, "/GSHHS_shp/f/GSHHS_f_L1.shp"), wkt_filter = ll, quiet = TRUE)
    unlink(zipfile)
  }
  land <- suppressWarnings(st_intersection(st_make_valid(st_transform(land, crs(covs_buffered$bathy))), box))
  land <- st_collection_extract(land[!st_is_empty(land), ], "POLYGON")
  st_write(land, gshhg, quiet = TRUE)
}
land <- st_read(gshhg, quiet = TRUE)

# water = 1 (allowed), land = 0 (restricted): a cell is land if its center is inside a GSHHG polygon
mask <- terra::rasterize(terra::vect(land), terra::rast(covs_buffered$bathy), field = 0, background = 1)
plotRaster(mask,extent=origextent)
maskBuff <- maskBuffer(mask,bufferCells=0)
plotRaster(maskBuff,extent=origextent)

# exact signed distance (m) from each cell centre to the GSHHG coastline (positive at sea, negative on land)
barrier <- prepBarrier(land, template = covs_buffered$bathy, restricted = TRUE)

d2c <- barrier

# ETOPO has the fjord heads that GSHHG puts in water as land (elevation mostly 0-100 m there):
# their depth is set to 0 m, the shoreline
bathy <- terra::ifel(covs_buffered$bathy > 0, 0, covs_buffered$bathy)

plot(bathy, main = "bathymetry")
plotRaster(d2c,extent=origextent)
plot(barrier, main = "signed distance field")

narRaw <- read_csv("https://raw.githubusercontent.com/Fanny-Dupont/Langevin_SSM/284de22e4746cc393a9019f0f13c8ee6fef45dcc/Code_Case_Study/Narwhal_Case_Study.csv")
narRaw$animal <- sub("-.*", "", narRaw$ID)
narRaw <- narRaw %>%
          mutate(X=X*1000,Y=Y*1000,smaj=smaj*1000,smin=smin*1000) %>% # meters
          filter(animal!="17005" & animal!="17006") # remove 2 short tracks

# Set Fastloc to LS with 50m error and Argos to KF
narRaw$x.err <- narRaw$y.err <- NA
floc_idx <- which(narRaw$loc_class=="G")
narRaw$smaj[floc_idx] <- narRaw$smin[floc_idx] <- narRaw$eor[floc_idx] <- NA
narRaw$x.err[floc_idx] <- narRaw$y.err[floc_idx] <- 50

narDat <- narFilt <- formatData(narRaw, id="ID", date="datetime_UTC", coord=c("X","Y"), lc = "loc_class")

covs <- list(bathy=scale(bathy * maskBuff))   # habitat covariates only; the barrier is given separately

# number of locations in land cells (ETOPO land mask: 8384, 40%)
leaksDat <- maskLeakage(narDat,mask, level=1.e-6, tolerance=0,coord=c("x","y"))

plotRaster(mask,extent = origextent)+geom_point(aes(x=x,y=y),data=narFilt,col="#E69F00")

# starting path: each track routed around land
narFilt <- routeTracks(narFilt,maskBuff)                     # ~14 min with the GSHHG mask (finer fjords), seconds with ETOPO
leaksRoute <- maskLeakage(narFilt,mask, level=1, tolerance=res(mask)[1]*2+1,coord=c("mu.x_pr","mu.y_pr"))

onset <- 5000

narPar <- list(beta = 0, sigma = 3000, gamma = 1,
               psi = 15, psi_maj = 0.6, b_maj = 0.4, b_min = 0.4,
               tau = c(1, 1), rho_o = 0,
               mu  = cbind(narFilt$mu.x_pr, narFilt$mu.y_pr))

narFit <- fitLangevin(narFilt, model = model, spatialCovs = covs, barrier = barrier, barrierOnset = onset,
                      obs_dist = "Gaussian", par = narPar, scaleFactor = scaleFactor,
                      control = list(trace = 1))

narFit

plot(narFit,spatialCovs=covs,data=narFilt,extent=origextent,normalize=TRUE,maskRast=maskBuff)
# number of estimated locations with no support less than 1 cell inland
narLeaks <- maskLeakage(narFit,mask,level=1,tolerance = res(mask)[1]+1.e-6)

narSim <- simLangevin(model=narFit,data=narFilt,spatialCovs=covs,conditional=FALSE,timeStep="5 mins")
plot(narSim,spatialCovs=covs,extent=origextent,maskRast=maskBuff)
simLeaks <- maskLeakage(narSim,mask,level=1,tolerance = res(mask)[1]+1.e-6)

# hierarchical analysis

hierPar <- list(psi = 15, psi_maj = 0.6, b_maj = 0.4, b_min = 0.4,
                tau = c(1, 1), rho_o = 0,
                mu  = cbind(narFilt$mu.x_pr, narFilt$mu.y_pr))

# weak priors on the GPS error parameters (working scale), the same for every animal:
# l_rho_o ~ N(0, 1.6) is close to uniform on rho_o in (-1, 1)
# l_tau ~ N(0, 2) allows tau within ~1/50-50
obsPrior <- data.frame(mean = c(0, 0), sd = c(2, 1.6), row.names = c("l_tau", "l_rho_o"))

fits <- list()
for(a in sort(unique(narFilt$animal))){
  message("Individual ",a)

  dat <- narFilt %>% filter(animal==a)

  par <- hierPar
  par$mu <- hierPar$mu[narFilt$animal==a,]

  fit <- fitLangevin(dat, model = model, spatialCovs = covs, barrier = barrier, barrierOnset = onset,
                           obs_dist = "Gaussian", par = par, prior = obsPrior, scaleFactor = scaleFactor)

  fitRes <- fixFolds(fit, dat, covs, maxRounds = 40, maxDropFrac = 0.02, ncores = 1, minSupport = 0.01, verbose = FALSE)

  fits[[a]] <- fitRes$fit

  print(fits[[a]])
  print(plot(fits[[a]],spatialCovs=covs,data=fitRes$data,normalize=TRUE,maskRast=mask,extent=origextent)+
          ggtitle(paste("Individual",a)))

}

narHier <- hierLangevin(fits, params = "movement")
narHier
summary(narHier)

popUD <- getUD(spatialCovs=covs,fit=narHier,nSims=1000,maskRast=mask,extent=origextent)

# individual-level (shrunk) estimates
narHier$estimates$random
