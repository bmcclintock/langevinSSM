#remotes::install_github('bmcclintock/langevinSSM@main')
library(langevinSSM)
library(ggplot2)
library(marmap)
library(terra)
library(sp)
library(sf)

# Movebank: https://doi.org/10.5441/001/1.tj291471

url <- "https://datarepository.movebank.org/bitstreams/1702a0d4-382d-4207-86f3-5c4af64ba248/download"

download.file(url, destfile = "applications/spermWhale/spermWhale.csv", mode = "wb")

keep_cols <- c("individual.local.identifier",
               "location.long",
               "location.lat",
               "timestamp",
               "argos.error.radius")
new_names <- c("id", "lon", "lat", "date", "error")

# Base R
raw <- read.csv("applications/spermWhale/spermWhale.csv")
data <- subset(raw, manually.marked.outlier != "true", select = keep_cols) |>
    setNames(new_names)
data$date <- as.POSIXct(data$date, tz = "EST")

# Order and remove duplicates
data <- data[with(data, order(id, date)),]
rm <- which(diff(data$date) == 0)
data <- data[-rm,]

# Individuals that seem to follow bathymetry
data <- subset(data, id %in% unique(id)[c(1, 2, 3, 10, 12, 14, 15)])

# Project to UTM zone 15
llcoord <- st_as_sf(data, coords = c("lon", "lat"),
                    crs = CRS("+proj=longlat"))
utmcoord <- st_transform(llcoord, crs = CRS("+proj=utm +zone=15"))
data[, c("x", "y")] <- st_coordinates(utmcoord)

ggplot(data, aes(x, y)) +
    geom_point() +
    geom_path() +
    facet_wrap("id") +
    coord_equal()

# Get bathymetry
b <- getNOAA.bathy(lon1 = min(data$lon) - 5,
                   lon2 = max(data$lon) + 5,
                   lat1 = min(data$lat) - 5,
                   lat2 = max(data$lat) + 5,
                   resolution = 1)
bf <- fortify.bathy(b)
bathy_ll <- rast(bf, crs = "EPSG:4326")
slope_ll <- terrain(bathy_ll, v = "slope")

ext_utm15 <- ext(min(data$x) - 3e5, max(data$x) + 3e5,
                 min(data$y) - 3e5, max(data$y) + 3e5)
bathy <- crop(project(bathy_ll, "+proj=utm +zone=15"), ext_utm15)/1000
slope <- crop(project(slope_ll, "+proj=utm +zone=15"), ext_utm15)

# Add measurement error
data$x.err <- data$error
data$y.err <- data$error

#######################
## Langevin analysis ##
#######################
cov_list <- list(bathy = bathy,
                 slope = slope)

cov_list_s <- smoothCovs(cov_list, sd = res(bathy)[1])

data_prep <- formatData(data)

# Gaussian error
mod <- fitLangevin(model = "underdamped",
                   data = data_prep,
                   formula = ~ bathy + bathy^2 + slope,
                   spatialCovs = cov_list_s,
                   par = list(tau = c(1,1)),
                   map = list(tau=factor(c(1,1))),
                   scaleFactor = 1000,
                   foldGuard = TRUE,
                   check = TRUE)

modRes <- fixFolds(mod, data = data_prep,
                   spatialCovs = cov_list_s)
modRes$fit
modRes$dropped

# t error
mod_t <- fitLangevin(model = "underdamped",
                   data = data_prep,
                   formula = ~ bathy + bathy^2 + slope,
                   obs_dist = "t",
                   spatialCovs = cov_list_s,
                   par = list(tau = c(1,1), df = 5),
                   map = list(tau=factor(c(1,1))),
                   scaleFactor = 1000,
                   foldGuard = TRUE,
                   check = TRUE)

summary(mod_t)

plot(mod_t, data = data_prep, spatialCovs = cov_list_s, log = FALSE)

rs <- relativeSelection(mod_t,spatialCovs=cov_list_s,cov="bathy",orig_spatialCovs = cov_list)
head(rs)
