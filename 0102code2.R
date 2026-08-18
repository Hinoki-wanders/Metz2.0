install.packages("sf")
library(sf)
install.packages("dplyr")
library(dplyr)
library(readr)
install.packages("osrm")
library(osrm)
install.packages("spdep")
library(spdep)
install.packages("dbscan")
library(dbscan)
install.packages("spatialreg")
library("spatialreg")

# 0.0 Where to get data----
# a.200m grid data (2021): https://www.insee.fr/fr/statistiques/8735243
# b.FUA contour data (2021): https://www.insee.fr/fr/information/8391822
# c.commune population (2026): https://www.data.gouv.fr/datasets/population-municipale-des-communes-france-entiere
# d.database of cities and functional urban areas (FUA), how to define cities and FUA: https://www.insee.fr/fr/information/3642744
# e. open street map of France for road network distance: https://download.geofabrik.de/europe/france.html

# 1.0 Get data ready----
grids21 <- sf::st_read(dsn="data/Filosofi2021_carreaux_200m_gpkg/carreaux_200m_met.gpkg")[,c("ind","men","ind_snv","geom")]
colnames(grids21) <- c("num_of_individuals","num_of_households","disposable_income_perCU","geom")

fua21_raw <- sf::st_read(dsn="data/metropole_2021/fua_FM_2021/FUA_FRANCEMETRO_2021.shp")

commune_pop <- read_csv2(file="data/donnees_communes.csv")[,c("COM","Commune","PTOT")]
colnames(commune_pop) <- c("commune_code","commune_name","total_population")

exp <- left_join(fua21_raw,commune_pop,by=c("code"="commune_code"))
cities <- exp[!is.na(exp$city),] ##select the city core in the FUA
cities_order <- cities[order(cities$fua,-cities$total_population),] ##group everything by FUA, and sort cities in every FUA by its population
fua_center_commune <- cities_order[!duplicated(cities_order$fua),] ##keeps the very first occurance of each FUA

## 1.1 Subset the grid data----
grids_min <- grids21[grids21$num_of_households>=11,]

# 2.0 Calculate 2 distances----
## 2.1 Calculate the Euclidean distance to the nearest FUA center----
fua_cen <- sf::st_centroid(fua_center_commune[,c("code","libelle","city","fua","libcity","libfua","commune_name","total_population","geometry")])
calculate_euclidean_distance <- function(grids,fua_centers,fua_id_column){
  nearest_fuacen <- sf::st_nearest_feature(x=grids_min,y=fua_cen)
  euclidean_distances <- sf::st_distance(
    x=sf::st_centroid(grids_min),
    y=fua_cen[nearest_fuacen,],
    by_element = TRUE
  )
  euclidean_distances_km <- as.numeric(euclidean_distances)/1000
  grids_min$Euclidean_dist <- euclidean_distances_km
  grids_min$closest_fua <- fua_cen[[fua_id_column]][nearest_fuacen]
  # grids_filtered <- grids_min[grids_min$Euclidean_dist<=max_dist_km,]
  return(grids_min)
}

grids_min_dist <- calculate_euclidean_distance(
  grids=grids_min,
  fua_centers=fua_cen,
  fua_id_column = "fua" )

## 2.2 Calculate the road network distance to the nearest FUA center----
options(osrm.server="http://127.0.0.1:5000/")
options(osrm.profile="car")

grids_min84 <- sf::st_transform(x=grids_min,crs=4326)
fua_cen84 <- sf::st_transform(x=fua_cen,crs=4326)
grids_cen84 <- suppressWarnings(sf::st_centroid(grids_min84))

## Set up for batch processing
num_grids <- nrow(grids_cen84)
min_road_distance <- numeric(num_grids)
closest_fua_ids <- character(num_grids)
fua_ids <- fua_cen84$fua

batch_size <- 100
for (i in seq(1, num_grids, by=batch_size)){
  end_row <- min(i+batch_size-1,num_grids)
  grid_batch <- grids_cen84[i:end_row,]
  
  dist_matrix <- osrm::osrmTable(
    src=grid_batch,##src is the origin points, WGS84, an sf object of type point
    dst=fua_cen84,## dst is the destination, WGS84, an sf object of type point
    measure="distance" ## a character indicating what measures are calculated, distance in meters
  )
  
  batch_mins <- apply(X=dist_matrix$distances,
                      MARGIN=1,
                      FUN=min,
                      na.rm=TRUE)
  batch_min_indices <- apply(dist_matrix$distances,
                             MARGIN=1,
                             FUN=which.min)
  batch_fua_ids <- fua_ids[batch_min_indices]
  
  min_road_distance[i:end_row] <- batch_mins
  closest_fua_ids[i:end_row] <- batch_fua_ids
  
  cat("Processes up to row:",end_row,"of",num_grids,"\n")
}

grids_min_dist$Road_network_distance <- min_road_distance/1000
grids_min_dist$closest_fua_id_RN <- closest_fua_ids

## 2.3 Road network residuals----
lm_rndist <- lm(formula=Road_network_distance~Euclidean_dist,
                data=grids_min_dist)
grids_min_dist$rn_dist_residuals <- residuals(lm_rndist)
saveRDS(grids_min_dist,"grids_min_dist.rds")

#sf::st_write(grids_min_dist,"grids_min_dist.gpkg",delete_dsn=TRUE)

# 3.0 Build 2 spatial weight matrices----
## 3.1 Subset the grids_min_dist data by distance extent: 5, 10, 15, 20, 25, 30km----
distance_extent <- c(5,10,15,20,25,30)
for (i in distance_extent){
  grids_within_certain_dist <- subset(x=grids_min_dist,grids_min_dist$Euclidean_dist<=i)
  subset_name <- paste0("grids_within_",i,"_km")
  assign(subset_name,grids_within_certain_dist)
  file_name <- paste0(subset_name,".gpkg")
  sf::st_write(grids_within_certain_dist,file_name, delete_dsn=TRUE, quiet=TRUE)
  cat("Successfully subsetted and saved data for",i,"km extent (", nrow(grids_within_certain_dist),"rows)\n")
}

## 3.2 Spatial weight matrices with different distance bands----
dist_thresholds <- c(0.2,0.4,0.6,0.8,1)
for (i in dist_thresholds){
  cat("Building spatial weight matrices for:",i,"km...\n")
  spatial_weight_matrices <- build_spatial_weight_matrices(
    coords=coords,
    pop=pop,
    dist_threshold=i
  )
  list_name <- paste0("band ",i,"km")
}

build_spatial_weight_matrices <- function(coords,pop,dist_threshold){
  frnn_result <- dbscan::frNN(x=coords, eps=dist_threshold)
  nb_fast <- lapply(frnn_result$id,function(x) if (length(x)==0) 0L else as.integer(x))
  class(nb_fast) <- "nb"
  dists_fast <- frnn_result$dist
  
  Wy <- list()
  Wu <- list()
  
  for (i in seq_along(nb_fast)){
    neighbors <- nb_fast[[i]]
    if (neighbors [1]==0){
      Wy[[i]] <- numeric(0)
      Wu[[i]] <- numeric(0)
      next
    }
    pop_ij <- log(pop[i]+pop[neighbors])
    d_ij <- dists_fast[[i]]
    Wy[[i]] <- pop_ij/(d_ij^2)
    Wu[[i]] <- 1/d_ij
  }
  Wy_listw <- spdep::nb2listw(nb_fast,glist=Wy, style="W",zero.policy=TRUE)
  Wu_listw <- spdep::nb2listw(nb_fast,glist=Wu,style="W",zero.policy=TRUE)
  
  return(list(Wy=Wy_listw,Wu=Wu_listw))
}

listw_5_0.2 <- build_spatial_weight_matrices(
  coords=sf::st_coordinates(sf::st_centroid(grids_within_5_km)),
  pop=grids_within_5_km$num_of_individuals,
  dist_threshold=0.2
)
Wy_listw_5_0.2 <- listw_5_0.2$Wy
Wu_listw_5_0.2 <- listw_5_0.2$Wu


































