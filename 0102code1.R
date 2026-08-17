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
grid21_raw <- sf::st_read(dsn="data/Filosofi2021_carreaux_200m_gpkg/carreaux_200m_met.gpkg")
fua21_raw <- sf::st_read(dsn="data/metropole_2021/fua_FM_2021/FUA_FRANCEMETRO_2021.shp")

## 1.1 Add columns (Euclidean distance, road network distance) and delete columns----
grid21_cen <- sf::st_centroid(grid21_raw)
grid21_cen <- grid21_cen[,c("idcar_200m","lcog_geo","ind","men","ind_snv","geom" )]
colnames(grid21_cen) <- c("idcar_200m","lcog_geo","num_of_individuals","num_of_households","disposable_income_perCU","geom")
com_pop <- read_csv2(file="data/donnees_communes.csv")
com_pop <- com_pop[,c(7,8,11)] 
exp <- left_join(fua21_raw,com_pop,by=c("code"="COM")) ##join the fua shp with the commune population csv
citys <- exp[!is.na(exp$city),] ## select the city cores in the FUA 
order_citys <- citys[order(citys$fua,-citys$PTOT),] ## select the most populated communes in the city core (city core is comprised of one or more municipalities)
select_coms <- order_citys[!duplicated(order_citys$fua),]
fua21_cen <- sf::st_centroid(select_coms) 

# 2.0 Subset data----
## 2.1 subset by minimum household numbers----
grid21_min <- grid21_raw[grid21_raw$men>=11,]
## 2.2 select grids by distance to FUA center, 10km----
grids_10km <- sf::st_is_within_distance(x=grid21_min,y=fua21_cen,dist=10000)
keep_grids_10 <- lengths(grids_10km)>0
grids_10km_f <- grid21_min[keep_grids_10,]
percent10 <- nrow(grids_10km_f)/nrow(grid21_min) #0.21
## 2.3 select grids by distance to FUA center, 15km----
grids_15km <- sf::st_is_within_distance(x=grid21_min,y=fua21_cen,dist=15000)
keep_grids_15 <- lengths(grids_15km)>0
grids_15km_f <- grid21_min[keep_grids_15,]
percent15 <- nrow(grids_15km_f)/nrow(grid21_min) #0.30
## 2.4 select grids by distance to FUA center, 20km----
grids_20km <- sf::st_is_within_distance(x=grid21_min,y=fua21_cen,dist=20000)
keep_grids_20 <- lengths(grids_20km)>0
grids_20km_f <- grid21_min[keep_grids_20,]
percent20 <- nrow(grids_20km_f)/nrow(grid21_min) #0.39
## 2.5 select grids by distance to FUA center, 25km----
grids_25km <- sf::st_is_within_distance(x=grid21_min,y=fua21_cen,dist=25000)
keep_grids_25 <- lengths(grids_25km)>0
grids_25km_f <- grid21_min[keep_grids_25,]
percent25 <- nrow(grids_25km_f)/nrow(grid21_min) #0.48
## 2.6 select grids by distance to FUA center, 30km----
grids_30km <- sf::st_is_within_distance(x=grid21_min,y=fua21_cen,dist=30000)
keep_grids_30 <- lengths(grids_30km)>0
grids_30km_f <- grid21_min[keep_grids_30,]
percent30 <- nrow(grids_30km_f)/nrow(grid21_min) #0.55
## 2.7 select grids by distance to FUA center, 5km----
grids_5km <- sf::st_is_within_distance(x=grid21_min,y=fua21_cen,dist=5000)
keep_grids_5 <- lengths(grids_5km)>0
grids_5km_f <- grid21_min[keep_grids_5,]
percent5 <- nrow(grids_5km_f)/nrow(grid21_min) #0.1

# 3.0 Calculate distance----
## 3.1 Euclidean distance----
nearest_fuacen_5 <- sf::st_nearest_feature(x=grids_5km_f,fua21_cen)
dist5 <- sf::st_distance(x=sf::st_centroid(grids_5km_f),y=fua21_cen[nearest_fuacen_5,],by_element=TRUE)/1000
grids_5km_f$Euclidean_dist <- as.numeric(dist5)
grids_5km_f$closest_fua_id_eu <- fua21_cen$fua[nearest_fuacen_5]

nearest_fuacen_10 <- sf::st_nearest_feature(x=grids_10km_f,fua21_cen)
dist10 <- sf::st_distance(x=sf::st_centroid(grids_10km_f),y=fua21_cen[nearest_fuacen_10,],by_element=TRUE)/1000
grids_10km_f$Euclidean_dist <- as.numeric(dist10)
grids_10km_f$closest_fua_id <- fua21_cen$fua[nearest_fuacen_10]

nearest_fuacen_15 <- sf::st_nearest_feature(x=grids_15km_f,fua21_cen)
dist15 <- sf::st_distance(x=sf::st_centroid(grids_15km_f),y=fua21_cen[nearest_fuacen_15,],by_element=TRUE)/1000
grids_15km_f$Euclidean_dist <- as.numeric(dist15)
grids_15km_f$closest_fua_id <- fua21_cen$fua[nearest_fuacen_15]

## 3.2 Road network distance----
options(osrm.server="http://127.0.0.1:5000/")
options(osrm.profile="car")
grids_5km_f84 <- sf::st_transform(grids_5km_f,4326)
fua21_cen84 <- sf::st_transform(fua21_cen,4326)

### 3.2.1 road network distance (5km)----
nearest_fuacen_5_84 <- sf::st_nearest_feature(x=grids_5km_f84,fua21_cen84)
num_grids <- nrow(grids_5km_f84)
min_road_distance <- numeric(num_grids)
closest_fua_ids <- character(num_grids)
fua_ids <- fua21_cen84$fua
batch_size <- 100
for (i in seq(1, num_grids, by=batch_size)){
  end_row <- min(i+batch_size-1,num_grids)
  grid_batch <- grids_points[i:end_row,]
  dist_matrix <- osrmTable(src=grid_batch,
                           dst=fua21_cen84,
                           measure="distance")
  batch_mins <- apply(dist_matrix$distances, MARGIN = 1, FUN = min, na.rm = TRUE)
  batch_min_indices <- apply(dist_matrix$distances, MARGIN = 1, FUN = which.min)
  batch_fua_ids <- fua_ids[batch_min_indices]
  min_road_distance[i:end_row] <- batch_mins
  closest_fua_ids[i:end_row] <- batch_fua_ids
  cat("Processed up to row:", end_row, "of", num_grids, "\n")
}
grids_5km_f$rndist <- min_road_distance / 1000
grids_5km_f$closest_fua_id_rn <- closest_fua_ids

lm_5km <- lm(formula=rndist~Euclidean_dist,data=grids_5km_f)
grids_5km_f$rndist_residual <- residuals(lm_5km)
grids_5km_ff <- grids_5km_f[,c("idcar_200m" ,"lcog_geo", "ind","men" ,"ind_snv" , "geom","Euclidean_dist","closest_fua_id","rndist","closest_fua_id_eu","closest_fua_id_rn"
                               ,"rndist_residual" )]
sf::st_write(grids_5km_ff, "grids_5km_distances.gpkg", delete_dsn=TRUE)

### 3.2.1 road network distance (10km)----

# 4.0 Construct two different spatial weight matrices----
coords <- sf::st_coordinates(grid21_cen)
pop <- grid21_cen$num_of_individuals

dist_threshold_200 <- 200
frnn_result_200 <- dbscan::frNN(x=coords,eps=dist_threshold_200)
nb_fast_200 <- lapply(frnn_result_200$id, function(x) if(length(x)==0) 0L else as.integer(x))
class(nb_fast_200) <- "nb"
dists_fast_200 <- frnn_result_200$dist

Wy_200 <-list()
Wu_200 <- list()

for (i in seq_along(nb_fast_200)){
  neighbors <- nb_fast_200[[i]]
  if (neighbors[1]==0){
    Wy_200[[i]] <- numeric(0)
    Wu_200[[i]] <- numeric(0)
    next
  }
  pop_ij <- log(pop[i]+pop[neighbors])
  d_ij <- dists_fast_200[[i]]
  Wy_200[[i]] <- pop_ij/(d_ij^2)
  Wu_200[[i]] <- 1/d_ij
}
Wy_200_listw <- spdep::nb2listw(nb_fast_200,glist=Wy_200,style="W",zero.policy=TRUE)
Wu_200_listw <- spdep::nb2listw(nb_fast_200,glist=Wy_200,style="W",zero.policy=TRUE)

## 4.1 within 5km, 200m, 200m 
coords_5 <- sf::st_coordinates(sf::st_centroid(grids_5km_f))
pop_5 <- grids_5km_f$ind

dist_threshold_5_200 <- 200
frnn_result_5_200 <- dbscan::frNN(x=coords_5,eps=dist_threshold_5_200)
nb_fast_5_200 <- lapply(frnn_result_5_200$id, function(x) if(length(x)==0) 0L else as.integer(x))
class(nb_fast_5_200) <- "nb"
dists_fast_5_200 <- frnn_result_5_200$dist

Wy_5_200 <-list()
Wu_5_200 <- list()

for (i in seq_along(nb_fast_5_200)){
  neighbors <- nb_fast_5_200[[i]]
  if (neighbors[1]==0){
    Wy_5_200[[i]] <- numeric(0)
    Wu_5_200[[i]] <- numeric(0)
    next
  }
  sort_index <- order(neighbors)
  sorted_neighbors <- neighbors[sort_index]
  sorted_dists <- dists_fast_5_200[[i]][sort_index]
  nb_fast_5_200[[i]] <- as.integer(sorted_neighbors)
  pop_ij <- log(pop_5[i]+pop_5[sorted_neighbors])
  d_ij <- sorted_dists
  Wy_5_200[[i]] <- pop_ij/(d_ij^2)
  Wu_5_200[[i]] <- 1/d_ij
}
Wy_5_200_listw <- spdep::nb2listw(nb_fast_5_200,glist=Wy_5_200,style="W",zero.policy=TRUE)
Wu_5_200_listw <- spdep::nb2listw(nb_fast_5_200,glist=Wy_5_200,style="W",zero.policy=TRUE)

# 5.0 Construct the spatial econometric models with different parameters---
lm1 <- lm(formula=scale(ind_snv)~scale(Euclidean_dist)+scale(rndist_residual),data=grids_5km_ff)
summary(lm1)
## 5.1 Distance extent 5km, Wy 200m, Wu 200m
sac_formula <- scale(ind_snv)~scale(Euclidean_dist)+scale(rndist_residual)
sac_model_5200200 <- spatialreg::sacsarlm(
  formula=sac_formula,
  data=grids_5km_ff,
  listw=Wy_5_200_listw,
  listw2=Wu_5_200_listw,
  type="sac",
  zero.policy=TRUE,
  method="Chebyshev"
)
summary(sac_model_5200200)




























