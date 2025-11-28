

############################################# 1. Environmental data loading
library(terra)

# Environmental variables (climate, topography, human influence, and detailed land-cover classification)
setwd("./folder.Env")
Env.maps <- rast(list.files(pattern="tif$"))

# Land-cover data
setwd("./folder.LC.1km")
land.e2000 <- rast("LC_2000.tif")
land.e2010 <- rast("LC_2010.tif")


############################################# 2. Loading species data and primary filtering
sp.info <- read.csv("Data.csv", fileEncoding="EUC-KR")[,-1]

# Use records collected after the year 2000 only
sp.info2 <- sp.info[sp.info$year >= 2000, ]
sp.info2$FID <- 1:nrow(sp.info2)

# Coordinate transformation (EPSG:5186)
sp.vect2 <- project(vect(sp.info2, geom=c("lon","lat"), crs="epsg:4326"), "EPSG:5186")
sp.vect2$x <- geom(sp.vect2)$x
sp.vect2$y <- geom(sp.vect2)$y

############################################# 3. Extraction of environmental variables
sp.e2000 <- sp.vect2[sp.vect2$year < 2015,]
sp.e2010 <- sp.vect2[sp.vect2$year >= 2015,]

env2000 <- extract(Env.maps, sp.e2000)
env2010 <- extract(Env.maps, sp.e2010)
lc2000 <- extract(land.e2000, sp.e2000)
lc2010 <- extract(land.e2010, sp.e2010)

# Replace NA values in 2010 land-cover data using detailed land-cover information
ID.na <- lc2010$ID[!complete.cases(lc2010)]
lc2010[lc2010$ID %in% ID.na, ] <- env2010[colnames(lc2010)][env2010$ID %in% ID.na, ]

# Final database integration and filtering based on L200 (retain records with L200 > 0)
# L200 = Agricultural land
DB.e2000 <- cbind(values(sp.e2000), env2000[1:13], lc2000[-1])
DB.e2010 <- cbind(values(sp.e2010), env2010[1:13], lc2010[-1])
Total.DB <- rbind(DB.e2000, DB.e2010)
Total.DB <- Total.DB[!is.na(Total.DB$L200) & Total.DB$L200 > 0, ]


############################################# 4. Spatial thinning for presence sites (2 km)
dist.threshold <- 2000 # 2 km
DB.sp <- Total.DB[complete.cases(Total.DB), ] 

temp.DB <- DB.sp[sample(nrow(DB.sp)), c("FID","x","y")]

row.num <- 1
while(row.num <= nrow(temp.DB)){
  d <- terra::distance(tt[row.num, 2:3], temp.DB[-row.num, 2:3], lonlat=FALSE)
  if(min(d) <= dist.threshold) temp.DB <- temp.DB[-row.num, ] else row.num <- row.num+1
}

Used.P <- DB.sp[DB.sp$FID %in% temp.DB$FID, ]


############################################# 5. Environmental filtering (Varela et al. 2014)
# The function used here was derived from and modified based on the BackgroundPoints function implemented in the megaSDM R package.
source("VarelaSample_function.R")
env.data <- Used.P[,8:ncol(Used.P)]
env.data <- env.data[, apply(env.data,2,var) != 0]

set.seed(910520)
env.filtered <- VarelaSample.modified(cbind(x=Used.P$FID, y=Used.P$FID, env.data), no_bins=25, PCA="Y", PCAxes="Y")


############################################# 6. Background points creation (buffer-based method)
library(megaSDM)

coords <- vect(Used.P, geom=c("x","y"), crs="epsg:5186")
dist.mat <- as.matrix(distance(coords))
mindist <- apply(dist.mat[dist.mat>0], 2, min)

# Background points using buffer
BufferWidth <- 2 * quantile(mindist, 0.95)
buf <- buffer(coords, BufferWidth)
buf <- aggregate(project(buf, crs(Env.maps)))

BackgroundPoints(spplist="frog", envdata=Env.maps,
                 output="1_5.BackgroundPoints_ngb2000",
                 spatial_weights=0.1, nbg=2000,
                 buffers=list(buf), method="Varela")


############################################# 7. PA distance filtering
bgs <- read.csv("./1_5.BackgroundPoints_ngb2000/frog_background.csv")

dist.PA <- distance(bgs[,c("x","y")], Used.P[,c("x","y")], lonlat=FALSE)
DB.A <- bgs[rowSums(dist.PA <= 5000) == 0, ]

dist.AA <- distance(DB.A[,c("x","y")], DB.A[,c("x","y")], lonlat=FALSE)
dist.AA[dist.AA==0] <- 10000
DB.A2 <- DB.A[rowSums(dist.AA <= 1000) == 0, ]


############################################# 8. Grid-based rarefying (final step)
library(dismo)

# Presence + Background
P <- Used.P; P$OC <- 1
A <- DB.A2;  A$OC <- 0

xy.resample.P <- gridSample(P[,c("x","y")], Env.maps[[1]], n=1)
xy.resample.A <- gridSample(A[,c("x","y")], Env.maps[[1]], n=1)

P.fin <- P[as.numeric(rownames(xy.resample.P)), ]
A.fin <- A[as.numeric(rownames(xy.resample.A)), ]
A.fin <- A.fin[sample(nrow(A.fin), size=1000), ]

Total.DB <- rbind(P.fin, A.fin)
