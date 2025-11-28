############################################################
# Data prep & Site-Year Environmental DB
#  - Clustering point-to-area (P ↔ A) transitions at the same location
#  - Matching with meteorological observation stations
#  - Generating annual / monthly / seasonal / quarterly climate variables
#  - Extracting land-cover information
#  - Constructing a site × year environmental database
############################################################

############################################# 1. Library
library(terra)
library(dbscan)
library(geosphere)
library(reshape2)
library(usdm)
library(grf)
library(glmnet)
library(caret)
library(pROC)

############################################# 2. Same-site PA change analysis (P <-> A) – data prep
{
  ## 2.1 Load raster environment (for reference, not heavily used here)
  p.wd <- getwd()
  setwd("./Current_env/")
  env.map.names <- list.files()[grep(".tif", list.files())]
  Env.maps <- rast(env.map.names[-c(5, 6)])  # drop specific layers
  rm(env.map.names)
  setwd(p.wd)
  
  ## 2.2 Load original frog data
  setwd("./Survey data/")
  frog.DB <- read.csv("Observed frog.csv")
  setwd(p.wd)
  
  ## 2.3 Basic pre-processing
  frog.DB2 <- frog.DB[!frog.DB$x == "-", ]
  frog.DB3 <- frog.DB2[!is.na(frog.DB2$year), ]
  frog.DB3$x <- as.numeric(frog.DB3$x)
  frog.DB3$y <- as.numeric(frog.DB3$y)
  
  names(frog.DB3)[3] <- "Abund"
  
  frog.DB4 <- frog.DB3[!is.na(frog.DB3$Abund), ]
  frog.DB4 <- frog.DB4[frog.DB4$year >= 2000, ]
}

############################################# 3. Spatial clustering of survey points (2 km) – P <-> A
{
  fDB <- frog.DB4[c("x", "y", "year", "P.A")]
  fDB$x <- round(fDB$x, 3)
  fDB$y <- round(fDB$y, 3)
  fDBu <- unique(fDB)
  
  ## DBSCAN on geographic distances (2 km)
  dist_matrix <- distm(fDBu[c("x", "y")])
  dbc <- dbscan(as.dist(dist_matrix), eps = 2000, minPts = 1)
  fDBu$cluster <- dbc$cluster
}

############################################# 4. Temporal data transformation (P <-> A change) by cluster
{
  ## Only clusters with ≥2 records
  s.c2 <- names(table(fDBu$cluster))[table(fDBu$cluster) > 1]
  fDB2 <- fDBu[fDBu$cluster %in% s.c2, ]
  
  ## Cluster-wise PA summary by year
  fDB3 <- aggregate(P.A ~ cluster + year, fDB2, mean)
  fDB3$P.A[fDB3$P.A > 0] <- 1  # if any presence -> 1
  
  wdb <- dcast(fDB3, cluster ~ year,
               value.var     = "P.A",
               fun.aggregate = mean)
  wdb[is.na(wdb)] <- NA
}

## 4.1 Extract P <-> A change pairs
{

  DF.t.pa2 <- NULL
  for (nr in 1:nrow(wdb)) {
    twdb <- wdb[nr, ]
    ydb  <- twdb[-1]
    ydb2 <- as.data.frame(na.omit(t(ydb)))
    
    DF.t.pa <- NULL
    if (nrow(ydb2) >= 2) {
      for (comb in 1:(nrow(ydb2) - 1)) {
        y1 <- ydb2[comb, ]
        y2 <- ydb2[comb + 1, ]
        
        if (y1 - y2 != 0) {  # ignore 0→0, 1→1
          t.pa <- data.frame(
            from   = rownames(ydb2)[comb],
            to     = rownames(ydb2)[comb + 1],
            change = y2 - y1
          )
        } else {
          t.pa <- NULL
        }
        
        if (is.null(DF.t.pa)) {
          DF.t.pa <- t.pa
        } else if (!is.null(t.pa)) {
          DF.t.pa <- rbind(DF.t.pa, t.pa)
        }
      }
      
      if (!is.null(DF.t.pa)) {
        DF.t.pa$cluster <- twdb$cluster
      }
    }
    
    if (is.null(DF.t.pa2)) {
      DF.t.pa2 <- DF.t.pa
    } else if (!is.null(t.pa)) {
      DF.t.pa2 <- rbind(DF.t.pa2, DF.t.pa)
    }
  }
  write.csv(DF.t.pa2,
            file         = "3_4.PAchange_cluster.csv",
            fileEncoding = "EUC-KR",
            row.names    = FALSE)
}

############################################# 5. Survey sites – Weather station matching
## 5.1 Site information (same as above clusters)
{
  DBt <- fDBu
  DBu <- DF.t.pa2

  site.u <- rbind(
    DBt[DBt$cluster %in% DBu$cluster & DBt$year %in% DBu$from, ],
    DBt[DBt$cluster %in% DBu$cluster & DBt$year %in% DBu$to, ]
  )
  site.u <- unique(site.u)
  site.u$ID <- 1:nrow(site.u)
}
site.u

## 5.2 Matching to ASOS/AWS stations (≤15 km) from KMA
{
  DB.ASOS <- read.csv("Meta_ASOS.csv") # location data
  DB.AWS  <- read.csv("Meta_AWS")
  
  DB.ASOS <- DB.ASOS[DB.ASOS$종료일 == "", ] # 종료일 = End date
  DB.AWS  <- DB.AWS[DB.AWS$종료일 == "", ]
  
  DB.ASOS <- DB.ASOS[c("지점", "위도", "경도")] # 지점 = Site, 위도 = Latitude, 경도 = Longitude
  DB.AWS  <- DB.AWS[c("지점", "위도", "경도")]
  
  vASOS <- vect(DB.ASOS,
                geom      = c("경도", "위도"),
                crs       = "EPSG:4326",
                keepgeom  = FALSE)
  vAWS  <- vect(DB.AWS,
                geom      = c("경도", "위도"),
                crs       = "EPSG:4326",
                keepgeom  = FALSE)
  
  ## Distances (m)
  d.ASOS <- distm(site.u[c("x", "y")],
                  data.frame(geom(vASOS))[c("x", "y")])
  d.AWS  <- distm(site.u[c("x", "y")],
                  data.frame(geom(vAWS))[c("x", "y")])
  
  ## For each site, 10 nearest ASOS/AWS
  r.ASOS <- lapply(1:nrow(d.ASOS), function(i) {
    distances   <- d.ASOS[i, ]
    closest_idx <- order(distances)[1:10]
    data.frame(
      site = site.u$ID[i],
      code = vASOS$지점[closest_idx],
      dist = distances[closest_idx]
    )
  })
  
  r.AWS <- lapply(1:nrow(d.AWS), function(i) {
    distances   <- d.AWS[i, ]
    closest_idx <- order(distances)[1:10]
    data.frame(
      site = site.u$ID[i],
      code = vAWS$지점[closest_idx],
      dist = distances[closest_idx]
    )
  })
  
  DF.ASOS <- do.call(rbind, r.ASOS)
  DF.AWS  <- do.call(rbind, r.AWS)
  
  DF.ASOS$type <- "ASOS"
  DF.AWS$type  <- "AWS"
  
  DFm  <- rbind(DF.ASOS, DF.AWS)
  DFm2 <- DFm[DFm$dist < 15000, ]
}

############################################# 6. Site-level annual weather variables
## 6.1 Site info (same as above)
{
  DBt <- fDBu
  DBu <- DF.t.pa2
  
  site.u <- rbind(
    DBt[DBt$cluster %in% DBu$cluster & DBt$year %in% DBu$from, ],
    DBt[DBt$cluster %in% DBu$cluster & DBt$year %in% DBu$to, ]
  )
  site.u <- unique(site.u)
  site.u$ID <- 1:nrow(site.u)
}
site.u

## 6.2 Annual mean climate via inverse-distance weighting (IDW)
{  
  v.ASOS <- read.csv("ASOS_2011-2023.csv",  fileEncoding = "EUC-KR")
  v.AWS  <- read.csv("AWS_2011-2023.csv", fileEncoding = "EUC-KR")
  v.ASOS$type <- "ASOS"
  v.AWS$type  <- "AWS"
  
  ## Unifying precipitation-related column names
  names(v.ASOS)[12] <- "강수량합.mm." # = precipitation (mm)
  cvn <- intersect(names(v.ASOS), names(v.AWS))
  DB.mobs <- rbind(v.ASOS[cvn], v.AWS[cvn])
  
  ## Handle year = 2015.5 (use average of 2014–2016)
  sort(unique(site.u$year))
  site.u.1 <- site.u[site.u$year != 2015.5, ]
  site.u.2 <- site.u[site.u$year == 2015.5, ]
  
  site.u.2.2014       <- site.u.2
  site.u.2.2015       <- site.u.2
  site.u.2.2016       <- site.u.2
  site.u.2.2014$year  <- 2014
  site.u.2.2015$year  <- 2015
  site.u.2.2016$year  <- 2016
  site.DF <- rbind(site.u.1, site.u.2.2014, site.u.2.2015, site.u.2.2016)
  
  unique.cn <- sort(unique(DFm2$site))
  stopifnot(length(unique.cn) == length(site.u$ID))
  
  for (i in seq_along(unique.cn)) {
    t.c.info <- DFm2[DFm2$site == unique.cn[i], ]
    t.mobs   <- DB.mobs[paste0(DB.mobs$type, DB.mobs$지점) %in%
                          paste0(t.c.info$type, t.c.info$code), ]
    names(t.c.info)[2] <- "지점"
    
    t.y <- sort(unique(site.DF$year[site.DF$ID == unique.cn[i]]))
    
    for (j in seq_along(t.y)) {
      t.mobs2 <- t.mobs[t.mobs$일시 == t.y[j], ]
      t.mobs3 <- merge(t.mobs2, t.c.info)
      t.mobs4 <- t.mobs3[c(cvn[!cvn %in% c("지점", "지점명", "type")], "dist")]
      
      ## Inverse-distance weighted mean
      tt <- apply(
        t.mobs4, 2, FUN = function(x) {
          round( sum(x * t.mobs4$dist, na.rm = TRUE) / sum(t.mobs4$dist[!is.na(x)]), 3)
          }
        )
      
      f.DB <- cbind(
        data.frame(site.ID = unique.cn[i],
                   year    = t.y[j]),
        data.frame(t(tt))
      )
      if (j == 1) {
        f.DB2 <- f.DB
      } else {
        f.DB2 <- rbind(f.DB2, f.DB)
      }
    }
    
    if (i == 1) {
      DB.w.ym <- f.DB2
    } else {
      DB.w.ym <- rbind(DB.w.ym, f.DB2)
    }
  }
}

############################################# 7. Site-level monthly / seasonal / quarterly weather
## 7.1 Same site info
{
  DBt <- fDBu
  DBu <- DF.t.pa2
  
  site.u <- rbind(
    DBt[DBt$cluster %in% DBu$cluster & DBt$year %in% DBu$from, ],
    DBt[DBt$cluster %in% DBu$cluster & DBt$year %in% DBu$to, ]
  )
  site.u <- unique(site.u)
  site.u$ID <- 1:nrow(site.u)
}
site.u

## 7.2 Monthly, seasonal, quarterly aggregation + IDW to sites
{
  ## Monthly data (ASOS/AWS)
  v.ASOS <- read.csv("ASOS_2011-2023.csv",  fileEncoding = "EUC-KR")
  v.AWS  <- read.csv("AWS_2011-2023.csv", fileEncoding = "EUC-KR")
  v.ASOS$type <- "ASOS"
  v.AWS$type  <- "AWS"
  
  ## Unifying precipitation-related column names
  names(v.ASOS)[26] <- "월강수량합.mm." # = precipitation (mm)
  cvn <- intersect(names(v.ASOS), names(v.AWS))
  temp.m <- rbind(v.ASOS[cvn], v.AWS[cvn])
  
  temp.m$year  <- as.numeric(sapply(strsplit(temp.m$일시, "-"), `[`, 1))
  temp.m$month <- as.numeric(sapply(strsplit(temp.m$일시, "-"), `[`, 2))
  
  ## Seasonal and quarterly means
  uy <- sort(unique(temp.m$year))
  
  for (i in seq_along(uy)) {
    cat("Year:", uy[i], "\n")
    
    ## Seasons: winter(12,1,2), spring(3–5), summer(6–8), fall(9–11)
    w <- rbind(
      temp.m[temp.m$year == (uy[i] - 1) & temp.m$month == 12, ],
      temp.m[temp.m$year ==  uy[i]      & temp.m$month %in% c(1, 2), ]
    )
    w  <- w[!names(w) %in% c("일시")]
    w2 <- aggregate(. ~ type + 지점 + 지점명, w, mean) 
    w2$year   <- uy[i]
    w2$period <- "winter"
    
    s  <- temp.m[temp.m$year == uy[i] & temp.m$month %in% 3:5, ]
    s  <- s[!names(s) %in% c("일시")]
    s2 <- aggregate(. ~ type + 지점 + 지점명, s, mean)
    s2$year   <- uy[i]
    s2$period <- "spring"
    
    su  <- temp.m[temp.m$year == uy[i] & temp.m$month %in% 6:8, ]
    su  <- su[!names(su) %in% c("일시")]
    su2 <- aggregate(. ~ type + 지점 + 지점명, su, mean)
    su2$year   <- uy[i]
    su2$period <- "summer"
    
    f  <- temp.m[temp.m$year == uy[i] & temp.m$month %in% 9:11, ]
    f  <- f[!names(f) %in% c("일시")]
    f2 <- aggregate(. ~ type + 지점 + 지점명, f, mean)
    f2$year   <- uy[i]
    f2$period <- "fall"
    
    DB.season <- rbind(w2, s2, su2, f2)
    
    ## Quarters: Q1(1–3), Q2(4–6), Q3(7–9), Q4(10–12)
    q1   <- temp.m[temp.m$year == uy[i] & temp.m$month %in% 1:3, ]
    q1   <- q1[!names(q1) %in% c("일시")]
    q1.2 <- aggregate(. ~ type + 지점 + 지점명, q1, mean)
    q1.2$year   <- uy[i]
    q1.2$period <- "q1st"
    
    q2   <- temp.m[temp.m$year == uy[i] & temp.m$month %in% 4:6, ]
    q2   <- q2[!names(q2) %in% c("일시")]
    q2.2 <- aggregate(. ~ type + 지점 + 지점명, q2, mean)
    q2.2$year   <- uy[i]
    q2.2$period <- "q2nd"
    
    q3   <- temp.m[temp.m$year == uy[i] & temp.m$month %in% 7:9, ]
    q3   <- q3[!names(q3) %in% c("일시")]
    q3.2 <- aggregate(. ~ type + 지점 + 지점명, q3, mean)
    q3.2$year   <- uy[i]
    q3.2$period <- "q3rd"
    
    q4   <- temp.m[temp.m$year == uy[i] & temp.m$month %in% 10:12, ]
    q4   <- q4[!names(q4) %in% c("일시")]
    q4.2 <- aggregate(. ~ type + 지점 + 지점명, q4, mean)
    q4.2$year   <- uy[i]
    q4.2$period <- "q4th"
    
    DB.quarter <- rbind(q1.2, q2.2, q3.2, q4.2)
    
    DB.sq <- rbind(DB.season, DB.quarter)
    
    if (i == 1) {
      DB.sq2 <- DB.sq
    } else {
      DB.sq2 <- rbind(DB.sq2, DB.sq)
    }
  }
  
  ## Add monthly tags "m01"–"m12" and reshape
  temp.m$period <- paste0("m", sprintf("%02.f", temp.m$month))
  temp2 <- rbind(temp.m[names(DB.sq2)], DB.sq2)  # unify columns
  
  utype <- unique(temp2$period)
  for (j in seq_along(utype)) {
    cat("Aggregate:", utype[j], "\n")
    temp3 <- temp2[temp2$period == utype[j], ]
    
    colnames(temp3)[4:13] <- paste0(utype[j], ".", names(temp3[4:13]))
    temp3 <- temp3[!names(temp3) %in% c("month", "period")]
    temp3 <- temp3[-grep("나타난날", names(temp3))]
    
    if (j == 1) {
      temp4 <- temp3
    } else {
      temp4 <- merge(temp4, temp3,
                     by = c("type", "지점", "지점명", "year"))
    }
  }
  DB.mobs <- temp4
  
  ## IDW to survey sites (similar to annual step above)
  head(site.u)
  head(DB.mobs)
  head(DFm2)
  unique.cn <- sort(unique(DFm2$site))
  stopifnot(length(unique.cn) == length(site.u$ID))
  
  ## Handle year 2015.5 same as above
  sort(unique(site.u$year))
  site.u.1 <- site.u[site.u$year != 2015.5, ]
  site.u.2 <- site.u[site.u$year == 2015.5, ]
  
  site.u.2.2014       <- site.u.2
  site.u.2.2015       <- site.u.2
  site.u.2.2016       <- site.u.2
  site.u.2.2014$year  <- 2014
  site.u.2.2015$year  <- 2015
  site.u.2.2016$year  <- 2016
  site.DF <- rbind(site.u.1, site.u.2.2014, site.u.2.2015, site.u.2.2016)
  
  for (i in seq_along(unique.cn)) {
    t.c.info <- DFm2[DFm2$site == unique.cn[i], ]
    t.mobs   <- DB.mobs[paste0(DB.mobs$type, DB.mobs$지점) %in%
                          paste0(t.c.info$type, t.c.info$code), ]
    names(t.c.info)[2] <- "지점"
    
    t.y <- sort(unique(site.DF$year[site.DF$ID == unique.cn[i]]))
    for (j in seq_along(t.y)) {
      t.mobs2 <- t.mobs[t.mobs$year == t.y[j], ]
      t.mobs3 <- merge(t.mobs2, t.c.info)
      t.mobs4 <- t.mobs3[names(t.mobs3)[!names(t.mobs3) %in%
                                          c("지점", "지점명", "type")]]
      
      ## IDW
      tt <- apply(
        t.mobs4,
        2,
        FUN = function(x) {
          round(
            sum(x * t.mobs4$dist, na.rm = TRUE) /
              sum(t.mobs4$dist[!is.na(x)]),
            3
          )
        }
      )
      
      f.DB <- cbind(
        data.frame(site.ID = unique.cn[i],
                   year    = t.y[j]),
        data.frame(t(tt))
      )
      if (j == 1) {
        f.DB2 <- f.DB
      } else {
        f.DB2 <- rbind(f.DB2, f.DB)
      }
    }
    
    if (i == 1) {
      DB.w.ms <- f.DB2
    } else {
      DB.w.ms <- rbind(DB.w.ms, f.DB2)
    }
  }
}


#############################################  8. Site-level land-cover data

## 8.1 Site info again
{
  DBt <- fDBu
  DBu <- DF.t.pa2
  
  site.u <- rbind(
    DBt[DBt$cluster %in% DBu$cluster & DBt$year %in% DBu$from, ],
    DBt[DBt$cluster %in% DBu$cluster & DBt$year %in% DBu$to, ]
  )
  site.u <- unique(site.u)
  site.u$ID <- 1:nrow(site.u)
}
site.u

## 8.2 Land-cover rasters (2000s, 2010s, 2020s)
{
  p.wd <- getwd()
  setwd("./Land cover")
  land2000e <- rast("LC2000.tif")
  land2010e <- rast("LC2010.tif")
  land2020e <- rast("LC2020.tif")
  setwd(p.wd)
}

## 8.3 Extract land cover at each site (time-matched)
{
  sp.vect  <- vect(site.u,
                   geom     = c("x", "y"),
                   crs      = "epsg:4326",
                   keepgeom = FALSE)
  sp.vect2 <- project(sp.vect, "EPSG:5186")
  
  sp.vect2$lon <- site.u$x
  sp.vect2$lat <- site.u$y
  sp.vect2$x   <- data.frame(geom(sp.vect2))$x
  sp.vect2$y   <- data.frame(geom(sp.vect2))$y
  
  ## Sites before 2015 → land2000e, since 2015 → land2010e / land2020e
  sp.v.e2000 <- sp.vect2[sp.vect2$year < 2015, ]
  sp.v.e2010 <- sp.vect2[sp.vect2$year >= 2015, ]
  
  e2000.lc <- extract(land2000e, sp.v.e2000)
  e2010.lc <- extract(land2010e, sp.v.e2010)
  e2020.lc <- extract(land2020e, sp.v.e2010)
  
  DB.e2000 <- cbind(values(sp.v.e2000), e2000.lc[-1])
  
  ## For 2010 land cover, if NA in 2000e (coarser), use 2020s classification
  num.s <- e2010.lc$ID[!complete.cases(e2010.lc)]
  e2010.lc[e2010.lc$ID %in% num.s, ] <- e2020.lc[e2020.lc$ID %in% num.s, ]
  DB.e2010 <- cbind(values(sp.v.e2010), e2010.lc[-1])
  
  DB.land <- rbind(DB.e2000, DB.e2010)
}

#############################################  9. Merge site, climate, and land-cover variables
## 9.1 Site info
{
  DBt <- fDBu
  DBu <- DF.t.pa2
  
  site.u <- rbind(
    DBt[DBt$cluster %in% DBu$cluster & DBt$year %in% DBu$from, ],
    DBt[DBt$cluster %in% DBu$cluster & DBt$year %in% DBu$to, ]
  )
  site.u <- unique(site.u)
  site.u$ID <- 1:nrow(site.u)
}
site.u

## 9.2 Load environment data and merge

{
  DB.w.ym; DB.w.ms; DB.land
  
  DB.w.ym2 <- DB.w.ym[-grep("나타난날", names(DB.w.ym))]
  names(DB.w.ym2)[2] <- "year"
  names(DB.w.ym2)[3:ncol(DB.w.ym2)] <-
    paste0("ym.", names(DB.w.ym2)[3:ncol(DB.w.ym2)])
  
  DB.weather <- merge(DB.w.ym2, DB.w.ms)
  names(DB.land)[1] <- "year"
  
  ## Adjust 2015.5 (2014–2016 average)
  site.u.1 <- site.u[site.u$year != 2015.5, ]
  site.u.2 <- site.u[site.u$year == 2015.5, ]
  
  DBw.u1 <- DB.weather[paste0(DB.weather$site.ID, "_", DB.weather$year) %in%
                         paste0(site.u.1$ID, "_", site.u.1$year), ]
  DBtw <- rbind(
    DB.weather[paste0(DB.weather$site.ID, "_", DB.weather$year) %in%
                 paste0(site.u.2$ID, "_", 2014), ],
    DB.weather[paste0(DB.weather$site.ID, "_", DB.weather$year) %in%
                 paste0(site.u.2$ID, "_", 2015), ],
    DB.weather[paste0(DB.weather$site.ID, "_", DB.weather$year) %in%
                 paste0(site.u.2$ID, "_", 2016), ]
  )
  DBw.u2      <- aggregate(. ~ site.ID, DBtw, mean)
  DBw.u2$year <- 2015.5
  DB.weather2 <- rbind(DBw.u1, DBw.u2)
  
  ## Drop redundant columns (site/dist from IDW process)
  DB.weather3 <- DB.weather2[-c(10, 171:172)]
  names(DB.weather3)[1] <- "ID"
  
  ## DB.land: year, cluster, P.A, ID, lon, lat, x, y, land.vars..
  DB.env <- merge(DB.land[c(4, 1, 9:15)],   # ID, year, land.vars 
                  DB.weather3,
                  by   = c("ID", "year"),
                  all.x = TRUE)
  
  DB.total <- merge(site.u, DB.env,
                    by    = c("ID", "year"),
                    all.x = TRUE)
  
  write.csv(DB.total,
            file         = "3_9.PAchange-env.csv",
            fileEncoding = "EUC-KR",
            row.names    = FALSE)
}
