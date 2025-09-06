#@author gzemlevskiy17

library(neonUtilities)
library(geoNEON)
library(sf)
library(tidyverse)
library(gdata)
library(sp)
library(ggplot2)

site <- 'MLBS'
year <- 2018

# setwd("~/Programs/Duke/Data+_2025/scaling") #Local
setwd("/hpc/group/dataplus/2025-Forest/data") #DCC

# The 2 lines below need to be run only once for a site & year. It gets annoying to wait for and answer the y/n prompt in the console every time.

# Downloads zipped tabular files from NEON Vegetation Structure Data
zipsByProduct(dpID="DP1.10098.001", site=site, startdate='2018-01', enddate='2018-12', package="basic", check.size=F, savepath="raw/NEON_original")
#Unzips and organizes them
stackByTable(filepath="raw/NEON_original/filesToStack10098/", savepath = "raw/NEON_original", saveUnzippedFiles=F)

### Load data
maptag <- read.csv("raw/NEON_original/stackedFiles/vst_mappingandtagging.csv") ### location and plant ID
indiv <- read.csv("raw/NEON_original/stackedFiles/vst_apparentindividual.csv") 

maptag <- maptag %>% mutate(year=sapply(strsplit(as.character(maptag$date), "-"),"[",1))
maptag <- maptag %>%  mutate(plotyear=paste(maptag$plotID, maptag$year, sep="_"))


### Optional: Select desired site(s) and year(s). DOES NOT WORK.
# patt <- "MLBS*2018"
# look <- maptag[grepl(patt, maptag$plotyear), ]

### OR: Run everything (can take a while depending on the no of site/years)
look <- maptag

# Possible TODO: pre-calculate this for all sites and save in a table
# Calculate Tree Coordinates - takes some time
tree_coords <- getLocTOS(look, "vst_mappingandtagging")

### Get UTM Zone
utm_zone <- dplyr::first(tree_coords$utmZone)
zone_num <- substring(utm_zone, 1, 2)
#Hemishere HARDCODED to north because all NEON sites are in the northern hemisphere.
zone_str <- paste0("epsg:326", zone_num)
site_crs <<- st_crs(zone_str)
#print(site_crs)

### Merge with growth measurements
tree_coords_combi <- tree_coords %>%
  left_join(indiv[,c(9,12:27)],by = "individualID")%>%
  mutate_if(is.factor, as.character)


### Replace missing crown90Diameter with maxDiameter
tree_coords_combi[which(is.na(tree_coords_combi$ninetyCrownDiameter)),]$ninetyCrownDiameter <- tree_coords_combi[which(is.na(tree_coords_combi$ninetyCrownDiameter)),]$maxCrownDiameter

tree_coords_combi <- tree_coords_combi %>% mutate(individualID = paste(tree_coords_combi$taxonID,
                                                                       sapply(strsplit(as.character(tree_coords_combi$individualID), "\\.",),"[",5), sep = "_"))

### Reduce input (for easier overview later)
# Keeping lat/lon in case they are needed later
tree_combi2 <- tree_coords_combi %>% 
  dplyr::select("individualID", "plotID", "taxonID", "height", "adjNorthing", "adjEasting", "adjDecimalLongitude","adjDecimalLatitude", "maxCrownDiameter", "ninetyCrownDiameter", "individualID", "growthForm", "plantStatus", "scientificName")

tree_combi2 <- tree_combi2[which(tree_combi2$plantStatus == "Live"),]
tree_combi2 <- tree_combi2[which(tree_combi2$growthForm == "single bole tree" | tree_combi2$growthForm == "multi bole tree" | tree_combi2$growthForm == "small tree" | tree_combi2$growthForm == "single shrub" | tree_combi2$growthForm == "small shrub"),]



plotsize <- read.csv("raw/NEON_original/stackedFiles/vst_perplotperyear.csv")
plotsize$year <- sapply(strsplit(as.character(plotsize$date), "-"),"[",1)
plotsize$plotyear <- paste(plotsize$plotID, plotsize$year, sep="_")

centroids <- plotsize %>% dplyr::select(c("plotID", "northing", "easting", "totalSampledAreaTrees", "totalSampledAreaShrubSapling")) %>% unique() %>% mutate_if(is.factor, as.character)

### Optional: Select site and year if needed. DOES NOT WORK in accordance with the year/site selection code above.
# centroids_sel <- centroids[grepl(patt, centroids$plotyear),]
### OR: run all
centroids_sel <- centroids

### Spatial polygons for sites
radius <- sqrt(centroids_sel$totalSampledAreaTrees)/2 # radius (m) for plots
yPlus <- centroids_sel$northing+radius
xPlus <- centroids_sel$easting+radius
yMinus <- centroids_sel$northing-radius
xMinus <- centroids_sel$easting-radius

# Calculate polygon coordinates for each plot centroid. 
square=cbind(xMinus,yPlus,  # NW corner
             xPlus, yPlus,  # NE corner
             xPlus,yMinus,  # SE corner
             xMinus,yMinus, # SW corner
             xMinus,yPlus)  # NW corner again - close polygon
# Extract the plot ID information
ID <- sort(as.character(centroids_sel$plotID))

polys <- SpatialPolygons(mapply(function(poly, id){
  xy <- matrix(poly, ncol=2, byrow=TRUE)
  Polygons(list(Polygon(xy)), ID=id)
}, 
split(square, row(square)), ID))
polydf <- SpatialPolygonsDataFrame(Sr = polys, data = centroids_sel,match.ID = F)


# Change this to get different plots in a site!
#k=7

### Record matching files and their bounds (optional)
# Creating one csv and appending to it - easier on memory. 
# TODO: implement
csv_name <- "processed/plots.csv"
# write.table(
#   data.frame(ID=numeric(), xmin=numeric(), ymin=numeric(), xmax=numeric(), ymax=numeric()),
#   file=csv_name,
#   sep=",",
#   row.names=F,
#   col.names=T
# )

plots <- data.frame(ID=numeric(), xmin=numeric(), ymin=numeric(), xmax=numeric(), ymax=numeric(), RGB_path=character(), LAZ_path=character(), HSI_path=character())

# Record all unique species and export 
# TODO: optimize
taxons <- c()


# k=2

# Big Loop!
for(k in 1:length(ID)){
  #TODO: once scaled, update this line.
  keep(tree_combi2, ID, k, polydf, plots, csv_name, site_crs, site, year, taxons, sure=T)
  
  # errfile <- file(paste0("./error_file_crowns_per_plot_",ID[k], ".txt")) 
  ### above useful for loop
  # tryCatch({
  seli <- tree_combi2[tree_combi2$plotID==ID[k]&!(is.na(tree_combi2$adjDecimalLatitude)),]
  seli <- seli[order(seli$height,decreasing = F),] ### order sel by height
  seli <- seli[!(is.na(seli$maxCrownDiameter)),]
  seli <- seli[!(is.na(seli$height)),]
    
  if(!(anyDuplicated(seli[,c("adjNorthing","adjEasting")])==0)){
    seli <- seli[-which(duplicated(seli[,c("adjNorthing","adjEasting")])),]
  }
  
  # Create buffers.
  sel <- seli
  sel$individualID <- as.character(sel$individualID)
  sel <- sel[order(sel$height,decreasing = T),]
  
  if(!(anyDuplicated(sel$individualID)==0)){
    sel <- sel[-which(duplicated(sel$individualID)),] 
  }
  
  sel <- st_as_sf(sel, coords = c("adjEasting","adjNorthing"))
  
  elli_a <- ((sel$maxCrownDiameter)/2)*((sel$ninetyCrownDiameter)/2)*pi
  elli_r <- sqrt(elli_a/pi)
  
  buff <- st_buffer(sel, dist = elli_r, nQuadSegs=100)
  
  print(k)
  print(ID[k])
  
  if (dim(buff)[1] == 0) {
    next
  }
  
  buff <- as(buff, "Spatial")
  
  
  buff <- st_as_sf(buff)
  remx <- st_contains_properly(buff, buff) # convert to sf
  remx[sapply(remx, is.null)] <- NULL 
  buff <- as(buff, "Spatial")
  
  ### check for crowns fully contained within other crowns
  if(is_empty(remx)==F){
    try(for(i in 1:20){ ### run this a couple of times
      remx <- st_contains_properly(buff, buff)
      remx[sapply(remx, is.null)] <- NULL 
      
      if(is_empty(remx)==F){
        rem_dat <- as.data.frame(unlist(remx))
        rem_dat$big <- row.names(rem_dat)
        names(rem_dat)[1] <- "small_ID"
        ssx <- substr(sapply(strsplit(rem_dat$big, "_"),"[",2),1,5)
        rem_dat$big <- paste(sapply(strsplit(rem_dat$big, "_"),"[",1), ssx, sep="_")
        
        for(i in 1:nrow(rem_dat)){
          rem_dat$small[i] <-  buff$individualID[rem_dat$small_ID[i]]
          rem_dat$height_small[i] <-buff$height[rem_dat$small_ID[i]]
          rem_dat$height_big[i] <- buff$height[which(buff$individualID==rem_dat$big[i])]
        }
        
        rem_dat <- rem_dat[,c(2,5,3,4,1)] 
        ### remove trees with smaller diameter that are less tall
        rem <- rem_dat[rem_dat$height_big>rem_dat$height_small,] 
        
        #### remove smaller plots
        buff <- subset(buff, !(buff$individualID %in% rem$small))
      }
    }, silent = T)
  }
  
  buffi <- buff
  buffi_sf <- st_as_sf(buffi)
  
  combi <- buffi_sf %>% st_set_precision(1000) %>% st_intersection 
  
  ### add origins for all tree segements
  unis <- buffi_sf %>% mutate(n.overlaps=1, origins=1:nrow(buffi_sf))  
  uu <- unis[!(unis$origins %in% combi$origins),]
  
  if(nrow(uu)>0){
    combi <- rbind(combi,uu)
  }
  
  ### Calculate area
  combi$area <- st_area(combi)
  if(nrow(uu)>0){
    combi[combi$origins %in% uu$origins,]$area <- 0
  }
  
  ### Add info about height as classes for tree selection
  combi2 <- as.data.frame(combi)
  combi2$group <- seq(1:nrow(combi2))
  
  for (i in 1: nrow(combi2)){
    combi2$groupx[i] <- paste(combi2[i,]$origins[[1]], collapse = "|")
  }
  
  combi2$heightmax <- numeric(nrow(combi2))
  for (i in 1:nrow(combi2)){
    if(combi2[i,]$n.overlaps==1){
      combi2[i,]$heightmax <- combi2[i,]$height
    } else{
      aa <- buffi[unlist(combi2[i,]$origins),]@data   
      # pp <- paste(paste0("^",unlist(strsplit(combi2[i,]$groupx,"\\|"))), collapse="|")
      #   selx <- combi2[grepl(pp, combi2$groupx) & combi$n.overlaps==1,] 
      combi2[i,]$heightmax <- max(aa$height, na.rm=T)
    }
  }
  
  combi2$indsel <- character(nrow(combi))
  combi2$IND <- character(nrow(combi))
  
  for(i in 1:nrow(combi2)){
    aa <- buffi[unlist(combi2[i,]$origins),]@data #### plotnames
    combi2[i,]$indsel <- paste(aa$individualID,collapse = ",")
    if(combi2[i,]$n.overlaps>1){
      pp <- paste(paste0("^",unlist(strsplit(combi2[i,]$groupx,"\\|")),"$"), collapse="|")
      patt <- paste(aa$individualID,collapse = "|")
      
      nnh <- combi2[grepl(pp, combi2$groupx),] ### for regular overlaps
      groupi <- nnh[nnh$heightmax==max(nnh$heightmax),"group"]
      
      # ppp <- gsub("\\^", "", pp) ### for overlaps within crowns
      # ppp <- gsub("\\$", "", ppp)
      # ppp <- paste0("^", ppp, "$")
      # nnh2 <- combi2[grepl(ppp, combi2$groupx),]
      # nnh <- bind_rows(nnh2,nnh)
      # groupi <- nnh[nnh$heightmax==max(nnh$heightmax),"group"]
      # aa$heightmax <- max(aa$height)  ### add if clause for crown contained in crowns
      
      if(length(groupi)>1){
        combi2$IND[i] <- patt
      }else{
        combi2[i,]$group <- groupi
        
        indi <- nnh[nnh$heightmax==max(nnh$heightmax),grep(pattern = "individualID",colnames(combi2))]
        combi2$IND[i] <- indi[!(is.na(indi))]
        
        # 
        # indi <- aa[aa$height==max(aa$height),grep(pattern = "individualID",colnames(combi2))]
        # combi2$IND[i] <- indi[!(is.na(indi))] 
        
      }
    }else{
      indi <-  as.character(combi2[i,grep(pattern = "individualID",colnames(combi2))])
      combi2$IND[i] <- indi[!(is.na(indi))]
    }
  }
  
  ### And another round for crowns contained in crowns  
  outx <- combi2
  bo <- st_as_sf(polydf[polydf$plotID==ID[k],])
  
  outxx <- st_as_sf(outx)
  
  # plot(outxx$geometry)
  st_agr(outxx) <- "constant"
  st_agr(bo)  <- "constant"
  
  outxxx <- st_intersection(outxx,bo)
  # plot(outxxx$geometry, col=rainbow(n=length(outx),alpha=0.5))
  # polygonsLabel(buffi, buffi$individualID,method = "centroid", cex=0.5,doPlot = T)
  
  outxxx$area <- st_area(outxxx)
  
  if(nrow(uu)>0){
    outxxx[outxxx$origins %in% uu$origins,]$area <- 0
  }
  
  
  ### Add single tree info for trees containing trees
  combi2 <- outxxx 
  
  #### same height
  if(exists("rem_dat")){
    sam <- rem_dat[rem_dat$height_big-rem_dat$height_small==0,]
    ss <- c(paste(sam$big, sam$small, sep=","),paste(sam$small, sam$big, sep=","))
    
    combi2[combi2$indsel %in% ss,]$IND <- gsub(",","\\|",combi2[combi2$indsel %in% ss,]$indsel)
    
    ### smaller tree is taller
    tall <- rem_dat[rem_dat$height_big-rem_dat$height_small<0,]
    tt <- c(paste(tall$big, tall$small, sep=","),paste(tall$small, tall$big, sep=","))
    
    xx <- combi2[combi2$indsel %in% tt,]
    
    for(i in 1:nrow(xx)){
      ll <- unlist(strsplit(xx$indsel[i],","))
      xx$IND[i] <- tall[tall$small%in%ll,]$small
    }
    
    # if(length(tt)>0 & any(combi2$indsel %in% tt)){
    #   combi2 <- combi2[-(which(combi2$indsel %in% tt)),]  
    #   combi2 <- rbind(combi2,xx) 
    # }
    if(length(tt)>0 & any(combi2$indsel %in% tt)){
      if(any(combi2$indsel %in%tt)){
        combi2 <- combi2[-(which(combi2$indsel %in% tt)),]
      }
    }
    
    if(nrow(xx)>0){
      for(u in 1:nrow(xx)){
        if(!(xx$IND[u] %in% combi2$IND))
          combi2 <- rbind(combi2,xx)
      }
    }
  }
  
  combi2 <- as.data.frame(as_tibble(combi2))
  out <- combi2 %>% group_by(IND)%>% summarize(area_total=sum(area))
  combi2$origins <- as.character(combi2$origins)
  # combi2 <- subset(combi2 , select=-c(geometry))
  
  
  ### Overlaps with same with same height
  cc <- out[grepl("\\|", out$IND),]$IND 
  
  if(length(cc)>0){
    for (i in 1:length(cc)){ 
      namx <- unlist(strsplit(cc[i],"\\|"))
      # safe <- selx
      selx <- bind_rows(combi2[combi2$IND ==cc[i],],combi2[combi2$IND %in% namx,]) ### plots to work with
      # selx <- as_tibble(selx)
      oo <- selx[grepl("\\|", selx$IND),] ### split plots
      keep <- selx[!(grepl("\\|", selx$IND)),] ### decided plots to keep 
      
      ### three or more overlaps with same height: remove id's of trees that are not at max height from split
      nammax <- unique(selx[(selx$height %in% max(selx$height,na.rm=T)) &selx$n.overlaps==1,"IND"])
      
      #### modify output
      area_part <- sum(oo[,"area"]/length(nammax))
      
      for (j in 1:length(nammax)){
        out[out$IND==nammax[j],"area_total"] <- out[out$IND==nammax[j],"area_total"]+ area_part
      }
    }
  }
  
  # EXPORTING/DOWNLOADING
  
  out_fin <- out[!(grepl("\\|", out$IND)),]
  out_fin <- rename(out_fin, individualID = IND)
  
  #Drop trees with area < 0.5. TODO: figure out exact value for this.
  out_fin <- out_fin[which(out_fin$area_total >= 0.5),]
  
  
  # Add in extra info
  # Keeping lat/lon in case they are needed later
  to_add <- tree_combi2 %>% dplyr::select(c("individualID", "taxonID", "adjDecimalLongitude", "adjDecimalLatitude", "adjEasting", "adjNorthing", "height", "growthForm", "plantStatus", "scientificName")) %>% unique()
  
  output_csv <- left_join(out_fin, to_add, by = "individualID")
  
  # Only include crown geometries, not overlaps, etc.
  add_geom <- combi2 %>% dplyr::select(c("individualID","n.overlaps","geometry"))
  
  output_shp <- left_join(output_csv, add_geom, by = "individualID")
  
  output_shp <- output_shp[output_shp$n.overlaps %in% "1",]
  output_shp <- subset(output_shp, select=-c(n.overlaps))
  output_shp$radius <- sqrt(output_shp$area_total/pi)
  
  
  geoms <- st_geometry(output_shp$geometry)
  centroids <- st_centroid(geoms)
  output_shp$centroids <- st_centroid(output_shp$geometry)
  #output_shp$coords <- st_coordinates(st_centroid(output_shp$geometry))
  
  
  #output_csv$centroids <- st_coordinates(st_centroid(output_shp$geometry))
  
  # csv_name <- paste0(ID[k], '.csv', sep='')
  # write.csv(output_csv, "csv_name", row.names=F)
  
  to_plot <- output_shp %>% dplyr::select(c("adjEasting", "adjNorthing", "taxonID", "growthForm", "individualID", "scientificName"))
  
  #Plot final data
  ggplot() +
    geom_sf(data=geoms, fill=NA, color='blue') +
    geom_point(data=to_plot, mapping=aes(adjEasting, adjNorthing)) +
    geom_text(data=to_plot, mapping=aes(label=taxonID, x=adjEasting, y=adjNorthing), nudge_y=1, nudge_x=0.5, cex=4) +
    labs(x="Easting (m)", y="Northing (m)", ) +
    annotate("text", x = Inf, y = Inf,
             label = paste(to_plot$taxonID %>% unique(), "=", to_plot$scientificName %>% unique(), collapse = "\n"),
             hjust = 1.1, vjust = 1.1, size = 3)

  
  # Download RGB, LiDAR, Hyperspectral
  #TODO: optimize
  
  # Get bounds of data - highest, lowest, leftmost, rightmost locations of points. 
  # Needs to be buffered so the trees at the edges are completely included.
  bbox <- st_bbox(geoms)
  easting <- c(bbox[1], bbox[3])
  northing <- c(bbox[2], bbox[4])
  buffer <- 5
  
   ### RGB
   byTileAOP(dpID='DP3.30010.001', site=site, year=year, check.size=F, easting=easting, northing=northing, buffer=buffer, savepath='raw/NEON_original')
   
   paths <- list.files(path="raw/NEON_original/DP3.30010.001", pattern=".tif", recursive=T, full.names=T)
   splits <- strsplit(paths, "/")[[1]]
   names <- splits[length(splits)]
   new_rgb_path <- paste0('raw/RGB/', names, sep="")
   
   # If plot is across multiple files, remove. TODO: implement cross-boundary plots.
   if (length(paths) > 1) {
     file.remove(paths)
     next
   }
   
   if (names %in% list.files(path='raw/RGB', full.names=F)) {
     file.remove(paths)
   } else {
     file.rename(from=paths, to=new_rgb_path)
   }
   
   #Write to SHP
   shp_out <- 'interim/SHP/'
   shp_name <- paste0(shp_out, ID[k], '.shp', sep='')
   staged_shp <- st_as_sf(output_shp, crs=site_crs, geometry=centroids)
   st_write(staged_shp, shp_name)
   
   #Add taxons:
   taxons <- unique(c(taxons, output_shp$taxonID))
   
   
   ### LiDAR
   byTileAOP(dpID='DP1.30003.001', site=site, year=year, check.size=F, easting=easting, northing=northing, buffer=buffer, savepath='raw/NEON_original')
   
   paths <- list.files(path="raw/NEON_original/DP1.30003.001", pattern=".laz", recursive=T, full.names=T)
   splits <- strsplit(paths, "/")[[1]]
   names <- splits[length(splits)]
   new_laz_path <- paste0('raw/LAZ/', names, sep="")
   
   if (names %in% list.files(path='raw/LAZ', full.names=F)) {
     file.remove(paths)
   } else {
     file.rename(from=paths, to=new_laz_path)
   }
   
   ### Hyperspectral
   byTileAOP(dpID='DP3.30006.001', site=site, year=year, check.size=F, easting=easting, northing=northing, buffer=buffer, savepath='raw/NEON_original')
   
   #TODO: set filetype
   paths <- list.files(path="raw/NEON_original/DP3.30006.001", pattern=".h5", recursive=T, full.names=T)
   splits <- strsplit(paths, "/")[[1]]
   names <- splits[length(splits)]
   new_hsi_path <- paste0('raw/HSI/', names, sep="")
   
   if (names %in% list.files(path='raw/HSI', full.names=F)) {
     file.remove(paths)
   } else {
     file.rename(from=paths, to=new_hsi_path)
   }
   
   row <- data.frame(ID=ID[k], xmin=bbox[1], ymin=bbox[2], xmax=bbox[3], ymax=bbox[4], RGB_path=new_rgb_path, LAZ_path=new_laz_path, HSI_path=new_hsi_path)
   plots <- rbind(plots, row)
}
write.csv(taxons, "processed/taxons.csv", row.names=F)
write.csv(plots, csv_name, row.names=F)
