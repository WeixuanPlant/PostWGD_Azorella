library(dplyr)
library(stringr)
library(tidyr)
library(tidyverse)

library(rjson)  
library(RCurl) 
library(raster)
library(sp)
library(rgbif)
library(leaflet)
library(viridis)
library(dismo)
library(rgeos)
library(knitr)

# Set the working directory to the input folder before running.

Azorella <- read.csv("00_0_ScientificNames.csv", header = F)
Azorella.list <- as.character(Azorella$V1)

Azorella.hebaria <- read.csv("00_1_Azorellahebaria.csv", header = T, na.strings = c("", "NA"))
Azorella.ina <- read.csv("00_1_AzorellaiNaturalist.csv", header = T, na.strings = c("", "NA"))

colnames(Azorella.hebaria) <- c("key",  "scientificName", "Date.Collected", "decimalLatitude", "decimalLongitude")
colnames(Azorella.ina) <- c("key", "scientificName", "decimalLatitude", "decimalLongitude", "coordinateUncertaintyInMeters", "dateina")

Azorella.hebaria2 <-  Azorella.hebaria %>%
  mutate(Date.Collected = str_remove(Date.Collected, "\\.$")) %>%
  mutate(across('Date.Collected', str_replace, "-", "")) %>%
  mutate(Date.Collected = str_replace_all(Date.Collected, fixed("["), "")) %>%
  mutate(Date.Collected = str_replace_all(Date.Collected, fixed("]"), "")) %>%
  mutate(Date.Collected = str_replace_all(Date.Collected, fixed("."), "19")) %>%
  mutate(Date.Collected = str_replace_all(Date.Collected, fixed("-"), "19")) %>%
  mutate(Date.Collected = str_replace_all(Date.Collected, fixed("/"), "19")) %>%
  add_column(coordinateUncertaintyInMeters = NA) %>%
  mutate(year = str_sub(Date.Collected, start= -4)) 


Azorella.ina2 <- Azorella.ina %>%
  mutate(year = str_sub(dateina, 1,4))
  

Azorella.her.ina <- rbind(Azorella.hebaria2[,-3], Azorella.ina2[,-6])
#####################################################################################




#####################################################################################

gbif_data <- occ_data(scientificName = Azorella.list, hasCoordinate = TRUE)

Azorella.gbif <- data.frame()
for (i in 1:20) {
  Azorella.gbif <- rbind(Azorella.gbif, gbif_data[[i]]$data[, c("key", "scientificName",  "decimalLatitude",
                                                                "decimalLongitude", "coordinateUncertaintyInMeters", "year")])
}

Azorella.hebaria.ina.gbif <- rbind(Azorella.her.ina, Azorella.gbif)

#####################################################################################

name.select <- data.frame(str_split_fixed(Azorella$V1, " ", 8))
selectednames <- unique(as.character(name.select$X2))

Azorella.hebaria.gbif.namefixed <- data.frame(Azorella.hebaria.ina.gbif[,1:6], str_split_fixed(Azorella.hebaria.ina.gbif$scientificName, " ", 8)) 

Azorella.dis.list <- Azorella.hebaria.gbif.namefixed %>%
  mutate(across('X1', str_replace, "Schizeilema", "Azorella")) %>%
  mutate(across('X1', str_replace, "Stilbocarpa", "Azorella")) %>%
  mutate(across('X1', str_replace, "Huanaca", "Azorella")) %>%
  filter(!grepl('[?]', Azorella.hebaria.gbif.namefixed$scientificName)) %>%
  filter(X2 %in% selectednames)

Azorella.dis.list2 <- Azorella.dis.list %>%
  filter(!grepl('haastii', Azorella.dis.list$X2)) %>%
  unite("Newname", X1:X2, sep = " ", remove = FALSE)


Azorella.dis.list3 <- Azorella.dis.list %>%
  filter(grepl('haastii', Azorella.dis.list$X2)) %>%
  unite("Newname", X1:X8, sep = " ", remove = FALSE) %>%
  mutate(across('Newname', str_replace, "Hook.f.", "")) %>%
  mutate(across('Newname', str_replace, "G.M.Plunkett & A.N.Nicolas", "")) %>%
  mutate(across('Newname', str_replace, "Domin", "")) %>%
  mutate(across('Newname', str_replace, "[(]", "")) %>%
  mutate(across('Newname', str_replace, "[)]", "")) %>%
  mutate(across('Newname', str_replace, "Drude", "")) %>%
  mutate(across('Newname', str_replace, "G. M. Plunkett & A.N.Nicolas", "")) %>%
  mutate(across('Newname', str_replace, "cyanopetalum", "cyanopetala")) %>%
  mutate(across('Newname', str_replace, "var", "")) %>%
  mutate(across('Newname', str_replace, "subsp", "")) %>%
  mutate(across('Newname', str_replace, "Cheeseman", "")) %>%
  mutate(across('Newname', str_replace, "[.]", "")) %>%
  mutate(across('Newname', str_remove_all, " ")) %>%
  filter(grepl('Azorellahaastiicyanopetala|Azorellahaastiihaastii', Newname)) %>%
  mutate(across('Newname', str_replace, "Azorellahaastiicyanopetala", "Azorella haastii subsp. cyanopetala")) %>%
  mutate(across('Newname', str_replace, "Azorellahaastiihaastii", "Azorella haastii subsp. haastii"))
  

Azorella.dis.list4 <- rbind(Azorella.dis.list2[,c("key", "Newname", "decimalLatitude", "decimalLongitude", "coordinateUncertaintyInMeters", "year")], 
      Azorella.dis.list3[,c("key", "Newname", "decimalLatitude", "decimalLongitude", "coordinateUncertaintyInMeters", "year")]) %>%
  distinct(Newname, decimalLatitude, decimalLongitude, .keep_all = TRUE) %>%
  filter(!grepl('NULL', decimalLatitude)) %>%
  mutate_at(c('decimalLatitude', 'decimalLongitude'), ~na_if(., ''))  %>% 
  filter(decimalLatitude<0) %>%
  drop_na(decimalLatitude)  %>%
  drop_na(decimalLongitude)  %>%
  arrange(Newname) 

write.csv(Azorella.dis.list4, file = "02_Azorella_DisFiltered_GBIF_herbaria.csv", quote = F, row.names = F)

#####################################################################################
#####################################################################################
#install.packages("CoordinateCleaner")

library(countrycode)
library(CoordinateCleaner)
library(dplyr)
library(ggplot2)
library(rgbif)
library(sp)

Azorella.dis.list4 <- read.csv("02_Azorella_DisFiltered_GBIF_herbaria.csv", header = T) 


flags <- clean_coordinates(x = Azorella.dis.list4,
                           lon = "decimalLongitude",
                           lat = "decimalLatitude",
                           species = "Newname",
                           tests = c("capitals", "centroids", "equal","gbif", 
                                     "institutions","zeros", "dupl", "outl")) 
summary(flags)
plot(flags, lon = "decimalLongitude", lat = "decimalLatitude")


unique(Azorella.dis.list4$Newname)

Azorella.SA <- Azorella.dis.list4[flags$.summary,] %>%
  filter( Newname == "Azorella burkartii" |
            Newname == "Azorella lycopodioides" |
            Newname == "Azorella ranunculus"  )   %>%
  add_column(group = 'SA') %>%
  add_column(island = 'Outgroup') 

Azorella.NZ.south.1 <- Azorella.dis.list4[flags$.summary,] %>%
  filter(year > 1800) %>%
  filter( Newname == "Azorella roughii" |
            Newname == "Azorella pallida" )   %>%
  filter(decimalLongitude < 175 & decimalLatitude < - 40 & decimalLatitude > -44 ) %>%
  add_column(group = 'NZ') %>%
  add_column(island = 'South') 

Azorella.NZ.south.2 <- Azorella.dis.list4[flags$.summary,] %>%
  filter(year > 1800) %>%
  filter( Newname == "Azorella cockaynei" |
            Newname == "Azorella hydrocotyloides" |
            Newname == "Azorella exigua" |
            Newname == "Azorella haastii subsp. haastii" |
            Newname == "Azorella haastii subsp. cyanopetala" )   %>%
  filter(decimalLongitude < 175 & decimalLatitude < - 40 ) %>%
  add_column(group = 'NZ') %>%
  add_column(island = 'South') 

Azorella.NZ.north <- Azorella.dis.list4[flags$.summary,] %>%
  filter(year > 1800) %>%
  filter( Newname == "Azorella allanii" |
            Newname == "Azorella colensoi"  )   %>%
  filter(decimalLongitude > 175 & decimalLatitude > - 40 ) %>%
  add_column(group = 'NZ') %>%
  add_column(island = 'North') 


Azorella.NZ.north.south <- Azorella.dis.list4[flags$.summary,] %>%
  filter(year > 1800) %>%
  filter( Newname == "Azorella hookeri" |
            Newname == "Azorella nitens"  )   %>%
  add_column(group = 'NZ') %>%
  add_column(island = 'North_South') 


Azorella.Sub <- Azorella.dis.list4[flags$.summary,] %>%
  filter(year > 1800) %>%
  filter( Newname == "Azorella polaris" )   %>%
  filter(decimalLatitude < - 49 ) %>%
  add_column(group = 'NZ') %>%
  add_column(island = 'Sub') 

Azorella.Au <- Azorella.dis.list4[flags$.summary,] %>%
  filter(year > 1800) %>%
  filter( Newname == "Azorella fragosea" )   %>%
  add_column(group = 'Au') %>%
  add_column(island = 'Outgroup') 

Azorella.cleaned <- rbind(Azorella.SA, Azorella.NZ.north, Azorella.NZ.south.1, Azorella.NZ.south.2, Azorella.NZ.north.south, Azorella.Sub, Azorella.Au)  

write.csv(Azorella.cleaned, file = "03_Azorella.cleaned.csv", quote = F, row.names = F)

#####################################################################################
#####################################################################################

Azorella.cleaned <- read.csv("03_Azorella.cleaned.csv", header = T)%>%
  distinct(Newname, decimalLatitude, decimalLongitude, .keep_all = TRUE)

spdf <- SpatialPointsDataFrame(coords = Azorella.cleaned[,4:3], data = Azorella.cleaned,
                               proj4string = CRS("+proj=longlat +datum=WGS84 +ellps=WGS84 +towgs84=0,0,0"))


pal <- leaflet::colorFactor(viridis_pal(option = "A")(8), 
                            domain = spdf$Newname)

m5 <- leaflet(spdf[which(spdf$Newname == "Azorella fragosea" ),]) %>%
  addProviderTiles(provider = "Stamen.TerrainBackground") %>%
  addCircleMarkers(lng = ~decimalLongitude, lat = ~decimalLatitude, radius = 5, stroke = FALSE, 
                   color = ~pal(Newname), fillOpacity = 1) %>%
  addLegend("bottomright", pal = pal, values = ~Newname,
            title = "Species",
            opacity = 1)
m5

data.frame(table(Azorella.cleaned$Newname))


#####################################################################################
#####################################################################################

alt.nz <- raster::getData("worldclim",var="alt",res=0.5, lat=mean(Azorella.cleaned[which(Azorella.cleaned$group == "NZ"),]$decimalLatitude), 
                          lon=mean(Azorella.cleaned[which(Azorella.cleaned$group == "NZ"),]$decimalLongitude))
bio.nz <- raster::getData("worldclim",var="bio",res=0.5, lat=mean(Azorella.cleaned[which(Azorella.cleaned$group == "NZ"),]$decimalLatitude), 
                          lon=mean(Azorella.cleaned[which(Azorella.cleaned$group == "NZ"),]$decimalLongitude))


alt.sa <- raster::getData("worldclim",var="alt",res=0.5, lat=mean(Azorella.cleaned[which(Azorella.cleaned$group == "SA"),]$decimalLatitude), 
                          lon=mean(Azorella.cleaned[which(Azorella.cleaned$group == "SA"),]$decimalLongitude))
bio.sa <- raster::getData("worldclim",var="bio",res=0.5, lat=mean(Azorella.cleaned[which(Azorella.cleaned$group == "SA"),]$decimalLatitude), 
                          lon=mean(Azorella.cleaned[which(Azorella.cleaned$group == "SA"),]$decimalLongitude))


alt.au <- raster::getData("worldclim",var="alt",res=0.5, lat=mean(Azorella.cleaned[which(Azorella.cleaned$group == "Au"),]$decimalLatitude), 
                           lon=mean(Azorella.cleaned[which(Azorella.cleaned$group == "Au"),]$decimalLongitude))
bio.au <- raster::getData("worldclim",var="bio",res=0.5, lat=mean(Azorella.cleaned[which(Azorella.cleaned$group == "Au"),]$decimalLatitude), 
                          lon=mean(Azorella.cleaned[which(Azorella.cleaned$group == "Au"),]$decimalLongitude))

alt.bio.nz <- stack(alt.nz,bio.nz)
alt.bio.sa <- stack(alt.sa,bio.sa)
alt.bio.au <- stack(alt.au,bio.au)

plot(alt.bio.nz[[1]])
plot(spdf[which(spdf$group == "NZ"),], col = "red", cex.main=1, add = T)


Azorella.point.nz <- data.frame(spdf@data[which(spdf@data$group == "NZ" ),][c(1:8)], raster::extract(alt.bio.nz, spdf[which(spdf$group == "NZ" ),][c(4,3)]))
Azorella.point.sa <- data.frame(spdf@data[which(spdf@data$group == "SA" ),][c(1:8)], raster::extract(alt.bio.sa, spdf[which(spdf$group == "SA" ),][c(4,3)]))
Azorella.point.au <- data.frame(spdf@data[which(spdf@data$group == "Au" ),][c(1:8)], raster::extract(alt.bio.au, spdf[which(spdf$group == "Au" ),][c(4,3)]))

colnames(Azorella.point.nz) <-gsub("_.*","",colnames(Azorella.point.nz))
colnames(Azorella.point.sa) <-gsub("_.*","",colnames(Azorella.point.sa))
colnames(Azorella.point.au) <-gsub("_.*","",colnames(Azorella.point.au))

Azorella.point <- rbind(Azorella.point.nz, Azorella.point.sa, Azorella.point.au) 
colnames(Azorella.point)

Azorella.point.extracted <- Azorella.point %>%
  group_by(Newname) %>%
  summarize_all(mean, na.rm = TRUE)


write.csv(Azorella.point.extracted[c(1, 9:28)], "../../06_PGSL/04_Azorella.extracted.csv", row.names= F, quote = F)


#########################################################################################

Azorella.point.filtered <- Azorella.point[!duplicated(Azorella.point[ , c(2:4, 9:28)]), ] %>%
  drop_na(alt:bio19) %>%
  filter(group == 'NZ'& island != 'Sub')

colnames(Azorella.point.filtered)[3:4] <- c("Latitude", "Longitude")


Azorella.point.filtered$speciesname <- gsub("Azorella ", "A.", Azorella.point.filtered$Newname)
Azorella.point.filtered$speciesname <- gsub("subsp. ", "subsp.", Azorella.point.filtered$speciesname)
Azorella.point.filtered$speciesname <- gsub(" ", ".", Azorella.point.filtered$speciesname)


write.csv(Azorella.point.filtered, "Azorella.point.filtered.csv", row.names= F, quote = F)


#########################################################################################
library(ENMTools)
library(maptools)
library(raster)
library(maps)
library(mapproj)
library(leaflet)
library(sf)
library(sp)             # spatial data types
library(rgdal)          # GDAL access from R
library(gdalUtils)      # wrappers for GDAL utility programs that could be
#  called from the command line
library(aqp)            # Algorithms for Quantitative Pedology
library(dplyr)
library(ENMeval)
library(dismo)
library(spThin)
library(readr)
library(gtools)
library(caret)
library(viridis)
library(rgeos)
library(tidyr)
library(corrplot)

A.species <- species.from.file("Azorella.point.filtered.csv",
                               species.col = "speciesname")


NZ.area <- extent( 166.12210 ,  179.60202 , -47.31371, -33.95771)
NZ.worldclim <- crop(alt.bio.nz, NZ.area)

NZ.corr <- raster.cor.matrix(NZ.worldclim)
NZ.corr.2 <- as.data.frame(round(NZ.corr, 2))

rownames(NZ.corr.2)<- gsub("_411", "", rownames(NZ.corr.2))
colnames(NZ.corr.2)<- gsub("_411", "", colnames(NZ.corr.2))
NZ.corr.2 <- as.matrix(NZ.corr.2)

col <- colorRampPalette(c("#BB4444", "#EE9988", "#FFFFFF", "#77AADD", "#4477AA"))

png( file = "../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/FigS4_correlation.png", width = 2000, height = 2000, res = 300)
pdf( file = "../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/FigS4_correlation.pdf", width = 10, height = 10)
corrplot(NZ.corr.2, method="circle", col=col(200),  tl.cex	=1, cl.cex	=1,  
         #number.font =10,
         #type="upper", 
         order="hclust",
         #addCoef.col = "black", # Add coefficient of correlation
         # hide correlation coefficient on the principal diagonal
         diag=FALSE 
)
dev.off()


NZ.corr.2 <- as.data.frame(round(NZ.corr, 2))
NZ.envtCor <- findCorrelation(NZ.corr.2, cutoff = 0.75, names = TRUE, exact = TRUE)
Layer.remove <- as.data.frame(sort(NZ.envtCor))
Layer.total <- as.data.frame(names(NZ.worldclim))
Layer.keep <- Layer.total[!(Layer.total$`names(NZ.worldclim)` %in% Layer.remove$`sort(NZ.envtCor)`),]
Layer.keep

NZ.envt.subset <- subset(NZ.worldclim, Layer.keep) 
names(NZ.envt.subset)

#################################################################################


#################################################################################
names(A.species)
plot(NZ.worldclim[[1]])
plot(A.species[[1]])

name.list <- vector()

for (i in 1:11) {
  name.list <- append(name.list, gsub("Azorella ", "A.", names(A.species[i]), fixed = TRUE))  
  name.list <- gsub("subsp. ", "subsp.", name.list)
  name.list <- gsub(" ", ".", name.list)
}


for (i in c(1:11) ) {
  A.species[[names(A.species[i])]]$range <- background.raster.buffer(A.species[[names(A.species[i])]]$presence.points, 
                                                                     50000, mask = NZ.worldclim)
  A.species[[names(A.species[i])]]$background.points <- background.points.buffer(points = A.species[[names(A.species[i])]]$presence.points, 
                                                                                 radius = 20000, n = 1000, mask = NZ.worldclim[[1]])
  print(check.species(A.species[[names(A.species[i])]]))
#  assign(name.list[i], check.species(A.species[[names(A.species[i])]]))  
}

interactive.plot.enmtools.species(A.species$A.cockaynei)
dev.off()



########################################################################################################
########################################################################################################
########################################################################################################

for (i in c(1:11)) {
  t.mx <- enmtools.maxent(A.species[[i]], NZ.envt.subset, test.prop = 0.3, report = A.species[[i]]$species.name)
  assign(paste0(A.species[[i]]$species.name, ".mx"), t.mx) 
  rm(t.mx)
}
Pattern.mx[[i]][["model"]]
plot(Pattern.mx[[i]]$test.evaluation, 'ROC')


env.evaluate(A.species[[i]], `A. allanii.mx`,  NZ.envt.subset,   test.eval = F)



Pattern.list.mx <- grep(".mx",names(.GlobalEnv),value=TRUE)
Pattern.list.mx <- sort(Pattern.list.mx)
Pattern.mx <- do.call("list",mget(Pattern.list.mx))

rm(list = ls(pattern="^A.*.mx"))
rm(list = ls(pattern="*.nz"))



df <- data.frame()

for (i in 1:11) {
  df.mx <- data.frame(paste0(Pattern.mx[[i]]$species.name, ".max"), 
                      nrow(subset(Pattern.mx[[i]]$analysis.df, presence == '1')),
                      nrow(Pattern.mx[[i]]$test.data),
                      Pattern.mx[[i]]$training.evaluation@auc,
                      Pattern.mx[[i]]$test.evaluation@auc,
                      Pattern.mx[[i]]$env.training.evaluation@auc,
                      Pattern.mx[[i]]$env.test.evaluation@auc)
  colnames(df.mx) <-  c("Species.name", "NO.trainingsample", "NO.testedsample", "training.evaluation.auc", 
                        "test.evaluation", "en.train.auc","en.test.auc")
  df <- rbind(df, df.mx)
}
df
write.csv(df, file = '../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/00_AUCvalues_NZ3.csv', quote = F)



#png("Fig3.2_Azorella_ENM_NZ2.png", width = 4000, height = 2500, res =300)

pdf("../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/Fig4_Azorella_ENM_NZ2.pdf", width = 30, height = 20)

par(mfrow=c(3,4))
par(mar=c(0.5,0.5,0.5,0.5))
par(bty= "n")

for (i in c(1, 3, 11, 10, 8, 4, 5, 6, 2, 7)) {
  plot(Pattern.mx[[i]]$suitability, #cex.main=1, 
       xaxt = "n", yaxt="n", xlab = "", ylab="", bty="n", box=FALSE, legend=FALSE)
  
  title( main = paste0(Pattern.mx[[i]]$species.name ),  
                      # "\n", "NO train data = ", nrow(subset(Pattern.mx[[i]]$analysis.df, presence == '1')),
                      # "\n", "NO test data = ", nrow(Pattern.mx[[i]]$test.data),
                      # "\n", "AUC train = ", round(Pattern.mx[[i]]$training.evaluation@auc, 2),
                      # "\n", "AUC test = ", round(Pattern.mx[[i]]$test.evaluation@auc, 2)
                     
         adj = 0.4, line = -2, cex.main= 2)

  pre.Azorella <- subset(Pattern.mx[[i]]$analysis.df, presence == '1')
  coordinates(pre.Azorella) <- ~Longitude+Latitude
  
  test.Azorella<- Pattern.mx[[i]]$test.data
  coordinates(test.Azorella) <- ~Longitude+Latitude
  
  plot(pre.Azorella, cex.main=1, add = T)
  plot(test.Azorella, col = "red", cex.main=1, add = T)
  
}


for (i in c(9)) {
  plot(Pattern.mx[[i]]$suitability, cex.main=3, legend.width=1, legend.shrink=0.6, 
       axis.args=list(cex.axis=2.5), 
       legend.args=list(text='Suitability',  font=2, line=2.5, cex=1.5), 
       xaxt = "n", yaxt="n", xlab = "", ylab="", bty="n", box=FALSE)
  
  title( main = paste0(Pattern.mx[[i]]$species.name), 
                       #"\n", "NO train data = ", nrow(subset(Pattern.mx[[i]]$analysis.df, presence == '1')),
                       #"\n", "NO test data = ", nrow(Pattern.mx[[i]]$test.data),
                       #"\n", "AUC train = ", round(Pattern.mx[[i]]$training.evaluation@auc, 2),
                       #"\n", "AUC test = ", round(Pattern.mx[[i]]$test.evaluation@auc, 2)), 
         adj = 0.4, line = -2, cex.main= 2)

  pre.Azorella <- subset(Pattern.mx[[i]]$analysis.df, presence == '1')
  coordinates(pre.Azorella) <- ~Longitude+Latitude
  
  test.Azorella<- Pattern.mx[[i]]$test.data
  coordinates(test.Azorella) <- ~Longitude+Latitude
  
  plot(pre.Azorella, cex.main=1, add = T)
  plot(test.Azorella, col = "red", cex.main=1, add = T)
  
}

rm(pre.Azorella)
rm(test.Azorella)
dev.off()

########################################################################################################
########################################################################################################
########################################################################################################



df <- data.frame()
for (i in c(1:11)) {
  df.ras.breadth <- data.frame(Pattern.mx[[i]]$species.name, raster.breadth(Pattern.mx[[i]]))
  df.env.breadth <- data.frame(Pattern.mx[[i]]$species.name, env.breadth(Pattern.mx[[i]], NZ.envt.subset)[1])
  df.breadth <- merge(df.ras.breadth, df.env.breadth, by = colnames(df.env.breadth)[1], all.x = T)
  colnames(df.breadth) <-  c("Species.name","ras.B1","ras.B2", "env.B2")
  df <- rbind(df, df.breadth)
}

write.csv(df, file = "../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/01_breadth2_NZ2.csv")

rm(df.breadth)
rm(df.ras.breadth)
rm(df.env.breadth)
rm(df.mx)
rm(Azorella.cleaned)
rm(df.overlap)

NZ.overlap <- seq(1:11)

df2 <- data.frame()
for (i in NZ.overlap) {
  for (j in NZ.overlap[NZ.overlap> i]) {
    df.overlap <- data.frame(Pattern.mx[[i]]$species.name,
                             Pattern.mx[[j]]$species.name,
                             raster.overlap(Pattern.mx[[i]], Pattern.mx[[j]]))
    colnames(df.overlap) <- c("Species1", "Species2", "D", "I", "rank.cor")
    df2 <- rbind(df2, df.overlap)
  }
}

library(reshape2)
df3 <- dcast(df2[,1:3], Species2 ~ Species1)
colnames(df3)[1] <- ""


write.csv(df3, file = "../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/02_nicheoverlap.csv")


#############################################
df <- data.frame(names(NZ.envt.subset))
colnames(df) <- "Variable"

for (i in 1:11) {
  test <- enmtools.vip(Pattern.mx[[i]], nsim = 10, method = "permute")
  test.variable <- data.frame(test$permute)
  colnames(test.variable) <- c("Variable", Pattern.mx[[i]]$species.name)
  df <- merge(df, test.variable[,1:2], by = 'Variable')
  rm(test)
  rm(test.variable)
}


test <- data.matrix(df[2:12])
rownames(test) <- df$Variable

test <- round(test,  2)

write.csv(t(test), "../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/05_nichefactorimportance.csv")
#test2 <- as.matrix(scale(test, center = FALSE,  scale = colSums(test)))
#head(colSums(test2))



#library(reshape2)
#test.heatmap <- melt(test2)
#test.heatmap$Var1 <- gsub("_411", "", test.heatmap$Var1, fixed = TRUE)


#test.heatmap$Var1 = as.factor(test.heatmap$Var1)
#test.heatmap$Var1 <- reorder (test.heatmap$Var1,test.heatmap$value)
#test.heatmap$Var2 <- reorder (test.heatmap$Var2,test.heatmap$value)


#png("../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/Fig5_Azorella_ENM_variableimportance_NZ2.png", width = 3000, height = 3000, res =300)
#pdf("../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/Fig5_Azorella_ENM_variableimportance_NZ2.pdf", width = 10, height = 10)

#ggplot(test.heatmap, aes(Var2, Var1, fill= value)) + 
#  geom_tile(show.legend = F) +
#  theme(axis.text.x = element_text(size = 10, angle = -45,  hjust = 0),
#        axis.text.y = element_text(size = 10, hjust = 0),
#        axis.title.x=element_blank(),
#        axis.title.y=element_blank()) 

#dev.off()

#rm(list = ls(pattern="*test"))


#############################################
#############################################

names(A.species)

NZ.identity <- c(1:11)

rm(df2)
rm(Az.ecospat.id)
rm(Pattern.mx)


Az.ecospat.id3$p.values[1]

identity.test(species.1 = A.species[[1]], species.2 = A.species[[2]], env = NZ.worldclim, type = "mx", nreps = 4)

df3 <- data.frame()


for (i in NZ.identity) {
  for (j in NZ.identity[NZ.identity> i]) {
    Az.ecospat.id <-  enmtools.ecospat.id(A.species[[i]], A.species[[j]], nreps = 100, bg.source = "env",
                                          NZ.worldclim, nback = 1000)
    
    df.identity <- data.frame(A.species[[i]]$species.name, A.species[[j]]$species.name,
                              Az.ecospat.id$p.values[1], Az.ecospat.id$p.values[2])
    
    colnames(df.identity) <- c("Species1", "Species2", "P.value.D", "P.value.I")
    
    df3 <- rbind(df3, df.identity)
  }
}


Az.ecospat.id <-  enmtools.ecospat.id(A.species[[1]], A.species[[2]], nreps = 10, bg.source = "env",
                                      NZ.worldclim, nback = 1000)

test <- dcast(df4[,1:3], Species1 ~ Species2)
write.csv(df3, file = "../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/03_identity_NZ2.csv")


#############################################
#############################################
NZ.background <- c(1:11)

names(A.species)

df4 <- data.frame()

for (i in NZ.background) {
  for (j in NZ.background[NZ.background> i]) {
    Az.ecospat.bg <-  enmtools.ecospat.bg(A.species[[i]], A.species[[j]], nreps = 100, 
                                          bg.source = "env", NZ.worldclim, nback = 1000)
    
    df.background <- data.frame(A.species[[i]]$species.name, A.species[[j]]$species.name,
                                Az.ecospat.bg$p.values[1], Az.ecospat.bg$p.values[2])
    
    colnames(df.background) <- c("Species1", "Species2", "P.value.D", "P.value.I")
    
    df4 <- rbind(df4, df.background)
  }
}

df4
write.csv(df4, file = "../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/04_background_NZ.csv")



###############################################################################
###############################################################################

Azorella.merged <- read.tree("C:/Users/7827x/OneDrive/Desktop/ThesisData/ThesisWriting/Weixuan_Thesis_Chapter4/02_HybPiperOutput/03_Treeoutput/03_PacBio_AssmbeledIllumina/loci_gt07_n19_paralogs_Azorella.astral.reroot.treefile")

ggtree(clade2) + geom_text(aes(label=node), hjust=-.3) + geom_tiplab()

clade <- tree_subset(Azorella.merged, node=26, levels_back=0)
clade2 <- drop.tip(clade, c("Azfragosea_CANB798456_merged", "Azhookeri_Cas_merged", "Aznitens_Boy_pacbio"),  root.edge = 0)
              
clade$tip.label
name1 <-  gsub('Az', 'A. ', str_split_fixed(clade2$tip.label, "_", 4)[,1], fixed = T)
name2 <-  gsub('haastii', 'haastii subsp. haastii', name1, fixed = T)
clade2$tip.label <-  gsub('cyanopetala', 'haastii subsp. cyanopetala', name2, fixed = T)


Azorella.clade <- enmtools.clade(species = A.species[c(1:11)], tree = clade2)
check.clade(Azorella.clade)


range.aoc <- enmtools.aoc(clade = Azorella.clade,  nreps = 100, overlap.source = "range")
summary(range.aoc)

point.aoc <- enmtools.aoc(clade = Azorella.clade,  nreps = 100, overlap.source = "points")
summary(point.aoc)
