####################################################################################################################
######## Extract Bioclimate Data Points From Raster
#Load the library packages
library(rgdal)
library(raster)
library(terra)
#Set the working Directory
getwd()
#Import the Population presence data
species<-read.csv("Combined_Distribution_Final.csv")

lonlat <- cbind(species$lon, species$lat)

#Import environmental Data
list_variables <-list.files(path="path to the climate data",pattern='*.tif',full.names=TRUE)
variables <- stack(list_variables)
variables

#Combine the species presence and coordinates
presence<-rep(1,length(species$lon))###presences
species.dataxy<-species[, 2:3]###### xy coordinates
species.datcnd<-cbind(species.dataxy)#####Combined presence and cordinate data

# generste spatialpoints
coordinates(species.datcnd) <- ~lon+lat
species.datcnd<-SpatialPoints(species.datcnd)
projection(species.datcnd)<-"+proj=longlat +ellps=WGS84 +datum=WGS84"
species.datcnd<- spTransform(species.datcnd, CRS(projection(variables)))
summary(species.datcnd)

#Extract the data from the bioclim variables
data <- data.frame(coordinates(species.datcnd),extract(variables, species.datcnd))
data
write.csv(data, "SexChromProject_Comparative_bioclimVariblesAll_Updated_AllPop_outgrp.csv")


####################################################################################################################
######## Ancestral state reconstruction with phytools

#load library packages
library(phytools)
library(ape)

#Import tree
tree <- read.tree("Phrynocephalus_rotatedtree.newick")
tree
plot(tree)

#Import trait data (here environmental data)
trait_data <- read.csv("Mean_BioclimVariablesPerSpecies_AncestralStateReconstruction.csv", header=T, row.names=1)
trait_data_elev <- setNames(trait_data$elev,rownames(trait_data))

#Estimate ancestral states with fastAnc
Ancestral_states <- fastAnc(tree, trait_data_elev)
print(Ancestral_states,printlen=10)

#combine results and visualize the trait phenogram
Combined_states <- c(Ancestral_states, trait_data_elev)
phenogram(tree,Combined_states,spread.labels = TRUE, spread.cost=c(1,0),ftype="i",fsize=1,
          ylab="elev",xlab="time (ma)",las=1,log="y",lwd=2,
          cex.axis=1.5)

plot(tree, show.tip.label = TRUE, direction = "rightwards", cex = 1, no.margin = TRUE, label.offset = 3)
nodelabels(node = as.numeric(names(Ancestral_states)),
           text = round(Ancestral_states),
           frame = 'none', cex = 0.8, adj = c(1.2, -0.5),
           col = 'black')
tiplabels(text = round(trait_data_elev),
          frame = 'none',
          cex = 0.8, adj = c(-0.2, 0),
          col = 'blue')

#Estimate ancestral states with fastAnc CI (convidence intervals)
Ancestral_states_CI <- fastAnc(tree, trait_data_elev, vars = TRUE, CI = TRUE)
print(Ancestral_states_CI,printlen=10)

#Generate elevation contMap
plot(setMap(contMap(tree,trait_data_elev,plot=FALSE),colors=c('blue','grey','red')),lwd=6,outline=TRUE,
     direction="rightwards",ftype="i",legend=60,fsize=c(1.5,1.2),
     leg.txt="Elevation")

#Add estimated ancestral states on the nodes 
nodelabels(node = as.numeric(names(Ancestral_states)),
           text = round(Ancestral_states),
           frame = 'none', cex = 0.8, adj = c(1.2, -0.5),
           col = 'black')
