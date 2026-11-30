library(scales)
library(ggtree)
library(treeio)
library(tidytree)
library(dplyr)
library(ggplot2)
library(aplot)
library(ggtreeExtra)
library(ggnewscale)
library(reshape2)
library(phangorn)
library(stringr)
library(ggpubr)
library(tanggle)
library(phangorn)

library(ape)
library(geiger)
library(nlme)
library(phytools)
library(caper)


############################################################################################

# Set the working directory to the input folder before running.

Azorella.extracted <- read.csv("04_Azorella.extracted.csv", header =  T)
Azorella.infor <- read.csv("Az_tableinfor.csv", header =  T)
Azorella.density <- read.csv("Azsizedensity.csv", header =  T)

colnames(Azorella.extracted)[1] <- "SpeciesName"

A.infor.sto <- merge(Azorella.infor, Azorella.density[,c(4,9,10)], by.x = 'SpeciesName', all = T)
A.infor.sto.gps <- merge(A.infor.sto, Azorella.extracted, by.x = 'SpeciesName', all = T)
A.infor.sto.gps$haploidGS <- A.infor.sto.gps$GenomeSize/A.infor.sto.gps$PloidyLevel


write.csv(A.infor.sto.gps, "A.infor.sto.gps.csv", row.names = F, quote = F)
plot(A.infor.sto.gps$ChromosomeNumber, A.infor.sto.gps$alt)


ggplot(A.infor.sto.gps, aes(x = A.infor.sto.gps$PloidyLevel, y = A.infor.sto.gps$haploidGS) ) +
  geom_point() +
  geom_smooth(method = "lm", alpha = 0.15, aes(fill = "blue"))


model <- lm(formula= PloidyLevel ~ haploidGS, data=A.infor.sto.gps)
summary(model)


rownames(A.infor.sto.gps) <- A.infor.sto.gps$TreeName

anoleData <- A.infor.sto.gps[-c(1:2,4)] 

anoleTree <- read.tree("loci_gt07_n19_paralogs_Azorella.astral.reroot.treefile")

anoleData$haploidGS <- anoleData$GenomeSize/anoleData$PloidyLevel

anoleTree$node.label<-NULL

colnames(anoleData)
comp.data<-comparative.data(anoleTree, anoleData, names.col="TreeName", vcv.dim=3, na.omit = FALSE, warn.dropped = TRUE)
modelo4<-pgls(  PloidyLevel ~  haploidGS, data=comp.data, lambda   = "ML")
summary(modelo4)
seq(19)


ggplot(anoleData, aes(x = anoleData$alt, y = anoleData$GenomeSize) ) +
  geom_point() +
  geom_smooth(method = "lm", alpha = 0.15, aes(fill = "blue"))



for (i in colnames(anoleData)[-1]) {
  modelo4 <- pgls(alt ~  GenomeSize, data=comp.data,  lambda = "ML")
  summary(modelo4)
  }


res<- residuals(modelo4, phylo = TRUE) 
res<- res/sqrt(var(res))[1]
rownames(res)[(abs(res)>3)]#gives the names of the outliers
