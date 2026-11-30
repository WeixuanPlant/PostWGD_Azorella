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

library('ape')
library("phytools")
library(viridis)
library(caper)
library(quantreg)
library(picante)
library(gridExtra)
library(ggplot2)
library(tibble)
############################################################################################################
############################################################################################################
############################################################################################################


#https://stackoverflow.com/questions/68013235/delete-rows-whose-mean-is-less-than-a-certain-value-r

# Set the working directory to the input folder before running.

genelist_nostiched_higherparalogs2 <- read.csv("03_Treeoutput/03_PacBio_AssmbeledIllumina/genelist_nostiched_higherparalogs2.csv", header = F)
genelist_nostiched_higherparalogs2$V1 <- sub("^", "X", genelist_nostiched_higherparalogs2$V1 )
genelist_nostiched_higherparalogs <- as.vector(genelist_nostiched_higherparalogs2$V1)


paralog_report2 <- read.table("03_Treeoutput/03_PacBio_AssmbeledIllumina/paralog_report2.tsv", header = T, row.names = 1)


paralog_report3 <- paralog_report2 [-c(18,21),] 
paralog_report3 <- paralog_report3[,colMeans(paralog_report3) > 2] 
paralog_report4 <- paralog_report3[,colMeans(paralog_report3) < 5] 
paralog_report5 <- c(genelist_nostiched_higherparalogs, colnames(paralog_report4))

#paralog_report3 <- c(genelist_nostiched_higherparalogs, 
#                     colnames(paralog_report2 [-c(18,21),] [,colMeans(paralog_report2)>1])) 

paralog_report6 <- paralog_report5[duplicated(paralog_report5)]



paralog_report <-  paralog_report2 %>%
  dplyr::select(all_of(paralog_report6)) %>%
  mutate_all(as.numeric) %>%
  mutate(mean = rowMeans(across(where(is.numeric)))) %>%
  rownames_to_column("row_names")


############################################


sample.data= as.matrix(read.csv(file = "03_Treeoutput/03_PacBio_AssmbeledIllumina/seq_lengths2.tsv",header=T,row.names=1,sep="\t"))
sample.len = sample.data[2:nrow(sample.data),]
reference.len = as.numeric(sample.data[1,])

percent.len.merge=sweep(sample.len,2,as.numeric(reference.len),'/')

percent.len.mean <- percent.len.merge %>%
  as.data.frame()   %>%
  dplyr::select(all_of(paralog_report6)) %>%
  mutate_all(as.numeric) %>%
  mutate(mean = rowMeans(across(where(is.numeric)))) %>%
  rownames_to_column("row_names")




paralog_report7 <- merge(paralog_report, percent.len.mean, by= 'row_names', all=TRUE) %>%
  dplyr::select("row_names", "mean.x", "mean.y")

colnames(paralog_report7) <- c("TreeName", "Mean paralogs copy number", "Mean supercontigs recovery rates")
paralog_report7[,2:3]<- format(round(paralog_report7[,2:3], 2), nsmall = 2)
tax$Guardcelllength <- format(round(tax$Guardcelllength, 2), nsmall = 2)

paralog_report8 <- merge(paralog_report7, tax)

write.csv(paralog_report8[,c(1,7,8,9,11,2,3)], "03_paralog_supercontigsrecovery_nostichedexon.csv")


############################################################################################################
############################################################################################################
############################################################################################################

Azorella.merged <- read.tree("03_Treeoutput/03_PacBio_AssmbeledIllumina/loci_gt07_n19_paralogs_Azorella.astral.reroot.treefile")
tax <- read.table("03_Treeoutput/03_PacBio_AssmbeledIllumina/A.infor.sto.gps.csv", sep = ',', header  = T)
tree1 = full_join(as_tibble(Azorella.merged), tax, by = c(label = 'TreeName'))

tree2 = as.treedata(tree1)

p <- ggtree(tree2, size =1) +
  geom_nodelab(aes(label = round(as.numeric(label),2)), size = 3, nudge_x = 0.15, vjust= 1.2, color = 'red')  +
  geom_tiplab(aes(label = label, color = Group),  align = T, size = 5, offset = 0.1, show.legend=FALSE) +
  geom_rootedge(rootedge = 0.1) +
  scale_color_manual(values=c("NZ1"= "#D55E00",
                              "NZ2"= "#0072B2",
                              "Sub"= "#009E73",
                              "Au" = "#CC79A7",
                              "SA" = "black")) +
  xlim(0, 10)  +
  geom_treescale(x=0, y =-0.05, fontsize=3, linesize=2, offset=-0.5) 

p


percent.len = ifelse(percent.len.merge>5,5,percent.len.merge)
percent.long = melt(percent.len)
colnames(percent.long)[3] <- "Supercontig \nrecovery \nrate (100%)"



p1 <- p + geom_fruit(data=percent.long, geom=geom_tile,
                     mapping= aes(x=Var2, y=Var1, fill = `Supercontig \nrecovery \nrate (100%)`),
                     offset = 0.41, pwidth = 1, size = 4,
                     axis.params=list( axis = "x", text.angle = 90, size = 0.01)) +
  scale_fill_gradient(high = "#132B43", low = "#FFFFFF") +
  
  geom_strip("Azcyanopetala_Bro5_merged", "Azhydrocotyloides_Dob6_merged", "NZ2", color = "#0072B2", 
             offset = 2.5, align = TRUE, offset.text = 0.05, 
             barsize = 3, fontsize = 5, parse = TRUE) +
  
  geom_strip("Azroughii_Sta5_merged", "Azallanii_HikB7_merged", "NZ1", color = "#D55E00", 
             offset = 2.5, align = TRUE, offset.text = 0.05, 
             barsize = 3, fontsize = 5, parse = TRUE) +
  
  geom_strip("Azfragosea_CANB798456_merged", "Azfragosea_CANB798456_merged", "Au", color = "#CC79A7", 
             offset = 2.5, align = TRUE, offset.text = 0.05, 
             barsize = 3, fontsize = 5, parse = TRUE) +
  
  geom_strip("Azhookeri_Cas_merged", "Aznitens_Boy_pacbio", "NZ1", color = "#D55E00", 
             offset = 2.5, align = TRUE, offset.text = 0.05, 
             barsize = 3, fontsize = 5, parse = TRUE) +
  
  geom_strip("Azpolaris_Camp2_merged", "Azpolaris_Camp2_merged", "Sub", color = "#009E73", 
             offset = 2.5, align = TRUE, offset.text = 0.05, 
             barsize = 3, fontsize = 5, parse = TRUE) +
  
  geom_strip("Azburkartii_NYBG714_merged", "Azranunculus_NYBG2447_merged", "SA", color = "#000000", 
             offset = 2.5, align = TRUE, offset.text = 0.05, 
             barsize = 3, fontsize = 5, parse = TRUE) +
  
  theme(axis.title.x=element_blank(),
        axis.ticks.x=element_blank(),
        legend.position = c(0.05, 0.7),
        legend.key.size = unit(0.5, 'cm'),
        legend.title=element_text(size=12),
        legend.text=element_text(size= 12)) 

p1

p2 <- p1 +   annotate("segment", x = 6.22, xend = 6.22, y = 10.7, yend = 11.2, size =3, colour = "#CC79A7") +
  annotate("segment", x = 6.22, xend = 6.22, y = 1.7, yend = 2.2, size =3, colour = "#009E73") 



pdf("Fig1_Azorella_heatmap.pdf", width = 15, height = 10)
p2
dev.off()

png("Fig1_Azorella_heatmap.png", width = 9000, height = 6000, res =500)
p2
dev.off()











############################################################################################################
############################################################################################################
############################################################################################################

Azorella.merged <- read.tree("03_Treeoutput/03_PacBio_AssmbeledIllumina/loci_gt07_n19_paralogs_Azorella.astral.reroot.treefile")
tax <- read.table("03_Treeoutput/03_PacBio_AssmbeledIllumina/A.infor.sto.gps.csv", sep = ',', header  = T)
tree1 = full_join(as_tibble(Azorella.merged), tax, by = c(label = 'TreeName'))
tree1$label2 <- paste0( "[", tree1$PloidyLevel, "x] ", tree1$label)
tree1$label2 <- gsub('[NAx]', '[NA]', tree1$label2, fixed = T)


#tax <- read.table("03_Treeoutput/03_PacBio_AssmbeledIllumina/colortable.csv", sep = ',', header  = T)
#colnames(tax) = c("treename", "species","accession", "ploidy", "Group")
#tree1 = full_join(as_tibble(Azorella.merged), tax, by = c(label = 'treename'))
#tree1$label2 <- paste0( "[", tree1$ploidy, "] ", tree1$label)
#tree2 = as.treedata(tree1)


Az.gs <- setNames(tax[!is.na(tax$haploidGS),]$haploidGS, tax[!is.na(tax$haploidGS),]$TreeName)

anc_states = anc.ML(Azorella.merged, Az.gs, model=c("BM"), CI = T)

td <- data.frame( node = nodeid(Azorella.merged, names(Az.gs)),  Genome.Size = Az.gs)
nd <- data.frame(node = names(anc_states$ace), Genome.Size = anc_states$ace)
d <- rbind(td, nd)
d$node <- as.numeric(d$node)

colnames(d)[2] <- "1Cx DNA (pg)"
tree2 <- as.treedata(full_join(tree1, d, by = 'node'))

ggtree(tree2)

############################################################################################################
############################################################################################################

p <- ggtree(tree2, aes(color = `1Cx DNA (pg)`), size =2) +
#  geom_nodelab(aes(label = round(as.numeric(label),2)), size = 3, nudge_x = 0.15, vjust= 0.5, color = 'black')  +
  geom_tiplab(aes(label = label2), color = "black", align = T, size = 5, offset = 0.2, show.legend=FALSE) +
  scale_color_continuous(low='red', high='blue', na.value = "grey") + 
  geom_rootedge(rootedge = 0.1) +
#  geom_tiplab(align = T,  size = 4, color = "black", offset = 0.25, show.legend=FALSE)  +
#  geom_label(aes(label=round(Genome.Size,2)), color = 'black', hjust = -0.1) +
  xlim(0, 10)  +
  geom_treescale(x=0, y =-0.05, fontsize=3, linesize=2, offset=-0.5) 

p
############################################################################################################


cols <- c("?x" = "grey", "2x" = "#CC79A7", "4x" = "skyblue", "6x" = "seagreen3", "10x" = "yellow3")

Az.gs3 <- data.frame(tree1[!is.na(tree1$GenomeSize),]$GenomeSize, tree1[!is.na(tree1$GenomeSize),]$label, 
                     tree1[!is.na(tree1$GenomeSize),]$PloidyLevel2)
colnames(Az.gs3) <- c("Genome.Size.total", "label2", "ploidy levels")

p1 <- p + new_scale_fill() + 
  geom_fruit(data= Az.gs3, geom=geom_bar, mapping=aes(y= label2, x= Genome.Size.total, fill =  `ploidy levels`),
                                         pwidth=0.38, offset = 0.85, orientation="y", stat="identity",   width = 0.5,
                                         axis.params=list( axis = "x",  text.size  = 4,
                                                           hjust = 0.5, vjust = 0.9, #title.height = 0.05,
                                                           nbreak = 6, title = "Holoploid 2C DNA (pg)", title.size = 5,
                                                           nbreak = 6),
                     grid.params=list(vline = F, color = 'grey', size = 0.5, alpha = 0.6, linetype = 2)) +
  scale_fill_manual(values=cols) +
  theme(axis.title.x=element_blank(),
        axis.ticks.x=element_blank(),
        legend.position = c(0.05, 0.7),
        legend.key.size = unit(0.7, 'cm'),
        legend.title=element_text(size=12),
        legend.text=element_text(size= 12)) 


  
############################################################################################################



Az.gs2 <- data.frame(tree1[!is.na(tree1$haploidGS),]$haploidGS, tree1[!is.na(tree1$haploidGS),]$label,
                     tree1[!is.na(tree1$haploidGS),]$PloidyLevel2)
colnames(Az.gs2) <- c("Genome.Size3", "label3", "ploidy levels")


p2 <- p1 + new_scale_fill() + 
  geom_fruit(data= Az.gs2, geom=geom_bar, mapping=aes(y= label3, x= Genome.Size3,  fill =  `ploidy levels`),
                        pwidth=0.38, offset = 0.07, orientation="y", stat="identity",   width = 0.5,
                 axis.params=list( axis = "x",  text.size  = 4, #title.height = 0.05,
                                   hjust = 0.5, vjust = 0.9, title.size = 5,
                                   nbreak = 6, title = "Monoploid 1Cx DNA (pg)"), 
                 grid.params=list(vline = F, color = 'grey', size = 0.5, alpha = 0.6, linetype = 2)) +
  scale_fill_manual(values=cols) +
#  scale_fill_viridis(option="turbo") +
  theme(axis.title.x=element_blank(),
        axis.ticks.x=element_blank(),
        legend.position = c(0.05, 0.7),
        legend.key.size = unit(0.7, 'cm'),
        legend.title=element_text(size=12),
        legend.text=element_text(size= 12)) 




p3 <- p2 + annotate("segment", x = 9.47, xend = 9.47, y = 0.1, yend = 22,  colour = "red") +
  annotate("text", x = 9.65, y = 0.4, label = "1.93", colour = "red")


pdf("Fig2_Azorella_2c_1c.pdf", width = 15, height = 10)
p3
dev.off()

png("Fig2_Azorella_2c_1c.png", width = 9000, height = 6000, res =500)
p3
dev.off()




############################################################################################################
############################################################################################################
############################################################################################################




















############################################################################################################
############################################################################################################
############################################################################################################

Azorella.merged <- read.tree("03_Treeoutput/03_PacBio_AssmbeledIllumina/loci_gt07_n19_paralogs_Azorella.astral.reroot.treefile")
tax <- read.table("03_Treeoutput/03_PacBio_AssmbeledIllumina/A.infor.sto.gps.csv", sep = ',', header  = T)
colnames(tax)[5] <- "ploidy levels"
cols <- c("4x" = "skyblue", "6x" = "seagreen3", "10x" = "yellow3")
#"?x" = "grey", "2x" = "#CC79A7", 

Az.gs <- setNames(tax[!is.na(tax$PloidyLevel),]$PloidyLevel, tax[!is.na(tax$PloidyLevel),]$TreeName)
phylosig(Azorella.merged, Az.gs, method = "lambda", test = T)


Az.gs <- setNames(tax[!is.na(tax$ras.B2),]$ras.B2, tax[!is.na(tax$ras.B2),]$TreeName)
phylosig(Azorella.merged, Az.gs, method = "lambda", test = T)


Az.gs <- setNames(tax[!is.na(tax$alt),]$alt , tax[!is.na(tax$alt),]$TreeName)
phylosig(Azorella.merged, Az.gs, method = "lambda", test = T)


Az.gs <- setNames(tax[!is.na(tax$haploidGS),]$haploidGS , tax[!is.na(tax$alt),]$TreeName)
phylosig(Azorella.merged, Az.gs, method = "lambda", test = T)

name.list <- colnames(tax)[c(9:33)]

for (i in name.list) { 
Az.gs <- setNames(tax[!is.na(tax[[i]]),][[i]] , tax[!is.na(tax[[i]]),]$TreeName)
test <- phylosig(Azorella.merged, Az.gs, method = "lambda", test = T)
print(test$lambda)
}

#################################
ggtree(Azorella.merged) + geom_text(aes(label=node), hjust=-.3)

Azorella.merged <- tree_subset(Azorella.merged, node=26, levels_back=0)
tax <- tax[-c(2,15,19,20),]

nichebreadth <- read.csv(file = "C:/Users/7827x/OneDrive/Desktop/ThesisData/ThesisWriting/Weixuan_Thesis_Chapter4/02_HybPiperOutput/01_breadth2_NZ2.csv")
colnames(nichebreadth)[2] <- "SpeciesName"
nichebreadth$SpeciesName <- gsub('A. ', 'Azorella ', nichebreadth$SpeciesName, fixed = T)


tax <- merge(tax, nichebreadth[,c(2,4)], by = "SpeciesName", all = T)
#################################
Azorella.merged$node.label <- NULL
Azorella.merged$tip.label

#tax <- tax[-3,]
#Azorella.tip <- drop.tip(as.phylo(Azorella.merged), c("Azranunculus_NYBG2447_merged", "Azburkartii_NYBG714_merged"))
#Azorella.tip$node.label <- NULL

#plot(Azorella.tip)
#ggtree(Azorella.tip)

#tax <- read.table("03_Treeoutput/03_PacBio_AssmbeledIllumina/A.infor.sto.gps.csv", sep = ',', header  = T)
name.list <- colnames(tax)[c(6, 9:29, 31:33)]

rm(df.pgls)
df.pgls <- data.frame()


for (i in name.list) {
  comp.data <- comparative.data(as.phylo(Azorella.merged), tax, names.col="TreeName", vcv.dim=3, na.omit = FALSE, warn.dropped = TRUE)
  mod.pgls <- pgls( comp.data$data[[i]] ~  comp.data$data$haploidGS , data=comp.data, lambda   = "ML")
  modsum.pgls = summary(mod.pgls)

  
  r2.pgls = modsum.pgls$adj.r.squared
  my.p.pgls = modsum.pgls$coefficients[2,4]
  slope.pgls = modsum.pgls$coefficients[2,1]
  
  
  r.p.value <- data.frame(i, format(slope.pgls, digits = 3), format(r2.pgls, digits = 3), format(my.p.pgls, digits = 3))
  df.pgls <- rbind(r.p.value, df.pgls)
}


#name.list <- colnames(tax)[c(3,4,8,9)]
rm(df.lm)
df.lm <- data.frame()

for (i in name.list) {
  mod.lm <- lm(  tax[[i]] ~ tax$haploidGS, data=tax)
  modsum.lm = summary(mod.lm)
  
  
  r2.lm = modsum.lm$adj.r.squared
  my.p.lm = modsum.lm$coefficients[2,4]
  slope.lm = modsum.lm$coefficients[2,1]
  
  
  r.p.value <- data.frame(i, format(slope.lm, digits = 3),format(r2.lm, digits = 3), format(my.p.lm, digits = 3))
  df.lm <- rbind(r.p.value, df.lm)
}

df.lm.pgls <- merge(df.lm, df.pgls)

colnames(df.lm.pgls) <- c("BioData", "Slope (OLS)" ,"R2 (OLS)", "P (OLS)", "Slope (PGLS)", "R2 (PGLS)", "P (PGLS)")
write.csv(df.lm.pgls, "04_biodata_ols_pgls.csv", quote = F, row.names = F)
######################################################################################################
######################################################################################################
######################################################################################################

tax$alt
i = "GenomeSize"
j = "Guardcelllength"

i = "PloidyLevel"
j = "GenomeSize"

i = "PloidyLevel"
j = "haploidGS"


i = "PloidyLevel"
j = "alt"

comp.data <- comparative.data(Azorella.merged, tax, names.col="TreeName", vcv.dim=3, na.omit = FALSE, warn.dropped = TRUE)
mod.pgls <- pgls( comp.data$data[[j]] ~ comp.data$data[[i]]  , data=comp.data, lambda   = "ML")
modsum.pgls = summary(mod.pgls)
r2.pgls = modsum.pgls$adj.r.squared
my.p.pgls = modsum.pgls$coefficients[2,4]

mod.lm <- lm( tax[[j]] ~ tax[[i]] , data=tax)
modsum.lm = summary(mod.lm)
r2.lm = modsum.lm$adj.r.squared
my.p.lm = modsum.lm$coefficients[2,4]

rp.pgls.lm = vector('expression',2)
rp.pgls.lm[1] = substitute(expression(PGLS ~ italic(R)^2 == r2.value.pgls ~ "," ~ PGLS ~italic(P) == p.value.pgls), 
                        list(r2.value.pgls = format(r2.pgls,dig=3),
                             p.value.pgls = format(my.p.pgls, digits = 2)))[2]


rp.pgls.lm[2] = substitute(expression(LM ~ italic(R)^2 == r2.value.lm ~ "," ~ LM ~ italic(P) == p.value.lm ), 
                           list(r2.value.lm = format(r2.lm,dig=3),
                                p.value.lm = format(my.p.lm, digits = 2)))[2]




#############################################



label.x = max(tax[!is.na(tax[[i]]),][[i]]) - 5
label.y = max(tax[!is.na(tax[[j]]),][[j]])
label.y2 = max(tax[!is.na(tax[[j]]),][[j]]) - (max(tax[!is.na(tax[[j]]),][[j]])-min(tax[!is.na(tax[[j]]),][[j]]))/12


fig4.1 <- ggplot(tax, aes(x = .data[[i]] , y = .data[[j]] ) ) +
  geom_point(aes(color = `ploidy levels`),size=3, show.legend = F) + 
  geom_abline(intercept=coef(mod.pgls)[1], slope=coef(mod.pgls)[2], size=1, color = "blue") +
  geom_abline(intercept=coef(mod.lm)[1], slope=coef(mod.lm)[2], size=1, color = "red") +
  scale_color_manual(values=cols) +
  annotate('text', x = label.x, y = label.y, label = rp.pgls.lm[1] , parse = TRUE, size=5,  hjust = 0, color = "red") +  
  annotate('text', x = label.x, y = label.y2, label = rp.pgls.lm[2] , parse = TRUE, size=5,  hjust = 0, color = "blue") +
  labs(x ="2C Genome size (pg)", y = "Guard cell length (nm)")  +
  theme( axis.text.x = element_text(size = 10),
         axis.text.y = element_text(size = 10),
         axis.line.x = element_line(colour = "grey50"),
         axis.line.y = element_line(colour = "grey50"),
         legend.position = c(0.9, 0.8),
    legend.key.size = unit(0.5, 'cm'),
    legend.title=element_text(size=12),
    legend.text=element_text(size= 12),
    legend.key = element_rect(colour = "transparent", fill = "white"),
    legend.background = element_rect(color = "black"), 
    panel.background = element_rect(fill='transparent')) 

fig4.2 <- ggplot(tax, aes(x = .data[[i]] , y = .data[[j]] ) ) +
  geom_point(aes(color = `ploidy levels`),size=3, show.legend = F) + 
  geom_abline(intercept=coef(mod.pgls)[1], slope=coef(mod.pgls)[2], size=1, color = "blue") +
  geom_abline(intercept=coef(mod.lm)[1], slope=coef(mod.lm)[2], size=1, color = "red") +
  scale_color_manual(values=cols) +
  annotate('text', x = label.x, y = label.y, label = rp.pgls.lm[1] , parse = TRUE, size=5,  hjust = 0, color = "red") +  
  annotate('text', x = label.x, y = label.y2, label = rp.pgls.lm[2] , parse = TRUE, size=5,  hjust = 0, color = "blue") +
  labs(x ="Ploidy level (x)", y = "2C genome size (pg)")  +
  theme( axis.text.x = element_text(size = 10),
         axis.text.y = element_text(size = 10),
         axis.line.x = element_line(colour = "grey50"),
         axis.line.y = element_line(colour = "grey50"),
         legend.position = c(0.9, 0.8),
         legend.key.size = unit(0.5, 'cm'),
         legend.title=element_text(size=12),
         legend.text=element_text(size= 12),
         legend.key = element_rect(colour = "transparent", fill = "white"),
         legend.background = element_rect(color = "black"), 
         panel.background = element_rect(fill='transparent')) 

fig4.3 <- ggplot(tax, aes(x = .data[[i]] , y = .data[[j]] ) ) +
  geom_point(aes(color = `ploidy levels`),size=3, show.legend = F) + 
  geom_abline(intercept=coef(mod.pgls)[1], slope=coef(mod.pgls)[2], size=1, color = "blue") +
  geom_abline(intercept=coef(mod.lm)[1], slope=coef(mod.lm)[2], size=1, color = "red") +
  scale_color_manual(values=cols) +
  annotate('text', x = label.x, y = label.y, label = rp.pgls.lm[1] , parse = TRUE, size=5,  hjust = 0, color = "red") +  
  annotate('text', x = label.x, y = label.y2, label = rp.pgls.lm[2] , parse = TRUE, size=5,  hjust = 0, color = "blue") +
  labs(x ="Ploidy level (x)", y = "1Cx genome size (pg)")  +
  theme( axis.text.x = element_text(size = 10),
         axis.text.y = element_text(size = 10),
         axis.line.x = element_line(colour = "grey50"),
         axis.line.y = element_line(colour = "grey50"),
         legend.position = c(0.9, 0.8),
         legend.key.size = unit(0.5, 'cm'),
         legend.title=element_text(size=12),
         legend.text=element_text(size= 12),
         legend.key = element_rect(colour = "transparent", fill = "white"),
         legend.background = element_rect(color = "black"), 
         panel.background = element_rect(fill='transparent')) 



fig4.4 <- ggplot(tax, aes(x = .data[[i]] , y = .data[[j]] ) ) +
  geom_point(aes(color = `ploidy levels`),size=3) + 
#  geom_smooth(method='lm', formula= y ~ x, se=FALSE, alpha = 0.15, aes(fill = "blue"), show.legend = F) +
  geom_abline(intercept=coef(mod.pgls)[1], slope=coef(mod.pgls)[2], size=1, color = "blue") +
  geom_abline(intercept=coef(mod.lm)[1], slope=coef(mod.lm)[2], size=1, color = "red") +
  scale_color_manual(values=cols) +

  annotate('text', x = label.x, y = label.y, label = rp.pgls.lm[1] , parse = TRUE, size=5,  hjust = 0, color = "red") +
  annotate('text', x = label.x, y = label.y2, label = rp.pgls.lm[2] , parse = TRUE, size=5,  hjust = 0, color = "blue") +

#  labs(x ="2C Genome size (pg)", y = "Guard cell length (nm)") + 
#  labs(x ="Ploidy level (x)", y = "1Cx genome size (pg)") + 
#  labs(x ="Ploidy level (x)", y = "Homeologous copy number") + 
  labs(x ="Ploidy level (x)", y = "Elevation (m)") +
  
  theme(#axis.title.x=element_blank(),
        #axis.ticks.x=element_blank(),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        
        
        axis.line.x = element_line(colour = "grey50"),
        axis.line.y = element_line(colour = "grey50"),
        
        legend.position = c(0.9, 0.7),
        legend.key.size = unit(0.5, 'cm'),
        legend.title=element_text(size=12),
        legend.text=element_text(size= 12),
        legend.key = element_rect(colour = "transparent", fill = "white"),
        legend.background = element_rect(color = "black"), 
        
        panel.background = element_rect(fill='transparent')
        #plot.background = element_rect(fill='transparent', color=NA),
        #panel.grid.major = element_blank(),
        #panel.grid.minor = element_blank(),
        #legend.background = element_rect(fill='transparent'),
        
  ) 

  


dev.off()

library(ggplot2)
library(cowplot)


pdf("Fig4.1_Azorella_correlation.pdf", width = 15, height = 10)

plot_grid(fig4.1, fig4.2, fig4.3, fig4.4,  labels = c('a)', 'b)', 'c)', 'd)'), label_size = 12)

dev.off()


########################################################################################
#########################################################################################

comp.data <- comparative.data(Azorella.merged, tax, names.col="TreeName", vcv.dim=3, na.omit = FALSE, warn.dropped = TRUE)
name.list <- colnames(tax)[c(3,4,8,9,10:30)]
p <- list()
j = "GenomeSize"

for (i in name.list) {
  mod.pgls <- pgls(comp.data$data[[j]] ~ comp.data$data[[i]]  , data=comp.data, lambda   = "ML")
  modsum.pgls = summary(mod.pgls)
  
  r2.pgls = modsum.pgls$adj.r.squared
  my.p.pgls = modsum.pgls$coefficients[2,4]
  
  mod.lm <- lm(  tax[[j]] ~ tax[[i]] , data=tax)
  modsum.lm = summary(mod.lm)
  
  r2.lm = modsum.lm$adj.r.squared
  my.p.lm = modsum.lm$coefficients[2,4]
  
  ######
  rp.pgls.lm = vector('expression',2)
  rp.pgls.lm[1] = substitute(expression(PGLS ~ italic(R)^2 == r2.value.pgls ~ "," ~ PGLS ~italic(p) == p.value.pgls), 
                             list(r2.value.pgls = format(r2.pgls,dig=3),
                                  p.value.pgls = format(my.p.pgls, digits = 2)))[2]
  
  
  rp.pgls.lm[2] = substitute(expression(LM ~ italic(R)^2 == r2.value.lm ~ "," ~ LM ~ italic(p) == p.value.lm ), 
                             list(r2.value.lm = format(r2.lm,dig=3),
                                  p.value.lm = format(my.p.lm, digits = 2)))[2]
  ######
  
  
  label.x = min(tax[!is.na(tax[[i]]),][[i]])
  label.y = max(tax[!is.na(tax[[j]]),][[j]])
  label.y2 = max(tax[!is.na(tax[[j]]),][[j]]) - (max(tax[!is.na(tax[[j]]),][[j]])-min(tax[!is.na(tax[[j]]),][[j]]))/12
  
  
  p[[i]] <- print(ggplot(tax, aes(x = .data[[i]] , y = .data[[j]] ) ) +
    geom_point(aes(color = `ploidy levels`),size=3, show.legend = F) + 
    #  geom_smooth(method='lm', formula= y ~ x, se=FALSE, alpha = 0.15, aes(fill = "blue"), show.legend = F) +
    geom_abline(intercept=coef(mod.pgls)[1], slope=coef(mod.pgls)[2], size=1, color = "blue") +
    geom_abline(intercept=coef(mod.lm)[1], slope=coef(mod.lm)[2], size=1, color = "red") +
    scale_fill_manual(values=cols) +
    
    annotate('text', x = label.x, y = label.y, label = rp.pgls.lm[1] , parse = TRUE, size=5,  hjust = 0, color = "red") +
    annotate('text', x = label.x, y = label.y2, label = rp.pgls.lm[2] , parse = TRUE, size=5,  hjust = 0, color = "blue") +
    
    labs(x = i, y = j) + 
    
    xlim(min(tax[[i]]), max(tax[[i]])) +
    
    theme( axis.ticks.x=element_blank(),
           legend.background=element_blank(),
           #        legend.box.background = element_rect(colour = "black"),
           #        legend.position = c(0.95, 0.5),
           legend.key.size = unit(0.5, 'cm'),
           legend.title=element_text(size=12),
           legend.text=element_text(size= 12)) 
  )
}



pdf("Fig3B_Azorella_correlation.pdf", width = 40, height = 30)
do.call(grid.arrange, p[1:9])
do.call(grid.arrange, p[10:18])
do.call(grid.arrange, p[18:25])

dev.off()

p$ChromosomeNumber


##########################################################################################
library(cluster)

pac.az <- tax[,c(1,10:29)]
pac.az <- unique(pac.az[])
pac.az <- pac.az[-c(2,11,14,15),]
row.names(pac.az) <- pac.az$SpeciesName

iris.pca <- prcomp(pac.az[,-1],
                   center = TRUE,
                   scale. = TRUE)

summary(iris.pca)

autoplot(iris.pca,  data = pac.az, colour = 'SpeciesName', size = 8, label = TRUE)
biplot(iris.pca)

ggbiplot(pac.az, ellipse=TRUE,  labels=rownames(iris.pca), groups=mtcars.country)
