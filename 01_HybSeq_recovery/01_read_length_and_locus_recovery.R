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

############################################################################################################
############################################################################################################

# Set the working directory to the input folder before running.

############################################################################################################
############################################################################################################

PacBio_readlength <- read.csv("01_Pacbio_readlength/Summary_of_PacBio_readlength_distribution.csv", header = T)

PacBio_readlength_percent <- data.frame(PacBio_readlength[,c(1,9)], round(prop.table(as.matrix(PacBio_readlength[,c(4:8)]), 1)*100, 2))

colnames(PacBio_readlength_percent) <- c("Individual ID", "No. of total HiFi reads", 
                                         "0 - 500 bp (%)", "500 - 1000 bp (%)", 
                                         "1 - 1.5 kbp (%)", "1.5 - 2 kbp (%)", "2 kbp above (%)")

write.csv(PacBio_readlength_percent, "01_PacBio_readlength_percent.csv", row.names = F, quote = F)

############################################################################################################

hyb.illumina <- read.table("03_Treeoutput/01_Illumian_only/hybpiper_stats.tsv", header = T)
hyb.pacbio <- read.table("03_Treeoutput/02_PacBio_Only/hybpiper_stats.tsv", header = T)
hyb.illumina.pacbio <- read.table("03_Treeoutput/03_PacBio_AssmbeledIllumina/hybpiper_stats.tsv", header = T)

hyb.illumina$group <- "illumina"
hyb.pacbio$group <- "pacbio"
hyb.illumina.pacbio$group <- "merged"

hyb.sta <- rbind(hyb.illumina, hyb.pacbio, hyb.illumina.pacbio)

hyb.sta <- hyb.sta[order(hyb.sta$group, hyb.sta$Name),]

write.csv(hyb.sta, "02_hyb.sta.csv", row.names = F, quote = F)

























############################################################################################################
############################################################################################################
############################################################################################################

Azorella.illumina <- read.tree(file = "03_Treeoutput/01_Illumian_only/loci_gt07_n4.astral.rerooted.treefile")


#####################

k <- read.table("03_Treeoutput/01_Illumian_only/Az_illumina_n4_bs30.node.key", header=F, row.names=NULL, sep=" ", na.strings = c("", "NA"), stringsAsFactors=FALSE)

colnames(k) <- c("NodeP", "Tips")
NodeP <- rep(0, length(k$NodeP))
k2 <- as.data.frame(NodeP)
k2$NodeT <- rep(0, length(k2$NodeP))

for (x in 1:length(k[,1])) {
  k2$NodeP[x] <-  k[x,1]
  tips <- gsub("\\)|\\(", ",", k[x,2])
  tips_vec <- strsplit(tips, ",")
  tips_vec2 <- grep("A.*",tips_vec[[1]], value=T)
  k2$NodeT[x] <- mrca.phylo(Azorella.illumina, tips_vec2)
}


phypart_pie <- read.table(file = "03_Treeoutput/01_Illumian_only/phyparts_pies.csv", sep = ",", header = T)
new_pie <- cbind(k2, phypart_pie)[c(2,4:7)]
names(new_pie)[names(new_pie) == 'NodeT'] <- 'node'


pies.illumina <- nodepie(new_pie, cols = 2:5, alpha = 0.8,
                color = c(adj_concord = "#56B4E9", 
                          adj_most_conflict = "#009E73", 
                          other_conflict = "#CC79A7", 
                          the_rest = "grey"))




phypart_pie_node <- read.table(file = "03_Treeoutput/01_Illumian_only/phyparts_dist.csv", sep = ",", header = T)

phypart_pie_node$plot <- str_c(phypart_pie_node$concord, "/",phypart_pie_node$genes.concord)

new_pie_node <- cbind(k2, phypart_pie_node)[c(2,6)]
names(new_pie_node)[names(new_pie_node) == 'NodeT'] <- 'node'


#####################

tax <- read.table("03_Treeoutput/01_Illumian_only/colortable.csv", sep = ',', header  = T)
colnames(tax) = c("treename", "species","accession", "ploidy", "Group")
tax1 <- as.data.frame(tax)

test <- as_tibble(Azorella.illumina)
tree1 = full_join(as_tibble(Azorella.illumina), new_pie_node, by = c('node' = 'node'))
tree2 = full_join(tree1, tax1, by = c(label = 'treename'))


tree2$label2 <- paste0( "[", tree2$ploidy, "] ", tree2$label)

tree3 = as.treedata(tree2)

#####################

p.iilumina <- ggtree(tree3) + 
  geom_text(aes(label=plot), size = 3, vjust =  -0.2, hjust= 1.5) + 
  geom_tiplab(aes(label = label, color = Group), align = T, size =5, offset = 0.1, show.legend=FALSE) + 
  geom_nodelab(size = 3, nudge_x = 0.3, vjust= 0.5, color = 'red')  +
  geom_rootedge(rootedge = 0.1) +
  #  ggtitle("ASTRAL Tree of 22 Taxa") +
  theme(plot.title = element_text(hjust = 0.5, size = 20, vjust = -1)) +
  scale_color_manual(values=c("G1"= "#D55E00",
                              "G2"= "#0072B2",
                              "SUB"= "#009E73",
                              "AUZ" = "#CC79A7",
                              "Outgroup" = "black")) +
  xlim(0, 8) +
  geom_treescale(x=0, y =-0.05, fontsize=3, linesize=2, offset=-0.5) 

p2.iilumina <- p.iilumina   + geom_inset(pies.illumina, width = 0.15, height = 0.15, hjust = 0.02,  vjust = 0.06) 

p2.iilumina


############################################################################################################
############################################################################################################


Azorella.PacBio <- read.tree(file = "03_Treeoutput/02_PacBio_Only/loci_gt07_n4.astralPacBio.reroot.treefile")

#####################

k <- read.table("03_Treeoutput/02_PacBio_Only/Az_Pacbio_n4_bs30.node.key", header=F, row.names=NULL, sep=" ", na.strings = c("", "NA"), stringsAsFactors=FALSE)

colnames(k) <- c("NodeP", "Tips")
NodeP <- rep(0, length(k$NodeP))
k2 <- as.data.frame(NodeP)
k2$NodeT <- rep(0, length(k2$NodeP))

for (x in 1:length(k[,1])) {
  k2$NodeP[x] <-  k[x,1]
  tips <- gsub("\\)|\\(", ",", k[x,2])
  tips_vec <- strsplit(tips, ",")
  tips_vec2 <- grep("A.*",tips_vec[[1]], value=T)
  k2$NodeT[x] <- mrca.phylo(Azorella.PacBio, tips_vec2)
}


phypart_pie <- read.table(file = "03_Treeoutput/02_PacBio_Only/phyparts_pies.csv", sep = ",", header = T)
new_pie <- cbind(k2, phypart_pie)[c(2,4:7)]
names(new_pie)[names(new_pie) == 'NodeT'] <- 'node'


pies.pacbio <- nodepie(new_pie, cols = 2:5, alpha = 0.8,
                color = c(adj_concord = "#56B4E9", 
                          adj_most_conflict = "#009E73", 
                          other_conflict = "#CC79A7", 
                          the_rest = "grey"))




phypart_pie_node <- read.table(file = "03_Treeoutput/02_PacBio_Only/phyparts_dist.csv", sep = ",", header = T)

phypart_pie_node$plot <- str_c(phypart_pie_node$concord, "/",phypart_pie_node$genes.concord)

new_pie_node <- cbind(k2, phypart_pie_node)[c(2,6)]
names(new_pie_node)[names(new_pie_node) == 'NodeT'] <- 'node'


#####################

tax <- read.table("03_Treeoutput/02_PacBio_Only/colortable.csv", sep = ',', header  = T)
colnames(tax) = c("treename", "species","accession", "ploidy", "Group")
tax1 <- as.data.frame(tax)

test <- as_tibble(Azorella.PacBio)
tree1 = full_join(as_tibble(Azorella.PacBio), new_pie_node, by = c('node' = 'node'))
tree2 = full_join(tree1, tax1, by = c(label = 'treename'))


tree2$label2 <- paste0( "[", tree2$ploidy, "] ", tree2$label)

tree3 = as.treedata(tree2)

#####################

p.pacbio <- ggtree(tree3) + 
  geom_text(aes(label=plot), size = 3, vjust =  -0.2, hjust= 1.5) + 
  geom_tiplab(aes(label = label, color = Group), align = T, size =5, offset = 0.1, show.legend=FALSE) + 
  geom_nodelab(size = 3, nudge_x = 0.3, vjust= 0.5, color = 'red')  +
  geom_rootedge(rootedge = 0.1) +
  #  ggtitle("ASTRAL Tree of 22 Taxa") +
  theme(plot.title = element_text(hjust = 0.5, size = 20, vjust = -1)) +
  scale_color_manual(values=c("G1"= "#D55E00",
                              "G2"= "#0072B2",
                              "SUB"= "#009E73",
                              "AUZ" = "#CC79A7",
                              "Outgroup" = "black")) +
  xlim(0, 8) +
  geom_treescale(x=0, y =-0.05, fontsize=3, linesize=2, offset=-0.5) 


p2.pacbio  <- p.pacbio  + geom_inset(pies.pacbio, width = 0.15, height = 0.15, hjust = 0.02,  vjust = 0.06) 


############################################################################################################

pdf("FigS0_Azorella_indivdiual.pdf", width = 15, height = 8)

ggarrange(p2.iilumina, p2.pacbio, 
          labels = c("(a)", "(b)"), 
          font.label = list(size = 15),
          ncol = 2, nrow = 1)
dev.off()



png("FigS0_Azorella_indivdiual.png", width = 7500, height = 4000, res =500)

ggarrange(p2.iilumina, p2.pacbio, 
          labels = c("(a)", "(b)"), 
          font.label = list(size = 15),
          ncol = 2, nrow = 1)
dev.off()


















############################################################################################################
############################################################################################################
############################################################################################################
############################################################################################################

Azorella.combind <- read.tree(file = "03_Treeoutput/04_PacBio_illumina_combined/phylogeney/Azorella_combined_Phyparts/loci_gt07_n4.astral_combind.rerooted.treefile")

#####################

k <- read.table("03_Treeoutput/04_PacBio_illumina_combined/phylogeney/Azorella_combined_Phyparts/Azorella_combind.node.key", header=F, row.names=NULL, sep=" ", na.strings = c("", "NA"), stringsAsFactors=FALSE)

colnames(k) <- c("NodeP", "Tips")
NodeP <- rep(0, length(k$NodeP))
k2 <- as.data.frame(NodeP)
k2$NodeT <- rep(0, length(k2$NodeP))

for (x in 1:length(k[,1])) {
  k2$NodeP[x] <-  k[x,1]
  tips <- gsub("\\)|\\(", ",", k[x,2])
  tips_vec <- strsplit(tips, ",")
  tips_vec2 <- grep("A.*",tips_vec[[1]], value=T)
  k2$NodeT[x] <- mrca.phylo(Azorella.combind, tips_vec2)
}


phypart_pie <- read.table(file = "03_Treeoutput/04_PacBio_illumina_combined/phylogeney/Azorella_combined_Phyparts/phyparts_pies.csv", sep = ",", header = T)
new_pie <- cbind(k2, phypart_pie)[c(2,4:7)]
names(new_pie)[names(new_pie) == 'NodeT'] <- 'node'


pies <- nodepie(new_pie, cols = 2:5, alpha = 0.8,
                color = c(adj_concord = "#56B4E9", 
                          adj_most_conflict = "#009E73", 
                          other_conflict = "#CC79A7", 
                          the_rest = "grey"))


phypart_pie_node <- read.table(file = "03_Treeoutput/04_PacBio_illumina_combined/phylogeney/Azorella_combined_Phyparts/phyparts_dist.csv", sep = ",", header = T)

phypart_pie_node$plot <- str_c(phypart_pie_node$concord, "/",phypart_pie_node$genes.concord)

new_pie_node <- cbind(k2, phypart_pie_node)[c(2,6)]
names(new_pie_node)[names(new_pie_node) == 'NodeT'] <- 'node'


#####################

tax <- read.table("03_Treeoutput/04_PacBio_illumina_combined/phylogeney/Azorella_combined_Phyparts/colortable.csv", sep = ',', header  = T)
colnames(tax) = c("treename", "species","accession", "ploidy", "Group")
tax1 <- as.data.frame(tax)

test <- as_tibble(Azorella.combind)
tree1 = full_join(as_tibble(Azorella.combind), new_pie_node, by = c('node' = 'node'))
tree2 = full_join(tree1, tax1, by = c(label = 'treename'))


tree2$label2 <- paste0( "[", tree2$ploidy, "] ", tree2$label)

tree3 = as.treedata(tree2)

#####################

p <- ggtree(tree3) + 
  geom_text(aes(label=plot), size = 3, vjust =  -0.2, hjust= 1.5) + 
  geom_tiplab(aes(label = label2, color = Group), align = T, size =7, offset = 0.2, show.legend=FALSE) + 
  geom_nodelab(size = 3, nudge_x = 0.11, vjust= 1, color = 'red')  +
  geom_rootedge(rootedge = 0.1) +
  #  ggtitle("ASTRAL Tree of 22 Taxa") +
  theme(plot.title = element_text(hjust = 0.5, size = 20, vjust = -1)) +
  scale_color_manual(values=c("G1"= "#D55E00",
                              "G2"= "#0072B2",
                              "SUB"= "#009E73",
                              "AUZ" = "#CC79A7",
                              "Outgroup" = "black")) +
  xlim(0,10)+
  geom_treescale(x=0, y =-0.2, fontsize=3, linesize=2, offset=-1) 

p
# p1 <- p +   annotate("segment", x = 6.98, xend = 6.98, y = 12.5, yend = 13.5, size =4.5, colour = "#CC79A7") 


p2 <- p  + geom_inset(pies, width = 0.08, height = 0.08, hjust = 0.02,  vjust = 0.06) 
# p3 <- p2 +   annotate("segment", x = 6.98, xend = 6.98, y = 12.5, yend = 13.5, size =4.5, colour = "#CC79A7") 

p2




#####################
#####################


sample.data= as.matrix(read.csv(file = "03_Treeoutput/01_Illumian_only/seq_lengths.tsv",header=T,row.names=1,sep="\t"))
sample.len = sample.data[2:nrow(sample.data),]
reference.len = as.numeric(sample.data[1,])

#Calculate the percentage length recovered relative to the reference.
percent.len.illumina=sweep(sample.len,2,as.numeric(reference.len),'/')
#percent.len.illumina = ifelse(percent.len>1,1,percent.len)

sample.data= as.matrix(read.csv(file = "03_Treeoutput/02_PacBio_Only/seq_lengths.tsv",header=T,row.names=1,sep="\t"))
sample.len = sample.data[2:nrow(sample.data),]
reference.len = as.numeric(sample.data[1,])

#Calculate the percentage length recovered relative to the reference.
percent.len.pacbio=sweep(sample.len,2,as.numeric(reference.len),'/')
#percent.len.pacbio = ifelse(percent.len>1,1,percent.len)

percent.len <- rbind(percent.len.illumina, percent.len.pacbio)
percent.len = ifelse(percent.len>5,5,percent.len)


percent.long = melt(percent.len)
colnames(percent.long)[3] <- "Supercontig \nrecovery \nrate (100%)"


p3 <- p2 + geom_fruit(data=percent.long, geom=geom_tile,
                      mapping= aes(x=Var2, y=Var1, fill = `Supercontig \nrecovery \nrate (100%)`),
                      offset = 0.5, pwidth = 0.7, size = 4,
                      axis.params=list( axis = "x", text.angle = 90, size = 0.01)) +
  scale_fill_gradient(high = "#132B43", low = "#FFFFFF") +
  theme(axis.title.x=element_blank(),
        axis.ticks.x=element_blank(),
        legend.position = c(0.97, 0.5),
        legend.key.size = unit(0.7, 'cm'),
        legend.title=element_text(size=10),
        legend.text=element_text(size= 10)) 

p3

pdf("FigS1_Azorella_combined_heatmap.pdf", width = 18, height = 14)
p3
dev.off()

png("FigS1_Azorella_combined_heatmap.png", width = 9000, height = 6000, res =500)
p3
dev.off()






