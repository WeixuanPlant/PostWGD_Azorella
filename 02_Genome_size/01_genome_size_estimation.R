# Set the working directory to the input folder before running.

library('ape')
library("phytools")
library('ggtree')
library('treeio')
library(scico)
library(viridis)
library(ggplot2)
library(tidyr)
library("dplyr")

# https://rpubs.com/seanperez/367624
# http://blog.phytools.org/2017/06/ml-estimation-of-ancestral-states-for.html
# https://rdrr.io/cran/ape/man/ace.html
# https://www.joelnitta.com/posts/2021-06-02_color-scheme-anc-states/
# http://www.phytools.org/Cordoba2017/ex/7/Anc-states-continuous.html

Az.tree <- read.tree("loci_gt07_n19_paralogs_Azorella.astral.reroot.treefile")
Az.tree$tip.label
Az.gs <- read.csv("Az_tableinfor.csv", header = T)

Az.gs$haploidGS <- Az.gs$GenomeSize/Az.gs$PloidyLevel

rownames(Az.gs) <- Az.gs$TreeName
Az.gs$GenomeSize <- as.numeric(Az.gs$GenomeSize)
Az.gs2 <- Az.gs[!is.na(Az.gs$haploidGS),]
Az.gs3 <- setNames(Az.gs2$haploidGS, rownames(Az.gs2))

anc_states = anc.ML(Az.tree, Az.gs3, model=c("BM"), CI = T)

print(anc_states)

td <- data.frame( node = nodeid(Az.tree, names(Az.gs3)),  Genome.Size = Az.gs3)
nd <- data.frame(node = names(anc_states$ace), Genome.Size = anc_states$ace)
d <- rbind(td, nd)
d$node <- as.numeric(d$node)


names(Az.gs)[names(Az.gs) == 'TreeName'] <- 'label'
Az.tree2 <- full_join(Az.tree, Az.gs, by = 'label')
Az.tree3 <- full_join(Az.tree2, d, by = 'node')

tableTree <- as_tibble(Az.tree3)


ggtree(Az.tree3, aes(color = Genome.Size), continuous = "color", size =2)+
  # >>> The important part! <<<
  # Choose your favorite scale_color_* function here: 
#  scale_color_scico(palette = "roma") + 
  scale_color_viridis(option="turbo") + 
  geom_tiplab(align = T,  size = 4, color = "black", offset = 0.25, show.legend=FALSE)  +
  geom_label(aes(label=round(Genome.Size,2)), color = 'black', hjust = -0.1) +
  xlim(0, 5)  

##########################################################################
install.packages("caper")
library(caper)

# https://wiki.duke.edu/pages/viewpage.action?pageId=131172376
# https://pedrohbraga.github.io/PhyloCompMethods-in-R-workshop/PhyloCompMethodsMaterial.html
# http://www.phytools.org/Cordoba2017/ex/4/PGLS.html
# http://www.phytools.org/Cordoba2017/ex/5/Cont-char-models.html


phylosig(Az.tree, Az.gs3, method="lambda", test=TRUE)

pgls()

