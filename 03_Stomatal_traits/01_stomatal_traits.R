library(stringr)
library(tidyr)
library(ggplot2)
library(dplyr)
library("ggpubr")


#https://aosmith.rbind.io/2018/11/16/plot-fitted-lines/

##################################################################################################

# Set the working directory to the input folder before running.

Azinfor <- read.csv("Az_tableinfor.csv", header = T)
##################################################################################################


A.density <- read.csv('Weixuan_AzorellaDensity.csv', header = F)

A.density2 <- data.frame(table(A.density$V2))

A.density3 <- A.density2 %>% 
  mutate(across('Var1', str_remove, '.jpg')) %>% 
  mutate(across('Var1', str_remove, '.tif')) %>% 
  mutate(across('Var1', str_replace, "[.]", "z")) %>% 
  
  mutate(across('Var1', str_replace, "AzhaastiiHMM", "Azhaastii_HMM")) %>% 
  mutate(across('Var1', str_replace, "AzallaniiHMM", "Azallanii_HMM")) %>% 

  mutate(across('Var1', str_replace, "AzcockayneiBill2", "Azcockaynei_BillLee2")) %>% 
  mutate(across('Var1', str_replace, "AzpallidaBrokenF", "Azpallida_BrokenRiverF")) %>% 
  mutate(across('Var1', str_replace, "Azhooeri", "Azhookeri")) %>% 
  
  mutate(across('Var1', str_replace, "AK289484", "Azcolensoi_AK289484")) %>% 
  mutate(across('Var1', str_replace, "AK16796", "Azcolensoi_AK16796")) %>% 
  mutate(across('Var1', str_replace, "AK209018", "Azhookeri_AK209018")) %>% 
  mutate(across('Var1', str_replace, "AK351327", "Azhookeri_AK351327")) %>% 
  mutate(across('Var1', str_replace, "AK288199", "Azhookeri_AK288199")) %>% 
  
  mutate(across('Var1', str_replace, "AzcynopetalaWX4B", "Azcynopetala_WX4B"))%>% 
  mutate(across('Var1', str_replace, "AzcynopetalaWX4D", "Azcynopetala_WX4D"))%>% 
  mutate(across('Var1', str_replace, "AzcynopetalaWXA4A", "Azcynopetala_WX4A"))%>% 
  
  mutate(across('Var1', str_replace, "PeterFingerTips", "PeterFinger1"))%>% 
  mutate(across('Var1', str_replace, "PeterLinestone", "PeterFinger4"))%>% 
  mutate(across('Var1', str_replace, "CL1", "CaraLisa")) %>% 
  mutate(across('Var1', str_replace, "CL", "CaraLisa")) %>% 
  mutate(across('Var1', str_replace, "HMM720", "HMM720A")) %>% 
  mutate(across('Var1', str_replace, "HMM727B2", "HMM727B")) 




Azdensity <- data.frame(str_split_fixed(A.density3$Var1, "_", 4), A.density3$Freq) 


Azdensity2 <- aggregate(x=Azdensity$A.density3.Freq,
                     by=list(Azdensity$X1,Azdensity$X2),
                     FUN=mean)

sort(unique(substr(Azdensity2$Group.2, 1, nchar(Azdensity2$Group.2)-1)))

Azdensity2$accession <- substr(Azdensity2$Group.2, 1, nchar(Azdensity2$Group.2)-1)

Azdensity3 <- aggregate(x=Azdensity2$x,
                     by=list(Azdensity2$Group.1,Azdensity2$accession),
                     FUN=mean)

Azdensity4 <- aggregate(x=Azdensity3$x,
                        by=list(Azdensity3$Group.1),
                        FUN=mean)

colnames(Azdensity4) <- c("Table_Name", "Density")

Azdensity5 <- data.frame(merge(Azinfor, Azdensity4))


p <- ggplot(Azdensity, aes(x=X1, y=Azdensity$A.density3.Freq)) + 
  geom_violin()

p + geom_jitter(shape=16, position=position_jitter(0.2))

p <- ggplot(Azdensity2, aes(x=Azdensity2$Group.1, y=Azdensity2$x)) + 
  geom_violin()


##################################################################################################

A.size <- read.csv('Weixuan_AzorellaSize.csv', header = T)
A.size2 <- na.omit(data.frame(A.size$Label, A.size$Length))

A.size3 <- A.size2[which (A.size2$A.size.Length > 5),] %>% 
  mutate(across('A.size.Label', str_remove, '.jpg')) %>% 
  mutate(across('A.size.Label', str_remove, '.tif')) %>% 
  mutate(across('A.size.Label', str_replace, "[.]", "z")) %>% 
  mutate(across('A.size.Label', str_replace, "AzhaastiiHMM", "Azhaastii_HMM")) %>% 
  mutate(across('A.size.Label', str_replace, "AzallaniiHMM", "Azallanii_HMM")) %>% 
  mutate(across('A.size.Label', str_replace, "AzcockayneiBill2", "Azcockaynei_BillLee2")) %>% 
  mutate(across('A.size.Label', str_replace, "AzpallidaBrokenF", "Azpallida_BrokenRiverF")) %>% 
  mutate(across('A.size.Label', str_replace, "Azhooeri", "Azhookeri")) %>% 
  
  mutate(across('A.size.Label', str_replace, "AK289484", "Azcolensoi_AK289484")) %>% 
  mutate(across('A.size.Label', str_replace, "AK16796", "Azcolensoi_AK16796")) %>% 
  mutate(across('A.size.Label', str_replace, "AK209018", "Azhookeri_AK209018")) %>% 
  mutate(across('A.size.Label', str_replace, "AK351327", "Azhookeri_AK351327")) %>% 
  mutate(across('A.size.Label', str_replace, "AK288199", "Azhookeri_AK288199")) %>% 
  
  mutate(across('A.size.Label', str_replace, "AzcynopetalaWX4B", "Azcynopetala_WX4B"))%>% 
  mutate(across('A.size.Label', str_replace, "AzcynopetalaWX4D", "Azcynopetala_WX4D"))%>% 
  mutate(across('A.size.Label', str_replace, "AzcynopetalaWXA4A", "Azcynopetala_WX4A"))%>% 
  
  mutate(across('A.size.Label', str_replace, "PeterFingerTips", "PeterFinger1"))%>% 
  mutate(across('A.size.Label', str_replace, "PeterLinestone", "PeterFinger4"))%>% 
  mutate(across('A.size.Label', str_replace, "CL1", "CaraLisa")) %>% 
  mutate(across('A.size.Label', str_replace, "CL", "CaraLisa")) %>% 
  mutate(across('A.size.Label', str_replace, "HMM720", "HMM720A")) %>% 
  mutate(across('A.size.Label', str_replace, "HMM727B2", "HMM727B")) 





Azsize <- data.frame(str_split_fixed(A.size3$A.size.Label, "_", 4), A.size3$A.size.Length) 

sort(unique(substr(Azsize$X2, 1, nchar(Azsize$X2)-1)))
Azsize$accession <- substr(Azsize$X2, 1, nchar(Azsize$X2)-1)

Azsize2 <- aggregate(x=Azsize$A.size3.A.size.Length,
          by=list(Azsize$X1,Azsize$X2),
          FUN=mean)

Azsize3 <- aggregate(x=Azsize$A.size3.A.size.Length,
                     by=list(Azsize$X1,Azsize$accession),
                     FUN=mean)


Azsize3$sd <- aggregate(x=Azsize$A.size3.A.size.Length,
                     by=list(Azsize$X1,Azsize$accession),
                     FUN=sd)[,3]

colnames(Azsize3) <- c("Table_Name", "Accession","Guardcelllength", "SD")
Azsize3$Table_Name <- reorder (Azsize3$Table_Name,Azsize3$Guardcelllength)


Azsize4 <- aggregate(x=Azsize3$Guardcelllength,
                     by=list(Azsize3$Table_Name),
                     FUN=mean)

Azsize4$sd <- aggregate(x=Azsize3$SD,
                     by=list(Azsize3$Table_Name),
                     FUN=mean)[,2]

colnames(Azsize4) <- c("Table_Name", "Guardcelllength")

test <- merge(Azinfor, Azsize4)
test$halploid <- test$GenomeSize/test$PloidyLevel


test$Table_Name <- reorder(test$Table_Name,  test$Group)

write.csv(test, "test.csv")

Azstomatal.traits <- data.frame(merge(Azdensity5, Azsize4))

ggplot(test, aes(x = test$halploid, y = test$GenomeSize) ) +
  geom_point() +
  geom_smooth(method = "lm", alpha = 0.15, aes(fill = "blue"))


####################################################################################################
p <- ggplot(Azsize3, aes(x=Azsize3$Table_Name, y=Azsize3$Guardcelllength)) + 
  geom_violin()

p <- ggplot(Azsize, aes(x=Azsize$X1, y=Azsize$A.size3.A.size.Length)) + 
  geom_violin()
p
p + geom_jitter(shape=16, position=position_jitter(0.2))





colnames(Azsize)[1] <- c("Table_Name")
colnames(Azinfor)[8] <- c("Ploidy levels")

Azsize.infor <- merge(Azinfor, Azsize, by = "Table_Name")
Azsize.infor$Table_Name <- reorder (Azsize.infor$Table_Name, Azsize.infor$A.size3.A.size.Length)

cols <- c("?x" = "grey", "2x" = "#CC79A7", "4x" = "skyblue", "6x" = "seagreen3", "10x" = "yellow3")

p1 <- ggplot(Azsize.infor, aes(x=Azsize.infor$Table_Name, y=Azsize.infor$A.size3.A.size.Length, color=`Ploidy levels`)) + 
  geom_violin(width = 0.50, scale = "width", fill = NA) +
  geom_point(size = 0.8, alpha = 0.35,
             position = position_jitter(width = 0.14, height = 0, seed = 42)) +
  scale_color_manual(values=cols) +
  scale_x_discrete(labels = function(x) sub("^Az\\s*", "A. ", x)) +
  ylab(expression("Guard cell length (" * mu * "m)")) +
  
  theme(axis.title.x=element_blank(),
        #axis.ticks.x=element_blank(),
        axis.text.x = element_text(size = 13, colour = "black", angle = 0, hjust = 0.6),
        
        
        axis.line.x = element_line(colour = "grey50"),
        axis.line.y = element_line(colour = "grey50"),
        
        legend.position = c(0.05, 0.7),
        legend.key.size = unit(0.7, 'cm'),
        legend.title=element_text(size=12),
        legend.text=element_text(size= 12),
        legend.key = element_rect(colour = "transparent", fill = "white"),
        legend.background = element_rect(color = NA), 
        
        panel.background = element_rect(fill='transparent'),
        #plot.background = element_rect(fill='transparent', color=NA),
        #panel.grid.major = element_blank(),
        #panel.grid.minor = element_blank(),
        #legend.background = element_rect(fill='transparent'),
        
  ) 





colnames(Azsize2)[1] <- c("Table_Name")
Azsize.infor2 <- merge(Azinfor, Azsize2, by = "Table_Name")
Azsize.infor2$Table_Name <- reorder (Azsize.infor2$Table_Name, Azsize.infor2$x)

cols <- c("?x" = "grey", "2x" = "#CC79A7", "4x" = "skyblue", "6x" = "seagreen3", "10x" = "yellow3")

p2 <- ggplot(Azsize.infor2, aes(x=Azsize.infor2$Table_Name, y=Azsize.infor2$x, color=`Ploidy levels`)) + 
  geom_violin(width = 0.50, scale = "width", fill = NA) +
  geom_point(size = 0.8, alpha = 0.35,
             position = position_jitter(width = 0.14, height = 0, seed = 42)) +
  scale_color_manual(values=cols) +
  scale_x_discrete(labels = function(x) sub("^Az\\s*", "A. ", x)) +
  
  ylab(expression("Guard cell length (" * mu * "m)")) +
  
  theme(axis.title.x=element_blank(),
        axis.text.x = element_text(size = 13, colour = "black", angle = 0, hjust = 0.6),
        #axis.ticks.x=element_blank(),
        
        axis.line.x = element_line(colour = "grey50"),
        axis.line.y = element_line(colour = "grey50"),
        
        legend.position = c(0.05, 0.7),
        legend.key.size = unit(0.7, 'cm'),
        legend.title=element_text(size=12),
        legend.text=element_text(size= 12),
        legend.key = element_rect(colour = "transparent", fill = "white"),
        legend.background = element_rect(color = NA), 
        
        panel.background = element_rect(fill='transparent'),
      #plot.background = element_rect(fill='transparent', color=NA),
      #panel.grid.major = element_blank(),
      #panel.grid.minor = element_blank(),
      #legend.background = element_rect(fill='transparent'),

        ) 
  
p2
library(cowplot)

stomata_figure <- plot_grid(p1, p2, ncol = 1)
ggsave("FigS4_Azorella_stomata.pdf", stomata_figure, width = 17, height = 10)
ggsave("FigS4_Azorella_stomata.png", stomata_figure, width = 17, height = 10, dpi = 300)

##############################################################################

test <- unique(Azsize[c("X1", "X2", "accession")])

test2 <- data.frame(table(test$accession))

colnames(test2)[1] <- "accession"

test3 <- merge(test2, unique(Azsize[c("X1", "accession")]))

colnames(Azsize3)[2] <- "accession"

test4 <- merge(test3, Azsize3)

test4 <- merge(test4, Azinfor[,2:3])


write.csv(test4, file = "../../../../Weixuan_Thesis_Chapter4/02_HybPiperOutput/TableS3_Azsizecounted.csv", quote = F)


###############################################################################

#which(Azsize4$Table_Name != "Azhaastii")
head(Azsize4)

ggscatter(test, 
          x = "GenomeSize", y = "Guardcelllength", 
          add = "reg.line", conf.int = TRUE, 
          cor.coef = TRUE, cor.method = "pearson",
          xlab = "GenomeSize", ylab = "Guardcelllength") 

###################################################################################################

write.csv(Azdensity, file = "Azdensity.csv", quote = F)
write.csv(Azsize, file = "Azsize.csv", quote = F)

write.csv(Azstomatal.traits, file = "Azsizedensity.csv", quote = F)

#write.csv(unique(Azsize2$Group.1), file = "Az_tableinfor.csv", quote = F)
