#### Plant dbRDA

#Libraries----
library(ggplot2)
library(vegan)
library(dplyr)
library(tidyr)

#Prep-----
plant.otu <- read.csv("data/CV/veg/plantotu.csv")
colnames(plant.otu)[4] <- "Sample"
plant.otu$Sample_Year <- paste(plant.otu$Sample,plant.otu$Year,sep="_")
rownames(plant.otu) <- plant.otu$Sample_Year
plant.otu$Transect_Year <- paste(plant.otu$Transect,plant.otu$Year,sep="_")
plant.otu$Site_Year <- paste(plant.otu$Site,plant.otu$Year,sep="_")
plant.otu$Site_Transect <- paste(plant.otu$Site,plant.otu$Transect,sep="_")

#dbRDA----
set.seed(10)
dbrda.plant <- adonis2(plantotu ~ Year, 
                       distance="bray",
                       strata=plant_meta$Site,
                       data = plant_meta)
dbrda.plant

#Disp-----
set.seed(10)
disp.plant <- vegdist(plantotu,
                      method="bray") #make a distance matrix of data
anova(betadisper(disp.plant,plant_meta$Year))

anova(betadisper(disp.plant,plant_meta$Site))
anova(betadisper(disp.plant,plant_meta$Site_Year)) 

#ggplot----
## Extract scores ----
scores.plant <- scores(cap.plant,display='site')
# Clean up scores
scores.plant <- cbind(as.data.frame(scores.plant),Sample_Year=plant_meta$Sample_Year)
scores.plant <- full_join(scores.plant,plant_meta,by="Sample_Year")

##plot-----
gg.all <- ggplot(scores.plant,
                 aes(x=CAP1,y=CAP2,
                     color=Year))
gg.all+
  geom_point(data=scores.plant,size=2)+
  stat_ellipse()+
  ggtitle("Plant Community")+
  xlab("CAP1 (1.88%)")+
  ylab("CAP2 (1.44%)")
ggsave("Figures/dbrda/plant_dbrda_year.png",width=5,height=4.5)

