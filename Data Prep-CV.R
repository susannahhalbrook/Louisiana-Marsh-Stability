###### File Prep, CV


#Libraries-------
library(phyloseq)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tidyverse)
library(vegan)
library(plotrix)
library(nlme)
library(stargazer)

# Abiotic Variables--------
##Salt Mean-----
# use metadata file from any df
salt.means <- group_by(fun.rare.meta,Sample) %>% 
  summarise(mean=mean(Salinity), 
            se=std.error(Salinity),sd=sd(Salinity))
#add meta data by hand
write.csv(salt.means,"salt.means.csv")
salt.means <- read.csv("data/CV/salt/salt.means.csv")

##Salt CV-----
salt.means$CV <- salt.means$mean/salt.means$sd
salt.means$Variability <- salt.means$sd/salt.means$mean
salt.means <- salt.means[,c(1:4,9,10,5:8)]
salt.means$Transect <- factor(salt.means$Transect,levels=c("Native","Transition","Phragmites"))

##pH Mean--------
#meta data from its6 dataframe
pH.means <- as.data.frame(na.omit(fun.rare.meta[,c(1,2,3,8)]))
pH.means <- group_by(pH.means,Sample)%>%
  summarise(mean=mean(pH), se=std.error(pH),sd=sd(pH))
#add meta data by hand
write.csv(pH.means,"pH.means.csv")
pH.means <- read.csv("data/CV/salt/pH.means.csv")

##PH CV-----
pH.means$pH.CV <- pH.means$pH.mean/pH.means$pH.sd
pH.means$pH.Variability <- pH.means$pH.sd/pH.means$pH.mean
pH.means <- pH.means[,c(1:4,9,10,5:8)]
pH.means$Transect <- factor(pH.means$Transect,levels=c("Native","Transition","Phragmites"))

#Fungal Data---------
# need to calculate bray curtis dissimilarity
# Using Rel abund, not rarefied: otu.fun.relabun

# subset by site
fun.rare.pr <- subset.data.frame(otu.fun.relabun,otu.fun.relabun$SiteCode=="PR")
fun.rare.pr.otu <- fun.rare.pr[,-c(1:15)]

fun.rare.bb <- subset.data.frame(otu.fun.relabun,otu.fun.relabun$SiteCode=="BB")
fun.rare.bb.otu <- fun.rare.bb[,-c(1:15)]

fun.rare.bp <- subset.data.frame(otu.fun.relabun,otu.fun.relabun$SiteCode=="BP")
fun.rare.bp.otu <- fun.rare.bp[,-c(1:15)]

##Vegdist-----
# create bray curtis dissimilarity matrix per site to then find dissimilarity of each plot over time
braydiss.pr <- vegdist(fun.rare.pr.otu,method="bray")
braydiss.bb <- vegdist(fun.rare.bb.otu,method="bray")
braydiss.bp <- vegdist(fun.rare.bp.otu,method="bray")

braydiss.pr <- as.matrix(braydiss.pr)
braydiss.pr <- as.data.frame(braydiss.pr)
write.csv(braydiss.pr,"braydiss.pr.csv")

braydiss.bb <- as.matrix(braydiss.bb)
braydiss.bb <- as.data.frame(braydiss.bb)
write.csv(braydiss.bb,"braydiss.bb.csv")

braydiss.bp <- as.matrix(braydiss.bp)
braydiss.bp <- as.data.frame(braydiss.bp)
write.csv(braydiss.bp,"braydiss.bp.csv")

## Fungal  Diss df----
#I organized the matrices to compared each plot bw one year and the next (year labels on df refer to second year in comparison, ex- 2017-2018: "2018"). 

# get dissimilarity values per plot over time by hand in excel
# merge data per site into 1 df 
# How you copy diagonally in excel for a matrix: 
# =INDEX(C4:W4,,ROWS($4:4))
##### In this case, the data I am pulling from starts starts in column C, row 4 and goes through column W

# final excel file
fungi.bray.diss <- read.csv("data/CV/fungi/fungi.bray.diss.csv")

##Fungi Dissimilarity-------
fungi.bray.diss$Sample_Year <- str_c(fungi.bray.diss$Sample,'_',fungi.bray.diss$Year)
fungi.bray.diss <- fungi.bray.diss[,c(7,1:6)]

fungi.bray.means <- group_by(fungi.bray.diss,Sample) %>%
  summarise(mean=mean(BrayDiss),
            se=std.error(BrayDiss),
            sd=sd(BrayDiss))

#add meta data by hand
write.csv(fungi.bray.means,"data/CV/fungi.bray.means.csv")
fungi.bray.means <- read.csv("data/CV/fungi/fungi.bray.means.csv")

## Calculate CV-----
fungi.bray.means$CV <- fungi.bray.means$mean/fungi.bray.means$sd
fungi.bray.means$Variability <- fungi.bray.means$sd/fungi.bray.means$mean
fungi.bray.means <- fungi.bray.means[,c(1,5,6,7,2,3,4,8,9)]

#Plant Data-----
plant.otu <- read.csv("data/CV/veg/plantotu.csv")
colnames(plant.otu)[4] <- "Sample"
plant.otu$Sample_Year <- str_c(plant.otu$Sample,'_',plant.otu$Year)
plant.otu <- plant.otu[,c(4,1,70,2,3,5:68)] #remove Richness column
rownames(plant.otu) <- plant.otu$Sample_Year

##Subset by site
plantabun.pr <- subset.data.frame(plant.otu,plant.otu$Site=="Pearl River")
write.csv(plantabun.pr,"data/plant.otu.pr.csv")
plant.pr <- plant.pr[,-c(1:5)]

plantabun.bb <- subset.data.frame(plant.otu,plant.otu$Site=="Big Branch")
write.csv(plantabun.bb,"data/plant.otu.bb.csv")
plant.bb <- plant.bb[,-c(1:5)]

plantabun.bp <- subset.data.frame(plant.otu,plant.otu$Site=="Barataria")
write.csv(plantabun.bp,"data/plant.otu.bp.csv")
plant.bp <- plant.bp[,-c(1:5)]

##Vegdist-----
plant.pr <- vegdist(plant.pr,method="bray")
plant.bb <- vegdist(plant.bb,method="bray")
plant.bp <- vegdist(plant.bp,method="bray")

plant.pr <- as.matrix(plant.pr)
plant.pr <- as.data.frame(plant.pr)
write.csv(plant.pr,"plant.pr.csv")

plant.bb <- as.matrix(plant.bb)
plant.bb <- as.data.frame(plant.bb)
write.csv(plant.bb,"plant.bb.csv")

plant.bp <- as.matrix(plant.bp)
plant.bp <- as.data.frame(plant.bp)
write.csv(plant.bp,"plant.bp.csv")

## Plant Diss DF-----
plant.diss <- read.csv("data/CV/Veg/plantdiss.csv")

##Plant Dissimialarity means-------
plant.diss$Sample_Year <- str_c(plant.diss$Sample,'_',plant.diss$Year)
plant.diss <- plant.diss[,c(7,1:6)]

plant.diss.means <- group_by(plant.diss,Sample) %>%
  summarise(mean=mean(BrayDiss),
            se=std.error(BrayDiss),
            sd=sd(BrayDiss))

#add meta data by hand
write.csv(plant.diss.means,"data/CV/plant.diss.means.csv")
plant.diss.means <- read.csv("data/CV/Veg/plant.diss.means.csv")

##Caclulate CV-----
plant.diss.means$CV <- plant.diss.means$mean/plant.diss.means$sd
plant.diss.means$Variability <- plant.diss.means$sd/plant.diss.means$mean
plant.diss.means <- plant.diss.means[,c(1,5,6,7,2,3,4,8,9)]
# plant.diss.means$Transect <- factor(plant.diss.means$Transect,levels=c("Native","Transition","Phragmites"))

#Bacterial Date---------
#Rel abund, not rarefied

#subset by site
bac_pr <- subset.data.frame(otu.bac.relabun,otu.bac.relabun$SiteCode=="PR")
bac_pr.otu <- bac_pr[,-c(1:14)]

bac_bb <- subset.data.frame(otu.bac.relabun,otu.bac.relabun$SiteCode=="BB")
bac_bb.otu <- bac_bb[,-c(1:14)]

bac_bp <- subset.data.frame(otu.bac.relabun,otu.bac.relabun$SiteCode=="BP")
bac_bp.otu <- bac_bp[,-c(1:14)]

##Vegdist-----
bac_braydiss.pr <- vegdist(bac_pr.otu,method="bray")
bac_braydiss.bb <- vegdist(bac_bb.otu,method="bray")
bac_braydiss.bp <- vegdist(bac_bp.otu,method="bray")

bac_braydiss.pr <- as.matrix(bac_braydiss.pr)
bac_braydiss.pr <- as.data.frame(bac_braydiss.pr)
write.csv(bac_braydiss.pr,"bac_braydiss.pr.csv")

bac_braydiss.bb <- as.matrix(bac_braydiss.bb)
bac_braydiss.bb <- as.data.frame(bac_braydiss.bb)
write.csv(bac_braydiss.bb,"bac_braydiss.bb.csv")

bac_braydiss.bp <- as.matrix(bac_braydiss.bp)
bac_braydiss.bp <- as.data.frame(bac_braydiss.bp)
write.csv(bac_braydiss.bp,"bac_braydiss.bp.csv")

## Bac Diss df----
#I organized the matrices to compared each plot bw one year and the next (year labels on df refer to second year in comparison, ex- 2017-2018: "2018"). 
bac.bray.diss <- read.csv("data/CV/bac/bac_braydiss.csv")

#Bacterial Means-------
bac.bray.means <- group_by(bac.bray.diss,Plot) %>%
  summarise(mean=mean(BrayDiss),
            se=std.error(BrayDiss),
            sd=sd(BrayDiss))

#add meta data by hand
write.csv(bac.bray.means,"data/CV/bac/bac.bray.means.csv")
bac.bray.means <- read.csv("data/CV/bac/bac.bray.means.csv")

## Calcualte CV-----
bac.bray.means$CV <- bac.bray.means$mean/bac.bray.means$sd
bac.bray.means$Variability <- bac.bray.means$sd/bac.bray.means$mean
bac.bray.means <- bac.bray.means[,c(1,5,6,7,8,2,3,4,9,10)]
# bac.bray.means$Transect <- factor(bac.bray.means$Transect,levels=c("Native","Transition","Phragmites"))

#Total CV df-----
## Plant richness-------
plant.rich <- read.csv("data/PhragSurvey2017to2022.csv")
plant.rich <- plant.rich[,c(2:5,78)]
plant.rich <- subset(plant.rich,plant.rich$Site=="Pearl River"|
                       plant.rich$Site=="Big Branch"|
                       plant.rich$Site=="Barataria")
plant.rich <- group_by(plant.rich,Plot) %>% summarise(mean=mean(Richness))
colnames(plant.rich)[2] <- "Plant.Richness"
colnames(plant.rich)[1] <- "Sample"

colnames(salt.means)[2] <- "salt.mean"
colnames(salt.means)[3] <- "salt.se"
colnames(salt.means)[4] <- "salt.sd"
colnames(salt.means)[5] <- "salt.CV"
colnames(salt.means)[6] <- "salt.Variability"

colnames(plant.diss.means)[5] <- "plant.mean"
colnames(plant.diss.means)[6] <- "plant.se"
colnames(plant.diss.means)[7] <- "plant.sd"
colnames(plant.diss.means)[8] <- "plant.CV"
colnames(plant.diss.means)[9] <- "plant.Variability"

colnames(fungi.bray.means)[2] <- "fungal.mean"
colnames(fungi.bray.means)[6] <- "fungal.se"
colnames(fungi.bray.means)[7] <- "fungal.sd"
colnames(fungi.bray.means)[8] <- "fungal.CV"
colnames(fungi.bray.means)[9] <- "fungal.Variability"

colnames(bac.bray.means)[1] <- "Sample"
colnames(bac.bray.means)[6] <- "bacterial.mean"
colnames(bac.bray.means)[7] <- "bacterial.se"
colnames(bac.bray.means)[8] <- "bacterial.sd"
colnames(bac.bray.means)[9] <- "bacterial.CV"
colnames(bac.bray.means)[10] <- "bacterial.Variability"

fungi.merge <- fungi.bray.means[,c(1,2)]
plant.merge <- plant.diss.means[,c(1,5)]
salt.merge <- salt.means[,c(1,2,6)]
pH.merge <- pH.means[,c(1,2,6)]
bac.merge <- bac.bray.means[,c(1,6)]

full.cv <- merge(fungi.merge,plant.merge,by="Sample")
full.cv <- merge(full.cv,salt.merge,by="Sample")
full.cv <- merge(full.cv,pH.merge,by="Sample")
full.cv <- merge(full.cv,bac.merge,by="Sample")
full.cv <- merge(full.cv,plant.rich,bb="Sample")

rownames(full.cv) <- full.cv$Sample
full.cv <- full.cv
full.cv <- na.omit(full.cv)

write.csv(full.cv,"data/full.cv.csv")
# add meta data

full.cv <- read.csv("data/full.cv.csv")
full.cv <- full.cv[,c(1,13,14,2:12)]
rownames(full.cv) <- full.cv$Sample
full.cv <- na.omit(full.cv)

## Add Stability-----
full.cv$Fungal.Stability <- (1-full.cv$fungal.mean)
full.cv$Bacterial.Stability <- (1-full.cv$bacterial.mean)
full.cv$Plant.Stability <- (1-full.cv$plant.mean)
full.cv <- full.cv[,c(1,13,14,2:12,15,16,17)]
