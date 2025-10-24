######## Correlations and Regressions ########

# Libraries-----
library(nlme)
library(ggplot2)
library(cowplot)
library(gridGraphics)

# Read.me-----
# dataframe "cv.sem" is a clean version of "full.cv" produced in the "data prep" file
cv.sem <- full.cv[,c(4:24)]
cv.sem$Sample <- full.cv$Sample
cv.sem$Site <- full.cv$Site
cv.sem$Transect <- full.cv$Transect

# Correlations-------
# salt
cor.test(cv.sem$salt.mean,cv.sem$salt.Variability,method='pearson')

# pH
cor.test(cv.sem$pH.mean,cv.sem$pH.Variability,method='pearson')

# salt.mean-ph.mean
cor.test(cv.sem$salt.mean,cv.sem$pH.mean,method='pearson')

# salt.var-ph.var
cor.test(cv.sem$salt.Variability,cv.sem$pH.Variability,method='pearson')

# salt.mean-ph.var
cor.test(cv.sem$salt.mean,cv.sem$pH.Variability,method='pearson')

# salt.var-ph.mean
cor.test(cv.sem$salt.Variability,cv.sem$pH.mean,method='pearson')

## Figures --------

##Salinity
salt <- gls(salt.mean~salt.Variability,
            data=cv.sem)
summary(salt)

cor1 <- ggplot(data=cv.sem,aes(x=salt.mean,y=salt.Variability,color=Site))+
  geom_point(size=1)+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  theme(legend.position="none",
        axis.text=element_text(size=10),
        axis.title=element_text(size=11))+
  xlab("Mean Salintiy (ppt)")+
  ylab("Salintiy Variability (CV)")

## pH
ph <- gls(pH.mean~pH.Variability,
          data=cv.sem)
summary(ph)

cor2 <- ggplot(data=cv.sem,aes(x=pH.mean,y=pH.Variability,color=Site))+
  geom_point(size=1)+
  geom_smooth(method='lm', formula= y~x,
              color="grey40")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  theme(axis.text=element_text(size=10),
        axis.title=element_text(size=11),
        legend.text=element_text(size=10),
        legend.title=element_text(size=11))+
  xlab("Mean pH ")+
  ylab("pH Variability (CV)")

##Means
means <- gls(salt.mean~pH.mean,
             data=cv.sem)
summary(means)

cor3<- ggplot(data=cv.sem,aes(x=salt.mean,y=pH.mean,color=Site))+
  geom_point(size=1)+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  theme(legend.position="none",
        axis.text=element_text(size=10),
        axis.title=element_text(size=11))+
  xlab("Mean Salintiy (ppt)")+
  ylab("Mean pH")

## Vars
vars <- gls(salt.Variability~pH.Variability,
            data=cv.sem)
summary(vars) 

cor4 <- ggplot(data=cv.sem,aes(x=salt.Variability,y=pH.Variability,color=Site))+
  geom_point(size=1)+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  theme(axis.text=element_text(size=10),
        axis.title=element_text(size=11),
        legend.text=element_text(size=10),
        legend.title=element_text(size=11))+
  xlab("Salinity Variability (CV) ")+
  ylab("pH Variability (CV)")

## cross plots
cor5<- ggplot(data=cv.sem,aes(x=salt.mean,y=pH.Variability,color=Site))+
  geom_point(size=1)+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  theme(legend.position="none",
        axis.text=element_text(size=10),
        axis.title=element_text(size=11))+
  xlab("Mean Salintiy (ppt)")+
  ylab("pH Variability (CV)")

cor6 <- ggplot(data=cv.sem,aes(x=pH.mean,y=salt.Variability,color=Site))+
  geom_point(size=1)+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  theme(axis.text=element_text(size=10),
        axis.title=element_text(size=11),
        legend.text=element_text(size=10),
        legend.title=element_text(size=11))+
  xlab("pH Means ")+
  ylab("Salt Variability (CV)")

## Cowplot------
plot_grid(cor1,cor2,cor3,cor4,cor5,cor6,
          labels = c("A",'B','C','D','E','F'),
          label_size=12,
          ncol=2,
          rel_widths=c(1.5,2))

#Regressions----
cv.sem$Site <- factor(cv.sem$Site,
                      levels=c("Barataria","Pearl River","Big Branch"))

reg1 <- ggplot(data=cv.sem,aes(x=pH.mean,y=Bacterial.Stability,color=Site))+
  geom_point(size=1)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  xlab("Mean pH")+
  ylab("Bacterial Stability")+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg2 <-ggplot(data=cv.sem,aes(x=salt.Variability,y=Fungal.Stability,color=Site))+
  geom_point(size=1)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Salinity Variability")+
  ylab("Fungal Stability")+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg3 <- ggplot(data=cv.sem,aes(x=pH.mean,y=bacterial.richness))+
  geom_point(aes(color=Site),size=1)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  xlab("Mean pH")+
  ylab("Bacterial Richness")+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg4 <- ggplot(data=cv.sem,aes(x=salt.mean,y=fungal.richness))+
geom_point(aes(color=Site),size=1)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Mean Salinity")+
  ylab("Fungal Richness")+
  theme(axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg5 <- ggplot(data=cv.sem,aes(x=pH.mean,y=fungal.richness))+
geom_point(aes(color=Site),size=1)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Mean pH")+
  ylab("Fungal Richness")+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg6 <- ggplot(data=cv.sem,aes(x=bacterial.richness,y=Bacterial.Stability))+
  geom_point(aes(color=Site),size=1)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  xlab("Bacterial Richness")+
  ylab("Bacterial Stability")+
  theme(axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg7 <- ggplot(data=cv.sem,aes(x=plant.richness,y=bacterial.richness,color=Site))+
  geom_point(size=1)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Plant Richness")+
  ylab("Bacterial Richness")+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg8 <- ggplot(data=cv.sem,aes(x=plant.richness,y=Bacterial.Stability,color=Site))+
  geom_point(size=1)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Plant Richness")+
  ylab("Bacterial Stability")+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg9 <- ggplot(data=cv.sem,aes(x=Fungal.Stability,y=Bacterial.Stability,color=Site))+
  geom_point(size=1)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Fungal Stability")+
  ylab("Bacterial Stability")+
  theme(axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

## Cowplot-------
plot_grid(reg1,reg2,reg3,reg4,reg5,reg6,reg7,reg8,reg9,
          labels = c("A",'B','C','D','E','F','G','H','I'),
          label_size=12,
          ncol=3,rel_widths=c(1.5,1.5,2.25))

