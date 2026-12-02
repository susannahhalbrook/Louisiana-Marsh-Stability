############ Supplemental Stats and Figures

# Libraries------
library(ggplot2)
library(nlme)
library(cowplot)
library(stargazer)

# Correlations------

# Prep
cv.sem <- full.cv[,c(4:24)]
cv.sem$Sample <- full.cv$Sample
cv.sem$Site <- full.cv$Site
cv.sem$Transect <- full.cv$Transect
cv.sem$Site <- factor(cv.sem$Site,levels=c("Barataria","Pearl River","Big Branch"))

# salt
cor.test(cv.sem$salt.mean,cv.sem$salt.Variability,method='pearson')
# pH
cor.test(cv.sem$pH.mean,cv.sem$pH.Variability,method='pearson')
# salt.mean-ph.mean
cor.test(cv.sem$salt.mean,cv.sem$pH.mean,method='pearson') # wow 
# salt.var-ph.var
cor.test(cv.sem$salt.Variability,cv.sem$pH.Variability,method='pearson')

##Salinity------
salt <- gls(salt.mean~salt.Variability,
            data=cv.sem)
summary(salt) #not correlated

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
#ggsave("Figures/Linear Regressions/salt_mean x var.png",width=5,height=4.5)

## pH-------
ph <- gls(pH.mean~pH.Variability,
          data=cv.sem)
summary(ph) #weakly correlated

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
#ggsave("Figures/Linear Regressions/pH_mean x var.png",width=5,height=4.5)

##Mean------
means <- gls(salt.mean~pH.mean,
             data=cv.sem)
summary(means) #not correlated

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
#ggsave("Figures/Linear Regressions/salt_mean x var.png",width=5,height=4.5)

## Vars-------
vars <- gls(salt.Variability~pH.Variability,
            data=cv.sem)
summary(vars) #weakly correlated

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
#ggsave("Figures/Linear Regressions/pH_mean x var.png",width=5,height=4.5)

## cross plots-----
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
ggsave("Figures/cor_regressions.png",width = 8,height=7)

# SEM Model tables------
full.model <- summary(h.sem,fit.measures = TRUE, rsquare = TRUE)
stargazer(full.model$pe,type="text",
          summary=F,out="full.model.txt")

final.model <- summary(h5.sem,fit.measures = TRUE, rsquare = TRUE)
stargazer(final.model$pe,type="text",
          summary=F,out="final.model.txt")

#dbrdas-----
## Fungi----
#rarefied
its6.rarified.otu
otu.fun.rare
otutable.fun.rare
fun.rare.meta

#######dbRDA
set.seed(10)
dbrda.fun <- adonis2(otutable.fun.rare~Year,
                     strata=fun.rare.meta$Site,
                     distance="bray",
                     data=fun.rare.meta)
dbrda.fun
#all significant

cap.fun <- capscale(otutable.fun.rare~Year+Condition(Site),
                    distance="bray",
                    data=fun.rare.meta)

###Dispersion----
set.seed(10)
disp.fun <- vegdist(otutable.fun.rare,
                    method="bray") #make a distance matrix of data
anova(betadisper(disp.fun,fun.rare.meta$Year)) #sig

###Plot----
## Extract scores
scores.fun <- scores(cap.fun,display='site')
# Clean up scores
scores.fun <- cbind(as.data.frame(scores.fun),Sample=fun.rare.meta$Sample)
scores.fun$Sample_Year <- rownames(scores.fun)
scores.fun <- full_join(scores.fun,fun.rare.meta, by="Sample_Year")

gg.all.fun <- ggplot(scores.fun,
                     aes(x=CAP1,y=CAP2,
                         color=Year))
db.fun.plot <- gg.all.fun+
  geom_point(data=scores.fun,size=2)+
  stat_ellipse()+
  ggtitle("Fungal Community")+
  xlab("CAP1 (4.29%)")+
  ylab("CAP2 (1.36%)")+
  theme(legend.position="none")

##Bacteria-----
#rarefied
otu.ba.rare
otutable.bac.rare
bac.rare.meta
bac.rare.meta$Year <- as.factor(bac.rare.meta$Year)

###dbRDA----
set.seed(10)
dbrda.bac <- adonis2(otutable.bac.rare~Year,
                     strata=bac.rare.meta$Site,
                     distance="bray",
                     data=bac.rare.meta)
dbrda.bac
#all significant
cap.bac <- capscale(otutable.bac.rare~Year+Condition(Site),
                    distance="bray",
                    data=bac.rare.meta)

cap.bac2 <- capscale(otutable.bac.rare~Site,
                     distance="bray",
                     data=bac.rare.meta)

###Dispersion----
set.seed(10)
disp.bac <- vegdist(otutable.bac.rare,
                    method="bray")
anova(betadisper(disp.bac,bac.rare.meta$Year))

anova(betadisper(disp.bac,bac.rare.meta$Site))
anova(betadisper(disp.bac,bac.rare.meta$Site_Year)) 

###Plot----
## Extract scores
scores.bac <- scores(cap.bac,display='site')
# Clean up scores
scores.bac <- cbind(as.data.frame(scores.bac),Sample_Year=bac.rare.meta$Sample_Year)
scores.bac <- full_join(scores.bac,bac.rare.meta,by="Sample_Year")

gg.all.bac <- ggplot(scores.bac,
                     aes(x=CAP1,y=CAP2,
                         color=Year))
db.bac.plot <- gg.all.bac+
  geom_point(data=scores.bac,size=2)+
  stat_ellipse()+
  ggtitle("Bacterial Community")+
  xlab("CAP1 (5.44%)")+
  ylab("CAP2 (1.12%)")+
  theme(legend.position="none")

##Plant-----
plant.otu <- read.csv("plantotu.csv")
colnames(plant.otu)[4] <- "Sample"
plant.otu$Sample_Year <- paste(plant.otu$Sample,plant.otu$Year,sep="_")
rownames(plant.otu) <- plant.otu$Sample_Year
plant.otu$Transect_Year <- paste(plant.otu$Transect,plant.otu$Year,sep="_")
plant.otu$Site_Year <- paste(plant.otu$Site,plant.otu$Year,sep="_")
plant.otu$Site_Transect <- paste(plant.otu$Site,plant.otu$Transect,sep="_")

set.seed(10)
dbrda.plant <- adonis2(plantotu ~ Year, 
                       distance="bray",
                       strata=plant_meta$Site,
                       data = plant_meta)
dbrda.plant

###Dispersion-----
set.seed(10)
disp.plant <- vegdist(plantotu,
                      method="bray") #make a distance matrix of data
anova(betadisper(disp.plant,plant_meta$Year))

anova(betadisper(disp.plant,plant_meta$Site))
anova(betadisper(disp.plant,plant_meta$Site_Year)) 

###Plot----
## Extract scores
scores.plant <- scores(cap.plant,display='site')
# Clean up scores
scores.plant <- cbind(as.data.frame(scores.plant),Sample_Year=plant_meta$Sample_Year)
scores.plant <- full_join(scores.plant,plant_meta,by="Sample_Year")

gg.all.plant <- ggplot(scores.plant,
                       aes(x=CAP1,y=CAP2,
                           color=Year))
db.plant.plot <- gg.all.plant+
  geom_point(data=scores.plant,size=2)+
  stat_ellipse()+
  ggtitle("Plant Community")+
  xlab("CAP1 (1.88%)")+
  ylab("CAP2 (1.44%)")+
  theme(legend.position="none")

# cowplot-----
db.legend <- cowplot::get_legend(db.fun.plot +
                                   theme(legend.position = "right",
                                         legend.text=element_text(size=10),
                                         legend.title=element_text(size=14)))

plot_grid(db.fun.plot,db.bac.plot,db.plant.plot,
          labels = c("A",'B','C'),
          label_size=12,
          ncol=2,
          db.legend)
ggsave("Figures/dbrdas.png",width = 8,height=7,dpi=400)
