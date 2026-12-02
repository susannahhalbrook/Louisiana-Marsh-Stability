######## Correlations and Regressions ########

# Libraries-----
library(nlme)
library(ggplot2)
library(cowplot)
library(gridGraphics)

# Prep-----
# full.cv was made at the end of Data Prep-CV.R
full.cv <- read.csv
cv.sem <- full.cv[,c(4:24)]
cv.sem$Sample <- full.cv$Sample
cv.sem$Site <- full.cv$Site
cv.sem$Transect <- full.cv$Transect
cv.sem$Site <- factor(cv.sem$Site,levels=c("Barataria","Pearl River","Big Branch"))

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
  geom_point(aes(shape=Site),size=1.2)+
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
  geom_point(aes(shape=Site),size=1.2)+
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
  geom_point(aes(shape=Site),size=1.2)+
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
  geom_point(aes(shape=Site),size=1.2)+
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
  geom_point(aes(shape=Site),size=1.2)+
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
  geom_point(aes(shape=Site),size=1.2)+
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
ggsave("cor.regression.png",width=8,height=8,dpi=400,bg="white")


#Regression Plots----
#Because not all individual regressions were significant, I'm adding the standard effect size and the p value from the SEM to the individual regression figures instead of showing the results for the individual regression models.

cv.sem$Site <- factor(cv.sem$Site,
                      levels=c("Barataria","Pearl River","Big Branch"))

reg1.gls <- gls(Bacterial.Stability~pH.mean,
                data=cv.sem)
summary(reg1.gls) #not correlated
anova(reg1.gls)

reg1 <- ggplot(data=cv.sem,aes(x=pH.mean,y=Bacterial.Stability,color=Site))+
  geom_point(size=1.2,aes(shape=Site))+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  xlab("Mean pH")+
  ylab("Bacterial Stability")+
  annotate("text",x=6.35,y=0.52,
           label="atop(beta==-0.286,p==0.031)",
           parse=TRUE,
           size=3)+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg2 <- ggplot(data=cv.sem,aes(x=salt.Variability,y=Fungal.Stability,color=Site))+
  geom_point(size=1.2,aes(shape=Site))+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Salinity Variability")+
  ylab("Fungal Stability")+
  annotate("text",x=0.6,y=0.43,
           label="atop(beta==-0.251,p==0.041)",
           parse=TRUE,
           size=3)+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg3 <- ggplot(data=cv.sem,aes(x=salt.mean,y=fungal.richness,color=Site ))+
  geom_point(aes(shape=Site),size=1.2)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Mean Salinity")+
  ylab("Fungal Richness")+
  annotate("text",x=4.2,y=555,
           label="atop(beta==-0.914,p<0.001)",
           parse=TRUE,
           size=3)+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg4 <- ggplot(data=cv.sem,aes(x=pH.mean,y=bacterial.richness,color=Site))+
  geom_point(aes(shape=Site),size=1.2)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  xlab("Mean pH")+
  ylab("Bacterial Richness")+
  annotate("text",x=6.35,y=1585,
           label="atop(beta==0.353,p==0.003)",
           parse=TRUE,
           size=3)+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg5 <- ggplot(data=cv.sem,aes(x=pH.mean,y=fungal.richness,color=Site))+
  geom_point(aes(shape=Site),size=1.2)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Mean pH")+
  ylab("Fungal Richness")+
  annotate("text",x=6.35,y=555,
           label="atop(beta==0.367,p<0.001)",
           parse=TRUE,
           size=3)+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg6 <- ggplot(data=cv.sem,aes(x=bacterial.richness,y=Bacterial.Stability))+
  geom_point(aes(color=Site),size=1.2)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00"
  ))+
  xlab("Bacterial Richness")+
  ylab("Bacterial Stability")+
  annotate("text",x=1500,y=0.52,
           label="atop(beta==0.275,p==0.040)",
           parse=TRUE,
           size=3)+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg7 <- ggplot(data=cv.sem,aes(x=plant.richness,y=bacterial.richness,color=Site))+
  geom_point(aes(shape=Site),size=1.2)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Plant Richness")+
  ylab("Bacterial Richness")+
  annotate("text",x=6.5,y=1585,
           label="atop(beta==0.457,p<0.001)",
           parse=TRUE,
           size=3)+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

reg8 <- ggplot(data=cv.sem,aes(x=Fungal.Stability,y=Bacterial.Stability,color=Site))+
  geom_point(aes(shape=Site),size=1.2)+
  geom_smooth(method='lm', formula= y~x,
              color="black")+
  scale_color_manual(values = c(
    "#5566BB", 
    "#009373",
    "#d55e00" 
  ))+
  xlab("Fungal Stability")+
  ylab("Bacterial Stability")+
  annotate("text",x=0.38,y=0.53,
           label="atop(beta==0.243,p==0.025)",
           parse=TRUE,
           size=3)+
  theme(legend.position="none",
        axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10))

## Cowplot-------
legend <- cowplot::get_legend(reg1+theme(legend.position = "right",legend.text=element_text(size=10),legend.title=element_text(size=14)))

plot_grid(reg1,reg2,reg3,reg4,reg5,reg6,reg7,reg8,
          labels = c("A",'B','C','D','E','F','G','H'),
          label_size=12,
          ncol=3,
          legend)
ggsave("regression.cowplot.png",width=6,height=8,dpi=400,bg="white")

# Regression Stats----
cv.reg <- as.data.frame(cv.sem.stand)

bac.ph.gls <- gls(Bacterial.Stability~pH.mean,
                  method="REML",
                  data=cv.reg)
anova(bac.ph.gls)
#p= 0.075 ns

fun.saltvar.gls <- gls(Fungal.Stability~salt.Variability,
                       method="REML",
                       data=cv.reg)
anova(fun.saltvar.gls)
#p= 0.023

fun.saltmean.gls <- gls(fungal.richness~salt.mean,
                        method="REML",
                        data=cv.reg)
anova(fun.saltmean.gls)
# p< 0.0001

bac.phmean.gls <- gls(bacterial.richness~pH.mean,
                      method="REML",
                      data=cv.reg)
anova(bac.phmean.gls)
# p= 0.348 ns

fun.phmean.gls <- gls(fungal.richness~pH.mean,
                      method="REML",
                      data=cv.reg)
anova(fun.phmean.gls)
# p= 0.150 ns

bac.bac.gls <- gls(Bacterial.Stability~bacterial.richness,
                   method="REML",
                   data=cv.reg)
anova(bac.bac.gls)
# p= 0.0624 close

bac.plant.gls <- gls(bacterial.richness~plant.richness,
                     method="REML",
                     data=cv.reg)
anova(bac.plant.gls)
# p= 0.006

bacstab.plant.gls <- gls(Bacterial.Stability~plant.richness,
                         method="REML",
                         data=cv.reg)
anova(bacstab.plant.gls)
# p= 0.0167

bacstab.fun.gls <- gls(Bacterial.Stability~Fungal.Stability,
                       method="REML",
                       data=cv.reg)
anova(bacstab.fun.gls)
# p= 0.0752 ns
