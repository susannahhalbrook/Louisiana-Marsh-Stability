#### Phrag Bacterial dbRDA

#Libraries----
library(ggplot2)
library(vegan)
library(dplyr)
library(tidyr)

#Prep-----
#rarefied
otu.ba.rare
otutable.bac.rare
bac.rare.meta
bac.rare.meta$Year <- as.factor(bac.rare.meta$Year)

#dbRDA----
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

##Dispersion----
set.seed(10)
disp.bac <- vegdist(otutable.bac.rare,
                    method="bray")
anova(betadisper(disp.bac,bac.rare.meta$Year))

anova(betadisper(disp.bac,bac.rare.meta$Site))
anova(betadisper(disp.bac,bac.rare.meta$Site_Year)) 

#ggplot----
## Extract scores ----
scores.bac <- scores(cap.bac,display='site')
# Clean up scores
scores.bac <- cbind(as.data.frame(scores.bac),Sample_Year=bac.rare.meta$Sample_Year)
scores.bac <- full_join(scores.bac,bac.rare.meta,by="Sample_Year")

##plot-----
gg.all <- ggplot(scores.bac,
                 aes(x=CAP1,y=CAP2,
                     color=Year))
gg.all+
  geom_point(data=scores.bac,size=2)+
  stat_ellipse()+
  ggtitle("Bacterial Community")+
  xlab("CAP1 (5.44%)")+
  ylab("CAP2 (1.12%)")
ggsave("Figures/dbrda/bacterial_dbrda_year.png",width=5,height=4.5)
