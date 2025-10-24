####Fungal dbRDA

#Libraries----
library(ggplot2)
library(vegan)
library(dplyr)
library(tidyr)

#Prep-----
#rarefied
its6.rarified.otu
otu.fun.rare
otutable.fun.rare
fun.rare.meta

#dbRDA----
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

##Dispersion----
set.seed(10)
disp.fun <- vegdist(otutable.fun.rare,
                    method="bray") #make a distance matrix of data
anova(betadisper(disp.fun,fun.rare.meta$Year)) #sig

#ggplot----
## Extract scores ----
scores.fun <- scores(cap.fun,display='site')
# Clean up scores
scores.fun <- cbind(as.data.frame(scores.fun),Sample=fun.rare.meta$Sample)
scores.fun$Sample_Year <- rownames(scores.fun)
scores.fun <- full_join(scores.fun,fun.rare.meta, by="Sample_Year")

##plot-----
gg.all <- ggplot(scores.fun,
                 aes(x=CAP1,y=CAP2,
                     color=Year))
gg.all+
  geom_point(data=scores.fun,size=2)+
  stat_ellipse()+
  ggtitle("Fungal Community")+
  xlab("CAP1 (4.29%)")+
  ylab("CAP2 (1.36%)")
ggsave("Figures/dbrda/fungal_dbrda_year.png",width=5,height=4.5)
