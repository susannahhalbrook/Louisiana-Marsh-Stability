############## Final SEM Model

# Library-----
library(lavaan)
library(vegan)
library(dplyr)
library(stargazer)
library(semPlot)

# Approach-----
# setting all cov to 0 in the first model that I don't want to pop up later
# but if you cut all non sig variabels off the bat (after 1st full model), you end up with a SRMR that's bad (0.091)
# 1 step: cuting variables iwth biggest p values and any covariance that pops up

# Prep----
# full.cv was made in the data prep file
cv.sem <- full.cv[,c(4:24)]
cv.sem$Sample <- full.cv$Sample
cv.sem$Site <- full.cv$Site
cv.sem$Transect <- full.cv$Transect
#normality
mvnout <- mardia(cv.sem)
## Shapiro-Wilk Univariate normality test
mvnout
# all biotic variables are normal, but abiotic are not
mvnout$uv.shapiro

#It's because of the fresh vs brackish sites. Going to subset
hist(cv.sem$salt.mean)
hist(cv.sem$pH.mean)
hist(cv.sem$salt.Variability)
hist(cv.sem$pH.Variability)

# Standardizing-------
# Because some of the variables are orders of magnitude larger than the others, I need to standardize or else the model doesn't like it
#using the std.ov=T

cv.sem.stand<-apply(cv.sem,2,
                    function(x){(x-mean(x))/sd(x)
                    }
)
write.csv(cv.sem.stand,"data/sem.stand.csv")

# Check normality
hist(cv.sem.stand) # good


# model selection-------
h <- "
   fungal.richness ~ salt.mean + pH.mean + salt.Variability + pH.Variability + plant.richness
    
      bacterial.richness ~ salt.mean + pH.mean + salt.Variability + pH.Variability + plant.richness
    
     plant.richness ~ salt.mean + pH.mean + salt.Variability + pH.Variability 
      
      Fungal.Stability ~ salt.mean + pH.mean + salt.Variability + pH.Variability + fungal.richness + bacterial.richness + plant.richness + Plant.Stability
    
    Bacterial.Stability ~ salt.mean + pH.mean +salt.Variability + pH.Variability + bacterial.richness + fungal.richness + plant.richness + Plant.Stability 
    
    Plant.Stability ~ salt.mean + pH.mean + salt.Variability + pH.Variability + plant.richness
  
    fungal.richness ~~ bacterial.richness
    Fungal.Stability ~~ Bacterial.Stability
"
h.sem <- sem(h,data=cv.sem.stand)
summary(h.sem,fit.measures = TRUE, rsquare = TRUE)
full.model <- summary(h.sem,fit.measures = TRUE, rsquare = TRUE)
# DF: 2
# Chi sq: 0.438
# AIC: 906.7
# SRMS: 0.015

#cutting the largest p value from each regression
h2 <- "
   fungal.richness ~ salt.mean + pH.mean + pH.Variability + plant.richness
    
      bacterial.richness ~ pH.mean + salt.Variability + pH.Variability + plant.richness
    
     plant.richness ~ salt.mean + pH.mean + pH.Variability 
      
      Fungal.Stability ~ salt.mean + pH.mean + salt.Variability + pH.Variability + bacterial.richness + plant.richness + Plant.Stability
    
    Bacterial.Stability ~ salt.mean + pH.mean +salt.Variability + pH.Variability + bacterial.richness + fungal.richness + Plant.Stability 
    
    Plant.Stability ~ salt.mean + pH.mean + pH.Variability + plant.richness
  
    Fungal.Stability ~~ Bacterial.Stability
    fungal.richness ~~ 0*Fungal.Stability
    fungal.richness ~~ 0*Bacterial.Stability
    fungal.richness ~~ 0*Plant.Stability
    Fungal.Stability ~~ 0*Plant.Stability
    Bacterial.Stability ~~ 0*Plant.Stability
"
h2.sem <- sem(h2,data=cv.sem.stand)
anova(h.sem,h2.sem) # AIC improves by 13 points
summary(h2.sem,fit.measures = TRUE, rsquare = TRUE)
# DF: 9
# Chi sq: 0.987
# AIC: 893
# SRMS: 0.017

# cutting the 3 largest
h3 <- "
   fungal.richness ~ salt.mean + pH.mean + pH.Variability + plant.richness
    
      bacterial.richness ~ pH.mean + salt.Variability + pH.Variability + plant.richness
    
     plant.richness ~ salt.mean + pH.mean 
      
      Fungal.Stability ~ salt.mean + pH.mean + salt.Variability + pH.Variability + bacterial.richness + plant.richness + Plant.Stability
    
    Bacterial.Stability ~ salt.mean + pH.mean +salt.Variability + pH.Variability + bacterial.richness + Plant.Stability 
    
    Plant.Stability ~ salt.mean + pH.mean + pH.Variability
    Fungal.Stability ~~ Bacterial.Stability
    fungal.richness ~~ 0*Fungal.Stability
    fungal.richness ~~ 0*Bacterial.Stability
    fungal.richness ~~ 0*Plant.Stability
    Fungal.Stability ~~ 0*Plant.Stability
    Bacterial.Stability ~~ 0*Plant.Stability
"
h3.sem <- sem(h3,data=cv.sem.stand)
anova(h2.sem, h3.sem) # AIC improved by 5 points
summary(h3.sem,fit.measures = TRUE, rsquare = TRUE)
# DF: 12
# Chi sq: 0.995
# AIC: 888
# SRMS: 0.019

#cut the largest p only
h4 <- "
   fungal.richness ~ salt.mean + pH.mean + pH.Variability + plant.richness
    
      bacterial.richness ~ pH.mean + salt.Variability + pH.Variability + plant.richness
    
     plant.richness ~ salt.mean + pH.mean 
      
      Fungal.Stability ~ salt.mean + pH.mean + salt.Variability + pH.Variability + bacterial.richness + plant.richness + Plant.Stability
    
    Bacterial.Stability ~ salt.mean + pH.mean +salt.Variability + pH.Variability + bacterial.richness 
    
    Plant.Stability ~ salt.mean + pH.mean + pH.Variability
    Fungal.Stability ~~ Bacterial.Stability
    fungal.richness ~~ 0*Fungal.Stability
    fungal.richness ~~ 0*Bacterial.Stability
    fungal.richness ~~ 0*Plant.Stability
    Fungal.Stability ~~ 0*Plant.Stability
    Bacterial.Stability ~~ 0*Plant.Stability
"
h4.sem <- sem(h4,data=cv.sem.stand)
anova(h3.sem,h4.sem) # improves AIC by ~2
summary(h4.sem,fit.measures = TRUE, rsquare = TRUE)
# DF: 13
# Chi sq: 0.996
# AIC: 886
# SRMS: 0.022

#cut the largest p only
h5 <- "
   fungal.richness ~ salt.mean + pH.mean + pH.Variability + plant.richness
    
      bacterial.richness ~ pH.mean + salt.Variability + pH.Variability + plant.richness
    
     plant.richness ~ salt.mean + pH.mean 
      
      Fungal.Stability ~ salt.mean + pH.mean + salt.Variability + pH.Variability + bacterial.richness + plant.richness
    
    Bacterial.Stability ~ salt.mean + pH.mean +salt.Variability + pH.Variability + bacterial.richness 
    
    Plant.Stability ~ salt.mean + pH.mean + pH.Variability
    Fungal.Stability ~~ Bacterial.Stability
    fungal.richness ~~ 0*Fungal.Stability
    fungal.richness ~~ 0*Bacterial.Stability
    fungal.richness ~~ 0*Plant.Stability
    Fungal.Stability ~~ 0*Plant.Stability
    Bacterial.Stability ~~ 0*Plant.Stability
"
h5.sem <- sem(h5,data=cv.sem.stand)
anova(h4.sem,h5.sem) # improves AIC by less than 2 points, keeping this as final and stopping
summary(h5.sem,fit.measures = TRUE, rsquare = TRUE)
# DF: 14
# Chi sq: 0.997
# AIC: 884.6
# SRMS: 0.024

#cut the largest p only
h6 <- "
   fungal.richness ~ salt.mean + pH.mean + pH.Variability + plant.richness
    
      bacterial.richness ~ pH.mean + salt.Variability + pH.Variability + plant.richness
    
     plant.richness ~ salt.mean + pH.mean 
      
      Fungal.Stability ~ salt.mean + pH.mean + salt.Variability + bacterial.richness + plant.richness
    
    Bacterial.Stability ~ salt.mean + pH.mean +salt.Variability + pH.Variability + bacterial.richness 
    
    Plant.Stability ~ salt.mean + pH.mean + pH.Variability
    Fungal.Stability ~~ Bacterial.Stability
    fungal.richness ~~ 0*Fungal.Stability
    fungal.richness ~~ 0*Bacterial.Stability
    fungal.richness ~~ 0*Plant.Stability
    Fungal.Stability ~~ 0*Plant.Stability
    Bacterial.Stability ~~ 0*Plant.Stability
"
h6.sem <- sem(h6,data=cv.sem.stand)
anova(h5.sem,h6.sem) # improves AIC by <1 point
summary(h6.sem,fit.measures = TRUE, rsquare = TRUE)
# DF: 15
# Chi sq: 0.998
# AIC: 883.0
# SRMS: 0.025


######## h5 is the best #########

# Stargazer------
full.model <- summary(h.sem,fit.measures = TRUE, rsquare = TRUE)
stargazer(full.model$pe,type="text",
          summary=F,out="full.model.txt")

final.model <- summary(h5.sem,fit.measures = TRUE, rsquare = TRUE)
stargazer(final.model$pe,type="text",
          summary=F,out="final.model.txt")


# plot----

final.plot <- semPlotModel(h5.sem)

label.number <- c(1:10)
label.full <- c("Fungal\nRichness","Bacterial\nRichness", "Plant\nRichness","Fungal\nStability","Bacterial\nStability","Salt Mean","pH Mean","pH Var","Salt Var")
x = c(0,1,-1,0,1,-1,-0.3,0.3,1)
y = c(0,0,0,-1,-1,1,1,1,1)
layout = matrix(c(x, y), ncol=2)
curve.hyp <- c(0,0,0,0,0,0,-1.2,0,0,0,0,0,0,0,0)

semPaths(final.plot, "std",
         nodeLabels =label.number,
         #layout=layout,
         #curve=curve.hyp,
         fade = F, residuals = F,
         node.width=2,
         label.cex=1.6,
         label.prop=0.6, 
         edge.label.cex = 0.8,
         exoCov = F,
         edge.label.position=0.5)

## Edges: p<0.05---------
# these results will be slightly different from model bc they are standardize (see first function). I standardized my input data, so I don't need to standardize output
standardizedSolution(h5.sem) %>% 
  filter(!is.na(pvalue)) %>% # keep only actual estimates
  arrange(desc(pvalue)) %>% # arrange
  mutate_if("is.numeric","round",3) %>% # round
  select(-ci.lower,-ci.upper,-z) # cut extra info
# these values are not quite the same as the model, I can't figure out why. However, they are all correct for the model results except plant.stab ~ ph.mean, which is there as row 11 but needs to be cut

pvalue_cutoff <- 0.05

fullp.semplot <- semPlotModel(h5.sem)

# save a copy of the original, so we can compare it later and be sure we removed only what we intended to remove
original_Pars <- fullp.semplot@Pars

# Split paths into candidate edges for filtering and those to always keep
check_Pars <- fullp.semplot@Pars %>% 
  filter(!(edge %in% c("int","<->") | lhs == rhs)) # this is the list of paramater to sift thru
keep_Pars <- fullp.semplot@Pars %>% 
  filter(edge %in% c("int","<->") | lhs == rhs) # this is the list of paramater to keep as is
#check_Pars <- bind_rows(check_Pars,keep_Pars[1,])
#keep_Pars <- keep_Pars[-1,]

# Use raw (non-standardized) estimates and filter by significance
test_against <- parameterEstimates(h5.sem) %>% 
  filter(pvalue < pvalue_cutoff, rhs != lhs) # only directional paths
# this is keeping plant.stab ~ ph.mean, need to cut row 13

# Also check the reversed version for undirected comparison (if needed)
# for some reason, the rhs and lhs are reversed in the standardizedSolution() output, for some of the values

test_against_rev <- test_against %>% 
  rename(rhs2 = lhs, lhs = rhs) %>% # I'll have to reverse it myself, and test against both orders
  rename(rhs = rhs2)

# Keep only significant paths
checked_Pars <-
  check_Pars %>% 
  semi_join(test_against, by = c("lhs", "rhs")) %>% 
  bind_rows(check_Pars %>% 
              semi_join(test_against_rev, by = c("lhs", "rhs"))
  )

# Combine kept and filtered edges
fullp.semplot@Pars <- keep_Pars %>% bind_rows(checked_Pars)

# Show which edges were removed
anti_join(original_Pars,fullp.semplot@Pars)
# now it's correct


### Plot-----
label.number <- c(1:10)
label.hyp <- c("Fungal\nRichness","Bacterial\nRichness", "Plant\nRichness","Fungal\nStability","Bacterial\nStability","Plant\nStability","Salt Mean","pH Mean","pH Var","Salt Var")
x = c(0,1,-1,0,1,-1,-0.33,0.33,1)
y = c(0,0,0,-1,-1,1,1,1,1)
layout = matrix(c(x, y), ncol=2)
curve.hyp <- c(0,0,0,0,0,0,0,-1.25,0,0,0,0,0,0)

semPaths(fullp.semplot, "est", #plot unstandardized edge bc I standardized the input data. alt would be "std"
         nodeLabels =label.hyp,
         layout=layout,
         curve=curve.hyp,
         fade = F, residuals = F,
         node.width=2,
         label.cex=1.2,
         label.prop=0.6,
         edge.label.cex = 1.2,
         exoCov = F,
         mar = c(2.5,2.5,2.5,2.5),  # default is 3
         edge.label.position=0.5)

png(file = "Figures/SEM/final_sem.png",
    width = 1500, height = 1000,
    res=100)
semPaths(fullp.semplot, "est", 
         nodeLabels =label.hyp,
         layout=layout,
         curve=curve.hyp,
         fade = F, residuals = F,
         node.width=2,
         label.cex=1.6,
         label.prop=0.6,
         edge.label.cex = 1.1,
         exoCov = F,
         mar=c(3,2,2.5,2),
         edge.label.position=0.5)
text(0,-0.22,"rsq=0.624",#Fungal rich
     cex=1.6)
text(0,-1.22,"rsq=0.180",#Fungal stab
     cex=1.6)
text(1,-0.22,"rsq=0.327",#bacterial rich
     cex=1.6)
text(1,-1.22,"rsq=0.191",#bacterial stab
     cex=1.6)
text(-1,-0.22,"rsq=0.644",#plant rich
     cex=1.6)
dev.off()

# Full Model Plot-----
label.number <- c(1:10)
label.full <- c("Fungal\nRichness","Bacterial\nRichness", "Plant\nRichness","Fungal\nStability","Bacterial\nStability","Plant\nStability","Salt Mean","pH Mean","Salt Var","pH Var")
x.full = c(0,1,-1,0,1,-1,-1,-0.3,0.3,1)
y.full = c(0,0,0,-1,-1,-1,1,1,1,1)
layout.full = matrix(c(x.full, y.full), ncol=2)

png(file = "Figures/SEM/full_model.png",
    width = 1500, height = 1000,
    res=100)
semPaths(fullplot, 
         whatLabels = "omit",
         nodeLabels =label.full,
         layout=layout.full,
         #curve=curve.hyp,
         fade = F, residuals = F,
         node.width=2,
         label.cex=1.6,
         label.prop=0.6, 
         exoCov = F)
dev.off()


# Graphical Hyp------
graph.hyp <- semPlotModel(h.sem)

label.number <- c(1:10)
label.graph <- c("Fungal\nRichness","Bacterial\nRichness", "Plant\nRichness","Fungal\nStability","Bacterial\nStability","Plant\nStability","Salt Mean","pH Mean","Salt Var","pH Var")
x.graph = c(0,1,-1,0,1,-1,-1,-0.3,0.3,1)
y.graph = c(0,0,0,-1,-1,-1,1,1,1,1)
layout.graph = matrix(c(x.graph, y.graph), ncol=2)
curve.graph <- c(0,0,0,0,0,0,0,0,0,-1,0,0,0,0,0,-0.5,0.5,0,0,0,0,0,1,0,0,1,0,0,0,-1,-1,0,0,0.7,0,0,0,0,0)

png(file = "Figures/SEM/graphical_hyp.png",
    width = 1500, height = 1000,
    res=100)
semPaths(graph.hyp, "std",
         nodeLabels =label.graph,
         layout=layout.graph,
         curve=curve.graph,
         edge.color="darkgrey",
         whatLabels="omit",
         fade = F, residuals = F,
         node.width=2,
         weighted=F,
         edge.width=1.5,
         label.cex=1.6,
         label.prop=0.6, 
         exoCov = F)
dev.off()
