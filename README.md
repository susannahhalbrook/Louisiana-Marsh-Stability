# Louisiana-Marsh-Stability
Analysis of soil fungal and bacterial communities from three Louisiana coastal marshes and the associated plant communities collected from 2017-2022.

Three coastal marshes were surveyed in the fall (Sep-Oct) of 2017-2022. At each site, 21 permanent 1x1m plots were establish. Each annual sampling included: a soil sample for fungal and bacterial sequencing, vegetation survey (survey of abundance and richness in the plot), water chemistry (soil pore water salinity and pH from 15cm depth), and water depth. 

Data Prep-CV: 
This R script calculates and prepares the variables necessary for the SEM model downstream. 
The base file for the meta data and abioitic variables is called “meta.df.csv”. It includes the following information (by column):
1. Sample number
2. Year of collection
3. Sample x year
4. two letter site code
5. Salinity classification of the site
6. Plant transect that the plot is part of
7. Soil pore water pH values at the plot-level
8. Soil pore water salinity values at the plot-level
9. Full site name
10. Site x year

The biotic variables (CV for fungi, bacteria, and plants) are based on first calculating bray curtis dissimilarity from the following 3 dataframes: otu.fun.relabun.RDS, otu.bac.relabun.RDS, plantotu.csv. The fungal and bacteria .RDS files are full ASV tables with meta data, including sample number, year, site, salinity classification, plant transect, and abiotic variables at the plot level (DO, pH, salinity (ppt), water depth (mm), aboveground biomass (g), and litter biomass (g)). 
The result of this script is the creation of the full CV dataframe, which is also provided and labeled as “full.cv.csv”. This file includes all the variables necessary for the SEM model:
1. Sample number 
2. Site
3. Plant transect
4. Fungal mean (dissimilarity)
5. Plant mean (dissimilarity)
6. Salt mean (ppt)
7. Salt variability
8. pH mean
9. pH variability
10. Bacterial mean (dissimilarity)
11. Fungal richness
12. Bacterial richness
13. Fungal stability
14. Bacterial stability
15. Plant stability
16. Plant richness

Final SEM:
This script shows the full SEM model, the backwards selection process, final model selection, and plotting. The script is based on the data frame “full.cv”, which was produced in the Data Prep-CV script.

Final Correlations and Regression:
This script calculates correlations between variables and runs regression on various variable combinations. This script is based on the data frame “full.cv”, which was produced in the Data Prep-CV script. 

Supplement:
This script provides the code of all analysis and figures in the supplement. For the correlations, the code is based on the data frame “full.cv”, which was produced in the Data Prep-CV scrip.
The full and final SEM models uses two data frames that were produced in the Final SEM script as part of the SEM analysis: h.sem and h5.sem.
The PERMANOVAs and ordinations of the biotic communities are based on ASV tables and meta data files. with the following file names: otu.fun.rare.RDS, fun.rare.meta, otutable.bac.rare.RDS, bac.rare.meta, plantotu.csv, and plant_meta
<img width="468" height="662" alt="image" src="https://github.com/user-attachments/assets/070c85ac-ae31-4a0f-9377-91e065161101" />
