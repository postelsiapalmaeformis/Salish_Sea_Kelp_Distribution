Data and code accompanying the publication: Environmental Influences on Species Distributions and Compositions in the Highly Diverse Kelp Forests of the Salish Sea.

Author Information:
Add after peer review

Point of Contact:
Add after peer review

Date of Collection/Creation: 2022-2024

Geographic location: Salish Sea ecoregion

Description:
This repository contains the code used to create species distribution models (SDMs) for the 9 most common taxa of large brown habitat forming macroalgae found in the Salish Sea ecoregion. It also includes the code used to generate occurrence datasets for these taxa from raw survey data and the code used to create environmental predictor layers from raw environmental datasets. Raw data that is publicly available is linked to in the data availability statement of the accompanying paper and appendices. Raw data that is not publicly available is included in some form here. This repository also contains the final set of environmental predictor layers generated for use in the described SDM framework, the final dataset of species occurrences used, and all of the final prediction outputs from generated SDMs. 

Sharing/Access Information:
When using data from this repository please cite the appropriate publication/DOI listed above.
Note that occurrence data from Desolation Sound has had its location information removed to respect First Nations data sovereignty. To request this information email the point of contact listed above.

Methodological Information:
See accompanying pdf files Appendix S1-S3.

File-specific Information:
The .Rmd file "Generating_Env_Layers" contains the code used to create and evaluate the final stack of environmental predictor layers used in SDMs
The .Rmd file "Generating_Kelp_Presence_Dataset" contains the code used to create the final dataset of presence locations for each species used in SDMs
The .Rmd file "Generating_Pseudoabsences" contains the code used to create pseudoabsence datasets for each species to be used in SDMs
The .Rmd file "Creating_Final_Figures" contains the code used to create the final figures included in the accompanying manuscript
The .Rmd file "Community_Analysis" contains the code used to create evaluate relationships between environmental predictor layers and stacked SDM outputs
All .R files titled "SS_SpeciesIDCode_Script" contain the code used to generate the final SDM outputs for the denoted species. Species ID codes can matched with scientific names in the manuscript Table 1 and Appendix S1.
The folder "Processed_Enviro_Data" contains the final raster stack of environmental layers used to produce SDMs and their outputs.
The folder "Processed_Kelp_Layers" contains spatial outputs of the SDMs for each kelp taxon. These are sorted into the subfolders: "Binary_Predictions" which contains spatial presence/absence predictions for each taxon; "Diversity_Summaries" which contains stacked spatial richness and morphological diversity predictions; "LO_Predictions" which contains spatial predictions of the likelihood of occurrence for each taxon; "Model_Residuals" which contains spatially aggregated model residuals for each taxon's SDM; "Overall_Uncertainty" which contains the uncertainty in spatial likelihood of occurrence predictions for all taxa; "Other_Uncertainty" which contains these spatial uncertainties broken down to  into their components representing the standard deviation between different ensemble members, CV-folds, and pseudo-absence datasets used in generating final likelihood of occurrence predictions; and "Prediction_Masks" which contains a spatial representation of how many predictors in each study grid cell are extrapolated beyond each taxon's training dataset range. 
The folder "Generated_Data" contains the .csv file "Kelp_Presence_BC_Final." This contains all of the kelp presence records used in the creation of SDMs. It also contains the sub-folders: "ES_datasets" which contains .csv files of the likelihood of occurrence estimates for each taxon generated using the evaluation strip method for creating predictor response curves; "Evaluation_datasets" which contains .csv files of the performance metrics of SDMs and null models generated for each pseudo-absence dataset; "Model_Metrics" which contains .csv files of the evaluation metrics for the final SDM for each taxon; "Predicition_datasets" which contains .csv files of the final dataset of presence/pseudo-absence data for each taxon alongside associated environmental predictors and model predictions for each; "RI_datasets" which contains .csv files of the mean, min, and max relative influence of each predictor within each taxon's SDMs; and "Threshold_datasets" which contains .csv files of the TSS and omission error associated with each possible likelihood of occurrence threshold for converting to binary predictions for each taxon. 