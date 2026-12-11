# ######################
# # Run code 
# ######################

BASE_DIR <- "your_directory"
setwd(paste0(BASE_DIR, "/scripts"))
######################
## First part - data import and preprocessing
# job: load_data

source("paths.R")
source("libraries.R")
source("functions.R")
source("plotting_parameters.R")
source("eifel_color_palettes.r")

# # # # Run before rarefaction
# # # # load pre-data
print("Loading pre-data...")
print("Running load_pre_data_16S_ASC.R...")
source("load_pre_data_16S_ASC.R") 
print("Running load_pre_data_16S_soil.R")
source("load_pre_data_16S_soil.R") 
print("Running load_pre_data_16S_flask.R")
source("load_pre_data_16S_flask.R") 
print("Running load_pre_data_16S_soil_7k.R")
source("load_pre_data_16S_soil_7k.R") 

# # # # # prepare a list of ASVs to exclude 
print("Preparing ASVs to exclude...")
print("Running ASVs2exclude_soil_16S.r") 
source("ASVs2exclude_soil_16S.r")
print("Running ASVs2exclude_flask.r")
source("ASVs2exclude_flask.r") 
# # # with supplementary plots showing abundances of the initial ASVs 
# # # at the beginning and later


# # # # Load data
print("Loading data...")
# # # soil experiment
print("Running load_data_16S_soil.R")
source("load_data_16S_soil.R") 

print("Running load_data_16S_soil_7k.R")
source("load_data_16S_soil_7k.R") 

print("Running load_data_ITS_soil.R")
source("load_data_ITS_soil.R") 

# Eifel data
print("Running load_data_16S_Eifel.R")
source("load_data_16S_Eifel.R") 

print("Running load_data_ITS_Eifel.R")
source("load_data_ITS_Eifel.R") 

print("Running load_data_16S_Eifel25.R")
source("load_data_16S_Eifel25.R") 

print("Running load_data_ITS_Eifel25.r")
source("load_data_ITS_Eifel25.r") 

# # # flask data
print("Running load_data_16S_flask.R")
source("load_data_16S_flask.R") 


# # ######################
# # # Second part - data cleaning


# # # # Prepare a list of common samples for Eifel natural samples and the soil experiment
print("Running soil_samples2exclude.R")
source("soil_samples2exclude.R") 

print("Running common_samples_Eifel.r")
source("common_samples_Eifel.r") 

# get minimal depths for rarefactions later
print("Running minimal_depths.R")
source("minimal_depths.R")
