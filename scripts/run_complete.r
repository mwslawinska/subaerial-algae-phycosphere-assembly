# ######################
# # Run code 
# ######################

setwd("/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/scripts")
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
print("Running load_data_16S_soil_7k.R")
source("load_data_16S_soil_7k.R") 

# # # # # prepare a list of ASVs to exclude 
print("Preparing ASVs to exclude...")
print("Running ASVs2exclude_soil_16S.r") 
source("ASVs2exclude_soil_16S.r")
print("Running ASVs2exclude_flask.r")
source("ASVs2exclude_flask.r") 
# # # with supplementary plots showing abundances of the initial ASVs 
# # # at the beginning and later

print("Running ASVs2exclude_flask_v2.r")
source("ASVs2exclude_flask_v2.r")

# # # # Load data
print("Loading data...")
# # # soil experiment
print("Running load_data_16S_soil.R")
source("load_data_16S_soil.R") 

print("Running load_data_ITS_soil.R")
source("load_data_ITS_soil.R") 

# Eifel data
print("Running load_data_16S_Eifel.R")
source("load_data_16S_Eifel.R") 

print("Running load_data_ITS_Eifel.R")
source("load_data_ITS_Eifel.R") 

print("Running load_data_16S_Eifel25.R")
source("load_data_16S_Eifel25.R") 

print("Running load_data_ITS_Eifel25.R")
source("load_data_ITS_Eifel25.R") 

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


# ######################
# ## Third part - rarefaction
# # job: 

# # # ## Run rarefaction using slurm wrapper master_rarefaction.slurm
# # # ## Needed: rarefaction_job.sh and individual rarefaction scripts
# # # ## rarefaction_16S_soil.R
# # # ## rarefaction_16S_soil_7k.r
# # # ## rarefaction_ITS_soil.R
# # # ## rarefaction_16S_Eifel.R
# # # ## rarefaction_ITS_Eifel.R
# # # ## rarefaction_16S_flask.R

# # # This should be ran after rarefaction
print("Running filter_commonsamples_soil.r")
source("filter_commonsamples_soil.r")

# Plot Figure 1, 2, 4 (Eifel vs CAS, CC1690)
print("Plotting main figures...")

print("Starting figure_EifelvsCAS22_25_soilonly.r")
source("figure_EifelvsCAS22_25_soilonly.r")
source("figure_supplemental_eifel22_25.r")


print("Running generate_taxonomy_palettes.R")
source("generate_taxonomy_palettes.R")

print("Starting figure_soil_CC1690.R")
source("figure_soil_CC1690.R")

print("Starting figure_flask_CC1690.R")
source("figure_flask_CC1690.R")

print("Running figure_supplemental_soil_CC1690.r")
source("figure_supplemental_soil_CC1690.r")

print("Running figure_supplemental_flask_CC1690.r")
source("figure_supplemental_flask_CC1690.r")

# # ######################
# # ## Second part - other figures


# # # Run this to plot soil and flask figures without MEL1034B
print("Running load_data_no1034.r")
source("load_data_no1034.r")

print("Running paths_plotting_parameters_no1034.r")
source("paths_plotting_parameters_no1034.r")

# # # Run enrichment analysis (flask)
print("Running flask_enrichment_wilcoxon_extended_no1034.r")
source("flask_enrichment_wilcoxon_extended_no1034.r")

# # ######################

# # # Soil enrichment
print("Running soil enrichment analysis...")
print("Running soil_enrichment_wilcoxon_new_no1034.r")
source("soil_enrichment_wilcoxon_new_no1034.r")


# # Plotting
# # Plot main figures
print("Plotting main figures...")

print("Starting figure_soilexp_v2.R")
source("figure_soilexp_v2.R")


print("Running figure_supplemental_soil_no1034.r")
source("figure_supplemental_soil_no1034.r")

print("Running figure_supplemental_flask.r")
source("figure_supplemental_flask.r")

print("Starting figure_flask_full_no1034.r")
source("figure_flask_full_no1034.r")

# Mantel tests
source("mantel_tests.r")



