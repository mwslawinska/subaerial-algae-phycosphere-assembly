BASE_DIR <- "/netscratch/dep_psl/grp_rgo/slawinska/subaerial-algae-phycosphere-assembly/"
setwd(paste0(BASE_DIR, "scripts"))
######################
source("paths.R")
source("libraries.R")
source("functions.R")
source("plotting_parameters.R")
source("eifel_color_palettes.r")

# # # This should be ran after rarefaction
# # # # Prepare a list of common samples for Eifel natural samples and the soil experiment
print("Running soil_samples2exclude.R")
source("soil_samples2exclude.R") 

print("Running filter_commonsamples_soil.r")
source("filter_commonsamples_soil.r")

print("Running diversity_16S_Eifel25.r")
source("diversity_16S_Eifel25.r")

print("Running diversity_ITS_Eifel25.r")
source("diversity_ITS_Eifel25.r")

# Plot Figure 1, 2, 4 (Eifel vs CAS, CC1690)
print("Plotting main figures...")

print("Starting figure_EifelvsCAS22_25_soilonly.r")
source("figure_EifelvsCAS22_25_soilonly.r")
source("figure_supplemental_eifel22_25.r")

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

# # # Run this to plot soil and flask figures with the final data (after rarefaction and filtering)
# Algal strains for which molecular and morphological observations did not agree were not included in the final data.
print("Running load_data_final.r")
source("load_data_final.r")

print("Running paths_plotting_parameters_final.r") # adjusts plotting parameters and changes paths to the output and figures directories
source("paths_plotting_parameters_final.r")

# # # Run enrichment analysis (flask)
print("Running flask_enrichment_wilcoxon_extended_final.r")
source("flask_enrichment_wilcoxon_extended_final.r")

# # ######################

# # # Soil enrichment
print("Running soil enrichment analysis...")
print("Running soil_enrichment_wilcoxon_new_final.r")
source("soil_enrichment_wilcoxon_new_final.r")


# # Plotting
# # Plot main figures
print("Plotting main figures...")

print("Starting figure_soilexp.R")
source("figure_soilexp.R")


print("Running figure_supplemental_soil_final.r")
source("figure_supplemental_soil_final.r")

print("Running figure_supplemental_flask.r")
source("figure_supplemental_flask.r")

print("Starting figure_flask_full_final.r")
source("figure_flask_full_final.r")

# Mantel tests
source("mantel_tests.r")



