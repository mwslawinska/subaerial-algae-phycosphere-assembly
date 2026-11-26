base.dir <- "/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/"
baseN.dir <- "/netscratch/dep_psl/grp_rgo/slawinska/2026_Eifel_projects_fresh/"

######################
# basic directories
######################
metadata.dir <- paste0(base.dir, "metadata/")
data.dir <- paste0(base.dir, "data/")
raw_data.dir <- paste0(base.dir, "raw_data/")
figures.dir <- paste0(baseN.dir, "figures/")
output.dir <- paste0(baseN.dir, "output/")
scripts.dir <- paste0(base.dir, "scripts/")

######################
# directories specific to subsets
######################
# data
######################

# soil experiment, chlorophyll
datachl.dir <- paste0(data.dir, "soil_chlorophyll/")
# 16S data
# library 1
data_16S_l1.dir <- paste0(data.dir, "16S/library1/")
# library 2
data_16S_l2.dir <- paste0(data.dir, "16S/library2/")
# ASC
data_16S_ASC.dir <- paste0(data.dir, "16S/ASC/")
# chlamy10
data10.dir <- paste0(data.dir, "16S/chlamy10/")
# chlamy11
data11.dir <- paste0(data.dir, "16S/chlamy11/")
# chlamy17
data17.dir <- paste0(data.dir, "16S/chlamy17/")

# 18S data

# with PR2 database
# library 1
data_18S_l1_PR2.dir <- paste0(data.dir, "18S/library1/")
# ASC
data_18S_ASC_PR2.dir <- paste0(data.dir, "18S/ASC/")

# ITS data
# library 1
data_ITS_l1.dir <- paste0(data.dir, "ITS/library1/")
data_ITS_ASC.dir <- paste0(data.dir, "ITS/ASC/")


######################
# output
######################
# soil experiment
output_soil.dir <- paste0(output.dir, "soil/")
output_soil_chl.dir <- paste0(output_soil.dir, "chlorophyll/")
output_soil_16S.dir <- paste0(output_soil.dir, "16S/")
output_soil_18S.dir <- paste0(output_soil.dir, "18S/")
output_soil_ITS.dir <- paste0(output_soil.dir, "ITS/")
output_soil_16S_network.dir <- paste0(output_soil_16S.dir, "network/")
output_soil_16S_DA.dir <- paste0(output_soil_16S.dir, "DA/")
output_soil_16S_maaslin2.dir <- paste0(output_soil_16S.dir, "maaslin2/")
output_soil_16S_maaslin3.dir <- paste0(output_soil_16S.dir, "maaslin3/")
# Eifel natural samples
output_Eifel.dir <- paste0(output.dir, "Eifel/")
output_Eifel_16S.dir <- paste0(output_Eifel.dir, "16S/")
output_Eifel_18S.dir <- paste0(output_Eifel.dir, "18S/")
output_Eifel_ITS.dir <- paste0(output_Eifel.dir, "ITS/")

# ASC
output_ASC.dir <- paste0(output.dir, "ASC/")
output_ASC_16S.dir <- paste0(output_ASC.dir, "16S/")
output_ASC_18S.dir <- paste0(output_ASC.dir, "18S/")

# combined Eifel natural + CAS samples
output_combined.dir <- paste0(output.dir, "combined/")
output_combined_16S.dir <- paste0(output_combined.dir, "16S/")
output_combined_18S.dir <- paste0(output_combined.dir, "18S/")
output_combined_ITS.dir <- paste0(output_combined.dir, "ITS/")

# flask experiment
output_flask.dir <- paste0(output.dir, "flask/")
output_flask_16S.dir <- paste0(output_flask.dir, "16S/")
output_flask_16S_network.dir <- paste0(output_flask_16S.dir, "network/")
output_flask_16S_maaslin3.dir <- paste0(output_flask_16S.dir, "maaslin3/")

######################
# figures
######################
figures16S.dir <- paste0(figures.dir, "16S/")
figures18S.dir <- paste0(figures.dir, "18S/")
figuresITS.dir <- paste0(figures.dir, "ITS/")

figures_alpha.dir <- paste0(figures.dir, "alpha_diversity/")
figures_beta.dir <- paste0(figures.dir, "beta_diversity/")
figures_chlorophyll.dir <- paste0(figures.dir, "soil_chlorophyll/")
figures_barplots.dir <- paste0(figures.dir, "barplots/")
figures_networks.dir <- paste0(figures.dir, "networks/")
figures_heatmaps.dir <- paste0(figures.dir, "heatmaps/")
figures_intitial_asvs.dir <- paste0(figures.dir, "initial_algal_cultures_asvs/")
figures_wilcoxon.dir <- paste0(figures.dir, "wilcoxon/")

figures_ASC.dir <- paste0(figures.dir, "ASC/")
figures_ASC_18S.dir <- paste0(figures.dir, "ASC_18S/")
figures_ASC_18S_pre.dir <- paste0(figures.dir, "ASC_18S/pre/")
figures_ASC_18S_ext.dir <- paste0(figures.dir, "ASC_18S/ext/")
figures_ASC_18S_ext_pre.dir <- paste0(figures.dir, "ASC_18S/ext/pre")


figures_combined.dir <- paste0(figures.dir, "final_figures_combined/")
figures_supplemental.dir <- paste0(figures.dir, "supplemental/")


######################
# Eifel samples 2025
data16S_Eifel25.dir <- paste0(data.dir, "16S/Eifel2025/")
data18S_Eifel25.dir <- paste0(data.dir, "18S/Eifel2025/")
dataITS_Eifel25.dir <- paste0(data.dir, "ITS/Eifel2025/")

output_Eifel25.dir <- paste0(output.dir, "Eifel2025/")
output_Eifel25_16S.dir <- paste0(output_Eifel25.dir, "16S/")
output_Eifel25_18S.dir <- paste0(output_Eifel25.dir, "18S/")
output_Eifel25_ITS.dir <- paste0(output_Eifel25.dir, "ITS/")


figures_Eifel25.dir <- paste0(figures.dir, "Eifel2025/")
figures_Eifel25_16S.dir <- paste0(figures_Eifel25.dir, "16S/")
figures_Eifel25_18S.dir <- paste0(figures_Eifel25.dir, "18S/")
figures_Eifel25_ITS.dir <- paste0(figures_Eifel25.dir, "ITS/")



######################
# after removing the additional initial cultures ASVs
figures_combined_v2.dir <- paste0(figures.dir, "final_figures_combined_v2/")
figures_supplemental_v2.dir <- paste0(figures.dir, "supplemental_v2/")
output_flask_16S_v2.dir <- paste0(output_flask.dir, "16S_v2/")