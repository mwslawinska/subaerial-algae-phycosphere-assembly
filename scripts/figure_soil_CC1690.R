######################
# Figure CAS + CC-1690 only
# 16S and ITS, for each:
# dendrogram (Bray-Curtis dissimilarities)
# CPCoA
# alluvial plot

# source("paths.R")

######################
######################
# 16S beta-diversity
######################

# Load necessary data (preprocessed before)

# rarefied matrix
average_raref_matrix <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_allsamples_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)


# mapping_filtered
mapping_filtered4phyloseq_16S <- read.table(file = paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping_filtered4phyloseq_16S$SampleID <- as.character(mapping_filtered4phyloseq_16S$SampleID)

extended_sample_data <- mapping_filtered4phyloseq_16S %>%
mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", 
"No alga control, day/night"), "No alga", "Alga")) %>%
  filter(Treatment_layer %in% c("C. reinhardtii (CC-1690), surface", "No alga control, dark, surface", "No alga control, dark, deep",
                                "No alga control, day/night, surface", "No alga control, day/night, deep", "Input CAS, bulk soil")) %>%
                                mutate(PotID = ifelse(is.na(PotID), "input_CAS", PotID)) %>%
                                mutate(
    Treatment  = factor(Treatment, levels = names(pal_treatments)),
    Soil_layer = factor(Soil_layer, levels = c("bulk soil", "surface", "deep"))
  )

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]


# PCoA 
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data)

#####################
# CPCoA
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Soil_layer, Algae_group, Alga_presence, Treatment_layer, PotID) 
sqrt_transform <- T

# CPCoA
cpcoa.formula <- formula(bc_dmat_average ~ Treatment_layer)

capscale.gen <- capscale(cpcoa.formula,
                         data=design_subset_cpcoa,
                         add=F, #set to F to not add a constant to make distances Euclidean
                         sqrt.dist=sqrt_transform)

# ANOVA-like permutation analysis

# perm_anova.gen <- anova.cca(capscale.gen, permutations = how(nperm = 5000))
  perm_design <- how(nperm = 5000)
setBlocks(perm_design) <- design_subset_cpcoa$PotID
perm_anova.gen <- anova.cca(
  capscale.gen,
  permutations = perm_design
)
# generate variability tables and calculate confidence intervals for the variance
var_tbl.gen <- variability_table(capscale.gen)
# total inertia - total variance in the table
# constrained - variance explained by the constraints
# unconstrained - variance not explained by the constraints

eigenvalues.cpcoa <- round(capscale.gen$CCA$eig/sum(capscale.gen$CCA$eig),4)*100

# the same variance from both methods
variance1 <- capscale.gen$CCA$tot.chi / capscale.gen$tot.chi
variance2 <- var_tbl.gen["constrained", "proportion"]
variance <- ifelse(variance1 == variance2, variance2, print("ERROR"))

# p. value - how much of the variance is explained by the value we constrain for
p.val <- perm_anova.gen[1, 4]

cpcoa_bc_frame_average_subset <- data.frame(capscale.gen$CCA$wa,
                                            SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data) 


# calculate centroids per condition and joining segments
centroids <- aggregate(cbind(cpcoa_bc_frame_average_subset$CAP1, cpcoa_bc_frame_average_subset$CAP2) ~ Treatment_layer, data=cpcoa_bc_frame_average_subset, FUN=mean)
segments <- merge(cpcoa_bc_frame_average_subset, setNames(centroids, c('Treatment_layer','seg_x','seg_y')), by='Treatment_layer', sort=FALSE)

cPCoA_plot_16S <- ggplot(cpcoa_bc_frame_average_subset, aes(x = CAP1, y = CAP2, 
                                                        fill = Treatment, color = Treatment, shape = Soil_layer)) +
  # section for centroids and segments
  geom_segment(data=segments, mapping=aes(xend=seg_x, yend=seg_y, 
                                          color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(size = pcoa_size,
             alpha = 0.75, stroke = stroke_size) +  
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("bulk soil" = 22, "surface" = 21, "deep" = 23)) +
  guides(color = guide_legend(nrow = 4), fill = guide_legend(nrow = 4),
         shape = guide_legend(title = "Soil layer", nrow = 1)) +
  main_theme_paper_beta +
  scale_x_continuous(limits = c(-0.2, 0.5), breaks = seq(-0.2, 0.5, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  scale_y_continuous(limits = c(-0.4, 0.3), breaks = seq(-0.4, 0.3, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
  coord_fixed(1) +
  labs(fill = "Treatment", color = "Treatment", shape = "Soil layer",
       title = paste0("~ Treatment, soil layer; \n explained variance = ",format(100 * variance, digits=3), " %; P=", format(p.val, digits=2))) 

######################
# ITS beta-diversity
######################

# Load necessary data (preprocessed before)

# rarefied matrix
average_raref_matrix <- read.table(paste0(output_soil_ITS.dir, "average_raref_matrix_soil_1500_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)


# mapping_filtered
mapping_filtered4phyloseq_ITS <- read.table(file = paste0(output_soil_ITS.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping_filtered4phyloseq_ITS$SampleID <- as.character(mapping_filtered4phyloseq_ITS$SampleID)

extended_sample_data <- mapping_filtered4phyloseq_ITS %>%
mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", 
"No alga control, day/night"), "No alga", "Alga")) %>%
  filter(Treatment_layer %in% c("C. reinhardtii (CC-1690), surface", "No alga control, dark, surface", "No alga control, dark, deep",
                                "No alga control, day/night, surface", "No alga control, day/night, deep", "Input CAS, bulk soil")) %>%
                                mutate(PotID = ifelse(is.na(PotID), "input_CAS", PotID))


average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]

# PCoA 
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data)

#####################
# CPCoA
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Soil_layer, Algae_group, Alga_presence, Treatment_layer, PotID) 
sqrt_transform <- T

# CPCoA
cpcoa.formula <- formula(bc_dmat_average ~ Treatment_layer)

capscale.gen <- capscale(cpcoa.formula,
                         data=design_subset_cpcoa,
                         add=F, #set to F to not add a constant to make distances Euclidean
                         sqrt.dist=sqrt_transform)

# ANOVA-like permutation analysis

# perm_anova.gen <- anova.cca(capscale.gen, permutations = how(nperm = 5000))
  perm_design <- how(nperm = 5000)
setBlocks(perm_design) <- design_subset_cpcoa$PotID
perm_anova.gen <- anova.cca(
  capscale.gen,
  permutations = perm_design
)
# generate variability tables and calculate confidence intervals for the variance
var_tbl.gen <- variability_table(capscale.gen)
# total inertia - total variance in the table
# constrained - variance explained by the constraints
# unconstrained - variance not explained by the constraints

eigenvalues.cpcoa <- round(capscale.gen$CCA$eig/sum(capscale.gen$CCA$eig),4)*100

# the same variance from both methods
variance1 <- capscale.gen$CCA$tot.chi / capscale.gen$tot.chi
variance2 <- var_tbl.gen["constrained", "proportion"]
variance <- ifelse(variance1 == variance2, variance2, print("ERROR"))

# p. value - how much of the variance is explained by the value we constrain for
p.val <- perm_anova.gen[1, 4]

cpcoa_bc_frame_average_subset <- data.frame(capscale.gen$CCA$wa,
                                            SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data) 


# calculate centroids per condition and joining segments
centroids <- aggregate(cbind(cpcoa_bc_frame_average_subset$CAP1, cpcoa_bc_frame_average_subset$CAP2) ~ Treatment_layer, data=cpcoa_bc_frame_average_subset, FUN=mean)
segments <- merge(cpcoa_bc_frame_average_subset, setNames(centroids, c('Treatment_layer','seg_x','seg_y')), by='Treatment_layer', sort=FALSE)

cPCoA_plot_ITS <- ggplot(cpcoa_bc_frame_average_subset, aes(x = CAP1, y = CAP2, 
                                                            fill = Treatment, color = Treatment, shape = Soil_layer)) +
  # section for centroids and segments
  geom_segment(data=segments, mapping=aes(xend=seg_x, yend=seg_y, 
                                          color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(size = pcoa_size,
             alpha = 0.75, stroke = stroke_size) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("bulk soil" = 22, "surface" = 21, "deep" = 23)) +
  guides(color = guide_legend(nrow = 4), fill = guide_legend(nrow = 4),
         shape = guide_legend(title = "Soil layer", nrow = 1)) +
  main_theme_paper_beta +
  scale_x_continuous(limits = c(-0.3, 0.4), breaks = seq(-0.3, 0.4, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  scale_y_continuous(limits = c(-0.4, 0.3), breaks = seq(-0.4, 0.3, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
  labs(fill = "Treatment", color = "Treatment", shape = "Soil layer",
       title = paste0("~ Treatment, soil layer; \n explained variance = ",format(100 * variance, digits=3), " %; P=", format(p.val, digits=2))) 



#####################
# alluvial for 16S
#####################

asv_table_long_plus_16S <- read.table( file = paste0(output_soil_16S.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter((Treatment == "Input CAS" & SampleID %in% c("CAS_241025_1", "CAS_241025_2", "CAS_241025_3", "AM1", "AM2")) |
           Treatment == "C. reinhardtii (CC-1690)")

asv_table_long_plus_16S$Treatment_layer <- factor(asv_table_long_plus_16S$Treatment_layer,
                                           levels = c("Input CAS, bulk soil",
                                                      "C. reinhardtii (CC-1690), surface")
                                                      )
asv_table_long_plus_16S$Treatment <- factor(asv_table_long_plus_16S$Treatment,
                                           levels = c("Input CAS",
                                                      "C. reinhardtii (CC-1690)")
                                                      )

asv_table_long_plus_allu <-  prepare_alluvial_data(asv_table_long_plus_16S,
tax_level = "Family",
group_col = c("Treatment"),
clean_taxonomy = TRUE
)

asv_table_long_plus_classified <-  classify_taxa_patterns(
  data = asv_table_long_plus_allu,
  tax_level = "Family",
  group_col = c("Treatment")
)

alluplot_16S_p <- plot_alluvial(asv_table_long_plus_classified, 
custom_palette = bact_tax_family_pal_allu,
tax_level = "Family", 
group_col = "Treatment",
theme_obj = main_theme_paper,
line_width = 0.2,
x_axis_label = ""
) + 
guides(fill = guide_legend(nrow = 40, title = "Family - bacteria"))+
  theme(
    legend.key.size = unit(0.4, 'cm'))  +
  scale_x_discrete(expand = c(0, 0), 
  labels = legend_labels_clean[c("Input CAS",
                                                      "C. reinhardtii (CC-1690)")]
)


#####################
# alluvial for ITS
#####################
asv_table_long_plus <- read.table( file = paste0(output_soil_ITS.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter((Treatment == "Input CAS" & SampleID %in% c("CAS_241025_1", "CAS_241025_2", "CAS_241025_3", "AM1", "AM2")) |
           Treatment == "C. reinhardtii (CC-1690)") 

asv_table_long_plus$Treatment_layer <- factor(asv_table_long_plus$Treatment_layer,
                                              levels = c("Input CAS, bulk soil",
                                                      "C. reinhardtii (CC-1690), surface"))

asv_table_long_plus$Treatment <- factor(asv_table_long_plus$Treatment,
                                           levels = c("Input CAS",
                                                      "C. reinhardtii (CC-1690)")
                                                      )
                                                    
asv_table_long_plus_allu <-  prepare_alluvial_data(asv_table_long_plus,
tax_level = "Family",
group_col = c("Treatment"),
clean_taxonomy = TRUE
)

asv_table_long_plus_classified <-  classify_taxa_patterns(
  data = asv_table_long_plus_allu,
  tax_level = "Family",
  group_col = c("Treatment")
)

alluplot_ITS_p <- plot_alluvial(asv_table_long_plus_classified, 
custom_palette = fungi_tax_family_pal_allu,
tax_level = "Family", 
group_col = "Treatment",
theme_obj = main_theme_paper,
line_width = 0.2,
x_axis_label = ""
) + 
guides(fill = guide_legend(nrow = 35, title = "Family - fungi"))+
  theme(
    legend.key.size = unit(0.4, 'cm'))  +
  scale_x_discrete(expand = c(0, 0), 
  labels = legend_labels_clean[c("Input CAS",
                                                      "C. reinhardtii (CC-1690)")]
)

#####################
# assemble into one plot
#####################

# CPCoA 16S
cpcoa_16S_noleg <- cPCoA_plot_16S + theme(legend.position = "none", plot.margin = margin(0,0,0,0))
cPCoA_plot_16S_leg <- cPCoA_plot_16S + theme(plot.margin = margin(0,0,0,0))
legend_pcoa_ITS  <- ggpubr::get_legend(
  cPCoA_plot_16S_leg
)

# CPCoA ITS
cpcoa_ITS_noleg <- cPCoA_plot_ITS + theme(legend.position = "none", plot.margin = margin(0,0,0,0))

cPCoA_plot_ITS_leg <- cPCoA_plot_ITS + 
  guides(shape = guide_legend(nrow=3),
         fill = guide_legend(nrow=4),
         color = guide_legend(nrow=4)) +
  theme(plot.margin = margin(0,0,0,0),
      legend.box = "vertical")

legend_pcoa_ITS  <- ggpubr::get_legend(
  cPCoA_plot_ITS_leg
)

cpcoa_plots <- cpcoa_16S_noleg + cpcoa_ITS_noleg +  plot_layout(widths = c(1, 1))
# assemble both together
cpcoa_plots_legend <- plot_grid(
  
  cpcoa_plots,
  legend_pcoa_ITS,
  nrow= 1, 
  ncol = 2,
  rel_widths = c(1, 0.25),
  rel_heights = c(1, 1),
  axis = "r",
  align = "hv"
)

# 2 alluvial plots together
alluplots <- alluplot_16S_p +  
  # guides(fill = guide_legend(nrow = 20, title = "Family - bacteria")) +
  theme(aspect.ratio = 4) + 
  alluplot_ITS_p + 
  theme(aspect.ratio = 4) 

combined_plot <- plot_grid(
  cpcoa_plots_legend, 
  alluplots,
  labels = c("a", "b"),
  label_size = 8,      
  rel_widths = c(1,1), 
  rel_heights = c(0.75,1),
  align = "hv", axis = "tblr", 
  nrow = 2,
  ncol = 1
)

ggsave(filename = paste0(figures_combined.dir, "soil_CC1690/figure_soil_CAS_CC1690.pdf"),plot = combined_plot,
       width = full_page_width, height = 160, units = "mm", dpi = 600)

alluplots <- alluplot_16S_p +  
  guides(fill = guide_legend(nrow = 17, title = "Family - bacteria")) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0,1, 0.1), expand = c(0,0)) +
  theme(aspect.ratio = 2,
        legend.title.position = "top",
  plot.margin = margin(r = 20),
        legend.position = "bottom") + 
  alluplot_ITS_p + 

  scale_y_continuous(limits = c(0, 1), breaks = seq(0,1, 0.1), expand = c(0,0)) +
  theme(aspect.ratio = 2,
  plot.margin = margin(l = 20),
        legend.title.position = "top",
        legend.position = "bottom") +  
  guides(fill = guide_legend(nrow = 17, title = "Family - fungi"))

combined_plot <- plot_grid(
  alluplots,
  labels = c("","c"),
  label_size = 8,      
  rel_widths = c(1,0.6, 1), 
  rel_heights = c(1,1),
  align = "hv", axis = "tblr", 
  nrow = 1,
  ncol = 2
)


ggsave(filename = paste0(figures_combined.dir, "soil_CC1690/figure_soil_CAS_CC1690_alluplots.pdf"),plot = combined_plot,
       width = full_page_width, height = 160, units = "mm", dpi = 600)

legend_pcoa_ITS  <- ggpubr::get_legend(
  cPCoA_plot_16S_leg +
    guides(shape = guide_legend(nrow = 3)) +
    theme(plot.margin = margin(0,0,0,0),
          legend.box = "horizontal")
)
combined_plot <- plot_grid(
  legend_pcoa_ITS,
    cpcoa_16S_noleg,
    cpcoa_ITS_noleg,
    labels = c( "" ,"a", "b"),
    label_size = 8,
    rel_widths = c(0.25,1,1),
    rel_heights = c(0.25,1,1),
    align = "hv", axis = "tblr",
    nrow = 3
)
combined_plot

ggsave(filename = paste0(figures_combined.dir, "soil_CC1690/figure_soil_CAS_CC1690_cpcoas.pdf"),plot = combined_plot,
       width = full_page_width/3, height = 160, units = "mm", dpi = 600)
