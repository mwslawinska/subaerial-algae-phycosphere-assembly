######################
# Figure 1 (comparison between the Eifel site and CAS)
# a - algal phylogenetic tree (separate)
# b - alpha diversity (16S bacteria and ITS fungi)
# c - beta diversity (16S bacteria and ITS fungi)
# d - alluvial plots (16S bacteria and ITS fungi) on order level for simplicity
# 

# Eifel site first on the plots, then CAS
######################

######################
######################
# 16S alpha- and beta-diversities
######################
######################
# Load data fo alpha and beta
eifel25_asv_table_long_plus <- read.table(paste0(output_Eifel25_16S.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Domain",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth")

eifel22_asv_table_long_plus <- read.table(paste0(output_Eifel_16S.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      mutate(Bio_SampleID = paste0("2022_", SampleID)) %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Domain",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth")

soil_asv_table_long_plus <- read.table(paste0(output_soil_16S.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      filter(Treatment == "Input CAS" & SampleID %in% c("CAS_241025_1", "CAS_241025_2", "CAS_241025_3", "AM1", "AM2")) %>%
                      mutate(Bio_SampleID = SampleID) %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Domain",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth")

eifel25_asv_table_long_plus$Bio_SampleID <- as.character(eifel25_asv_table_long_plus$Bio_SampleID)

extended_sample_data0 <- read.table(paste0(metadata.dir, "eifel_combined_mapping.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
dplyr::select(-SampleID) %>%
unique() %>%
mutate(General_site = "Eifel site")

mapping_df2 <- read.table(file = paste0(output_soil_16S.dir, "mapping.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(Treatment == "Input CAS" & SampleID %in% c("CAS_241025_1", "CAS_241025_2", "CAS_241025_3", "AM1", "AM2")) %>%
  mutate(General_site = "CAS",
         Site = "CAS") %>%
  dplyr::select(SampleID, General_site, Site)  %>%
  mutate(General_site = "CAS",
  Sampling_year = "2024",
         Bio_SampleID = SampleID,
         Bio_SampleID_info = paste0("CAS, ", SampleID),
         Subsite = "CAS",
         Type = "soil",
         Subsite_info = Bio_SampleID_info,
         Level = "CAS",
         Description = "CAS",
         Exposition = "CAS") %>%
dplyr::select("Bio_SampleID", "Sampling_year", "Subsite", "Subsite_info",
"Level", "Description", "Type", "Exposition", "General_site") %>%
unique()


mapping_df <- rbind(extended_sample_data0, mapping_df2)
mapping_df$Bio_SampleID <- as.character(mapping_df$Bio_SampleID)
mapping_df$Sampling_year <- as.character(mapping_df$Sampling_year)

mapping_df <- mapping_df %>%
mutate(Level = factor(Level, levels = c("lower", "medium", "upper", "CAS")),
Type = factor(Type, levels = c("liverwort", "soil", "moss")),
Sampling_year = factor(Sampling_year, levels = c("2022", "2024", "2025")))  %>%
  arrange(Sampling_year, Type, Level, Description, Subsite) %>%   # hierarchical sorting
  mutate(
    Description = factor(Description, levels = unique(Description)),
    Subsite     = factor(Subsite, levels = unique(Subsite))
  )

# filter to keep soil only
mapping_df <- mapping_df %>%
filter(Type == "soil")

extended_sample_data <- mapping_df

eifel25_asv_table_long_plus <- eifel25_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID")

eifel22_asv_table_long_plus$Bio_SampleID <- as.character(eifel22_asv_table_long_plus$Bio_SampleID)
eifel22_asv_table_long_plus <- eifel22_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID")

soil_asv_table_long_plus <- soil_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID") 

ref_cols <- intersect(colnames(eifel22_asv_table_long_plus), colnames(eifel25_asv_table_long_plus))

# Select only those columns from each df
eifel25_sel <- eifel25_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols))

eifel22_sel <- eifel22_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols))

soil_sel <- soil_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols))  

eifel25_sel$SampleID <- as.character(eifel25_sel$SampleID)
eifel22_sel$SampleID <- as.character(eifel22_sel$SampleID)
soil_sel$SampleID <- as.character(soil_sel$SampleID)
# Bind
combined_asv_table_long_plus_16S <- bind_rows(
  eifel25_sel,
  eifel22_sel,
  soil_sel
) %>%
filter(Bio_SampleID %in% extended_sample_data$Bio_SampleID)

# Join the average_raref_matrices
average_raref_matrix0 <- read.table(paste0(output_Eifel25_16S.dir, "average_raref_matrix_10000_Bio_SampleIDaverage.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix_2 <- read.table(paste0(output_Eifel_16S.dir, "average_raref_matrix_10000.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix_3 <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_allsamples_filtered_10000.tsv"), sep = "\t", quote = "", header = T, check.names = F)

colnames(average_raref_matrix_2) <- paste0("2022_", colnames(average_raref_matrix_2))
average_raref_matrix_2 <- average_raref_matrix_2[,colnames(average_raref_matrix_2) %in% extended_sample_data$Bio_SampleID]
average_raref_matrix_3 <- average_raref_matrix_3[,colnames(average_raref_matrix_3) %in% extended_sample_data$Bio_SampleID]
# join the matrices
average_raref_matrix <- cbind_fill_rownames(
  as.matrix(average_raref_matrix0),
  as.matrix(average_raref_matrix_2),
  as.matrix(average_raref_matrix_3)
)

# keep only samples present in extended_sample_data$SampleID
idx <- colnames(average_raref_matrix) %in% extended_sample_data$Bio_SampleID
average_raref_matrix <- average_raref_matrix[, idx, drop = FALSE]

mapping_df <- mapping_df %>%
mutate(SampleID = Bio_SampleID)

extended_sample_data <- extended_sample_data %>%
mutate(SampleID = Bio_SampleID)
######################
# Calculate Shannon index with the vegan package
alphadiv <- vegan::diversity(t(average_raref_matrix), index = "shannon")

alphadiv_df <- data.frame(SampleID = names(alphadiv),
                          Shannon_index = as.vector(alphadiv)) %>%
  left_join(mapping_df)

alphadiv_df$General_site <- factor(alphadiv_df$General_site, levels = c("Eifel site", "CAS"))

# Get summary to conduct statistical testing
summary_alphadiv_df <- alphadiv_df %>%
  group_by(General_site) %>%
  dplyr::summarize(
    mean_diversity = mean(Shannon_index),
    sd_diversity = sd(Shannon_index),
    n = n(),
    se_diversity = sd_diversity / sqrt(n),
    ci_lower = mean_diversity - qt(1 - 0.05 / 2, n - 1) * se_diversity,
    ci_upper = mean_diversity + qt(1 - 0.05 / 2, n - 1) * se_diversity
  )


# order the tax_time according to the levels
summary_alphadiv_df$General_site <- factor(summary_alphadiv_df$General_site, levels = c("Eifel site", "CAS"))

wilcoxres <- wilcox.test(Shannon_index ~ General_site, data = alphadiv_df)
pval <- wilcoxres$p.value

# Create a data frame for stat_pvalue_manual for the single comparison:
# Here we define the two groups (as they appear on your plot) and a y.position for the bracket.
# Adjust the y.position so that the bracket sits above your boxplots.
wilcox_df <- data.frame(group1 = "Eifel site",
                        group2 = "CAS",
                        p.adj = pval,
                        stringsAsFactors = FALSE)
wilcox_df$p.adj.signif <- ifelse(pval < 0.001, "***",
                                 ifelse(pval < 0.01, "**",
                                        ifelse(pval < 0.05, "*", "ns")))
wilcox_df$y.position <- 8.25

#####################
# Plot 
# Plot the alpha diversity (Shannon index) per General_site 
# and add the Wilcoxon test results as a bracket and annotation.
shannon_plot_16S <- ggplot(alphadiv_df, aes(x = General_site, y = Shannon_index)) +
  geom_boxplot(aes(color = General_site), linewidth = boxplot_linewidth, outlier.shape = NA) +
  geom_point(aes(fill = General_site, 
                 color = General_site),
             shape = 21,
             size = point_size,  # make sure point_size is defined in your environment
             alpha = 0.75,
             position = position_jitter(width = 0.05, height = 0, seed = 10)) +
  scale_fill_manual(values = c("CAS" = "#000000","Eifel site" = "#AA9486")) +
  scale_color_manual(values = c("CAS" = "#000000","Eifel site" = "#AA9486")) +
  scale_y_continuous(limits = c(0, 9), breaks = seq(0, 9, by = 1), expand = c(0, 0)) +
  main_theme_paper +  
  guides(fill = guide_legend(title = "Site", nrow = 1), color = guide_legend(title = "Site", nrow = 1)) +
  labs(x = "Site",
       y = "Shannon index",
       title =  "Bacteria") +
  stat_pvalue_manual(wilcox_df,
                     label = "p.adj.signif",
                     tip.length = 0.025,
                     label.size = matching_size7,
                     bracket.size = 0.5) +
  annotate("text", x = 1.5, y = 1, label = as.character(as.expression(bquote(italic(P) == .(round(pval, 3))))), parse = TRUE, size = matching_size7) +
  theme(legend.position = "none",
        # legend.position.inside = c(0.6, 0.95),
        aspect.ratio = 2/1)

######################
# BC-dissimilarity
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data)

eigenvalues <- round(bc_variances,4)*100 #transform from fraction to percentage
print(eigenvalues)

pcoa_bc_average_frame$General_site <- factor(pcoa_bc_average_frame$General_site, levels = c("Eifel site", "CAS"))



pCoA_plot_16S <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   # shape = General_site, 
                                                   fill = General_site, color = General_site)) +
  geom_point(size = pcoa_size, 
             shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Bacteria") +
  # scale_fill_manual(values = wes_palette_comb1_CAS) +
  # scale_color_manual(values = wes_palette_comb1_CAS) +
  scale_fill_manual(values = c("CAS" = "#000000","Eifel site" = "#AA9486")) +
  scale_color_manual(values = c("CAS" = "#000000","Eifel site" = "#AA9486")) +
  guides(
    # shape = guide_legend(order = 1, nrow = 2, title = "General site"),
    color = guide_legend(order = 2, nrow = 7, title = "Site"), 
    fill = guide_legend(order = 2, nrow = 7, title = "Site")) +
  # scale_x_continuous(limits = c(-0.6, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.6, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(y) round(y, 2)) +
  main_theme_paper_beta +
  theme(aspect.ratio=1/1)


# variance
#####################
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  dplyr::select(General_site) 
sqrt_transform <- T


cpcoa.formula <- formula(bc_dmat_average ~ General_site)

capscale.gen <- capscale(cpcoa.formula,
                         data=design_subset_cpcoa,
                         add=F, #set to F to not add a constant to make distances Euclidean
                         sqrt.dist=sqrt_transform)

# ANOVA-like permutation analysis

perm_anova.gen <- anova.cca(capscale.gen, permutations = how(nperm = 5000))

# generate variability tables and calculate confidence intervals for the variance
var_tbl.gen <- variability_table(capscale.gen)
# total inertia - total variance in the table
# constrained - variance explained by the constraints
# unconstrained - variance not explained by the constraints

eigenvalues.cpcoa <- round(capscale.gen$CCA$eig/sum(capscale.gen$CCA$eig),4)*100

# the same variance from both methods
variance1 <- capscale.gen$CCA$tot.chi / capscale.gen$tot.chi
variance2 <- var_tbl.gen["constrained", "proportion"]
variance16S <- ifelse(variance1 == variance2, variance2, print("ERROR"))

# p. value - how much of the variance is explained by the value we constrain for
p.val16S <- perm_anova.gen[1, 4]

print(variance16S)




######################
######################
# ITS alpha- and beta-diversities
######################
######################
# Load data fo alpha and beta

eifel25_asv_table_long_plus <- read.table(paste0(output_Eifel25_ITS.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Kingdom",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth")

eifel22_asv_table_long_plus <- read.table(paste0(output_Eifel_ITS.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      mutate(Bio_SampleID = paste0("2022_", SampleID)) %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Kingdom",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth")

soil_asv_table_long_plus <- read.table(paste0(output_soil_ITS.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      filter(Treatment == "Input CAS" & SampleID %in% c("CAS_241025_1", "CAS_241025_2", "CAS_241025_3", "AM1", "AM2")) %>%
                      mutate(Bio_SampleID = SampleID) %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Kingdom",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth")

eifel25_asv_table_long_plus$Bio_SampleID <- as.character(eifel25_asv_table_long_plus$Bio_SampleID)

extended_sample_data0 <- read.table(paste0(metadata.dir, "eifel_combined_mapping.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
dplyr::select(-SampleID) %>%
unique() %>%
mutate(General_site = "Eifel site")

mapping_df2 <- read.table(file = paste0(output_soil_ITS.dir, "mapping.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(Treatment == "Input CAS" & SampleID %in% c("CAS_241025_1", "CAS_241025_2", "CAS_241025_3", "AM1", "AM2")) %>%
  mutate(General_site = "CAS",
         Site = "CAS") %>%
  dplyr::select(SampleID, General_site, Site)  %>%
  mutate(General_site = "CAS",
  Sampling_year = "2024",
         Bio_SampleID = SampleID,
         Bio_SampleID_info = paste0("CAS, ", SampleID),
         Subsite = "CAS",
         Type = "soil",
         Subsite_info = Bio_SampleID_info,
         Level = "CAS",
         Description = "CAS",
         Exposition = "CAS") %>%
dplyr::select("Bio_SampleID", "Sampling_year", "Subsite", "Subsite_info",
"Level", "Description", "Type", "Exposition", "General_site") %>%
unique()


mapping_df <- rbind(extended_sample_data0, mapping_df2)
mapping_df$Bio_SampleID <- as.character(mapping_df$Bio_SampleID)
mapping_df$Sampling_year <- as.character(mapping_df$Sampling_year)

mapping_df <- mapping_df %>%
mutate(Level = factor(Level, levels = c("lower", "medium", "upper", "CAS")),
Type = factor(Type, levels = c("liverwort", "soil", "moss")),
Sampling_year = factor(Sampling_year, levels = c("2022", "2024", "2025")))  %>%
  arrange(Sampling_year, Type, Level, Description, Subsite) %>%   # hierarchical sorting
  mutate(
    Description = factor(Description, levels = unique(Description)),
    Subsite     = factor(Subsite, levels = unique(Subsite))
  )
mapping_df <- mapping_df %>%
filter(Type == "soil")

extended_sample_data <- mapping_df

eifel25_asv_table_long_plus <- eifel25_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID")

eifel22_asv_table_long_plus$Bio_SampleID <- as.character(eifel22_asv_table_long_plus$Bio_SampleID)
eifel22_asv_table_long_plus <- eifel22_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID")

soil_asv_table_long_plus <- soil_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID") 

ref_cols <- intersect(colnames(eifel22_asv_table_long_plus), colnames(eifel25_asv_table_long_plus))

# Select only those columns from each df
eifel25_sel <- eifel25_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols))

eifel22_sel <- eifel22_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols))

soil_sel <- soil_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols))  

eifel25_sel$SampleID <- as.character(eifel25_sel$SampleID)
eifel22_sel$SampleID <- as.character(eifel22_sel$SampleID)
soil_sel$SampleID <- as.character(soil_sel$SampleID)
# Bind
combined_asv_table_long_plus_ITS <- bind_rows(
  eifel25_sel,
  eifel22_sel,
  soil_sel
) %>%
filter(Bio_SampleID %in% extended_sample_data$Bio_SampleID)

# Join the average_raref_matrices
average_raref_matrix0 <- read.table(paste0(output_Eifel25_ITS.dir, "average_raref_matrix_11000_Bio_SampleIDaverage.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix_2 <- read.table(paste0(output_Eifel_ITS.dir, "average_raref_matrix_11000.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix_3 <- read.table(paste0(output_soil_ITS.dir, "average_raref_matrix_input_11000.tsv"), sep = "\t", quote = "", header = T, check.names = F)

colnames(average_raref_matrix_2) <- paste0("2022_", colnames(average_raref_matrix_2))
average_raref_matrix_2 <- average_raref_matrix_2[,colnames(average_raref_matrix_2) %in% extended_sample_data$Bio_SampleID]
average_raref_matrix_3 <- average_raref_matrix_3[,colnames(average_raref_matrix_3) %in% extended_sample_data$Bio_SampleID]
# join the matrices
average_raref_matrix <- cbind_fill_rownames(
  as.matrix(average_raref_matrix0),
  as.matrix(average_raref_matrix_2),
  as.matrix(average_raref_matrix_3)
)

# keep only samples present in extended_sample_data$SampleID
idx <- colnames(average_raref_matrix) %in% extended_sample_data$Bio_SampleID
average_raref_matrix <- average_raref_matrix[, idx, drop = FALSE]

mapping_df <- mapping_df %>%
mutate(SampleID = Bio_SampleID)


extended_sample_data <- extended_sample_data %>%
mutate(SampleID = Bio_SampleID)
######################
# Calculate Shannon index with the vegan package
alphadiv <- vegan::diversity(t(average_raref_matrix), index = "shannon")

alphadiv_df <- data.frame(SampleID = names(alphadiv),
                          Shannon_index = as.vector(alphadiv)) %>%
  left_join(mapping_df)

alphadiv_df$General_site <- factor(alphadiv_df$General_site, levels = c("Eifel site", "CAS"))

# Get summary to conduct ANOVA
summary_alphadiv_df <- alphadiv_df %>%
  group_by(General_site) %>%
  dplyr::summarize(
    mean_diversity = mean(Shannon_index),
    sd_diversity = sd(Shannon_index),
    n = n(),
    se_diversity = sd_diversity / sqrt(n),
    ci_lower = mean_diversity - qt(1 - 0.05 / 2, n - 1) * se_diversity,
    ci_upper = mean_diversity + qt(1 - 0.05 / 2, n - 1) * se_diversity
  )


# order the tax_time according to the levels
summary_alphadiv_df$General_site <- factor(summary_alphadiv_df$General_site, levels =  c("Eifel site", "CAS"))

wilcoxres <- wilcox.test(Shannon_index ~ General_site, data = alphadiv_df)
pval <- wilcoxres$p.value

# Create a data frame for stat_pvalue_manual for the single comparison:
# Here we define the two groups (as they appear on your plot) and a y.position for the bracket.
# Adjust the y.position so that the bracket sits above your boxplots.
wilcox_df <- data.frame(group1 = "Eifel site",
                        group2 = "CAS",
                        p.adj = pval,
                        stringsAsFactors = FALSE)
wilcox_df$p.adj.signif <- ifelse(pval < 0.001, "***",
                                 ifelse(pval < 0.01, "**",
                                        ifelse(pval < 0.05, "*", "ns")))
wilcox_df$y.position <- 5

#####################
# Plot 
# Plot the alpha diversity (Shannon index) per General_site 
# and add the Wilcoxon test results as a bracket and annotation.
shannon_plot_ITS <- ggplot(alphadiv_df, aes(x = General_site, y = Shannon_index)) +
  geom_boxplot(aes(color = General_site), linewidth = boxplot_linewidth, outlier.shape = NA) +
  geom_point(aes(fill = General_site, 
                 color = General_site),
             shape = 21,
             size = point_size,  # make sure point_size is defined in your environment
             alpha = 0.75,
             position = position_jitter(width = 0.05, height = 0, seed = 10)) +
  scale_fill_manual(values = c("CAS" = "#000000","Eifel site" = "#AA9486")) +
  scale_color_manual(values = c("CAS" = "#000000","Eifel site" = "#AA9486")) +
  guides(fill = guide_legend(title = "Site", nrow = 1), color = guide_legend(title = "Site", nrow = 1)) +
  scale_y_continuous(limits = c(0, 6), breaks = seq(0, 6, by = 1), expand = c(0, 0)) +
  main_theme_paper +  
  labs(x = "Site",
       y = "Shannon index",
       title = "Fungi") +
  stat_pvalue_manual(wilcox_df,
                     label = "p.adj.signif",
                     tip.length = 0.025,
                     label.size = matching_size7,
                     bracket.size = 0.5) +
  annotate("text",
           x = 1.5, y = 1,  label = as.character(as.expression(bquote(italic(P) == .(round(pval, 2))))), parse = TRUE, size = matching_size7) +
  theme(legend.position = "none",
        # legend.position.inside = c(0.6, 0.95),
        aspect.ratio = 2/1)

######################
# BC-dissimilarity
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data)

eigenvalues <- round(bc_variances,4)*100 #transform from fraction to percentage
print(eigenvalues)

pcoa_bc_average_frame$General_site <- factor(pcoa_bc_average_frame$General_site, levels = c("Eifel site", "CAS"))
# pcoa_bc_average_frame$Site <- factor(pcoa_bc_average_frame$Site, levels = c(site_order[site_order %in% unique(pcoa_bc_average_frame$Site)], "CAS"))
# levels(pcoa_bc_average_frame$Site) <- single_letters_site_order_CAS

pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   # shape = General_site, 
                                                   fill = General_site, color = General_site)) +
  geom_point(size = pcoa_size, 
             shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  # scale_fill_manual(values = wes_palette_comb1_CAS) +
  # scale_color_manual(values = wes_palette_comb1_CAS) +
  scale_fill_manual(values = c("CAS" = "#000000","Eifel site" = "#AA9486")) +
  scale_color_manual(values = c("CAS" = "#000000","Eifel site" = "#AA9486")) +
  guides(
    # shape = guide_legend(order = 1, nrow = 2, title = "General site"),
    color = guide_legend(order = 2, nrow = 7, title = "Site"), 
    fill = guide_legend(order = 2, nrow = 7, title = "Site")) +
  # scale_x_continuous(limits = c(-0.6, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.6, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(y) round(y, 2)) +
  main_theme_paper_beta +
  theme(aspect.ratio=1/1)



# CPCoA
#####################
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  dplyr::select(General_site) 
sqrt_transform <- T


cpcoa.formula <- formula(bc_dmat_average ~ General_site)

capscale.gen <- capscale(cpcoa.formula,
                         data=design_subset_cpcoa,
                         add=F, #set to F to not add a constant to make distances Euclidean
                         sqrt.dist=sqrt_transform)

# ANOVA-like permutation analysis

perm_anova.gen <- anova.cca(capscale.gen, permutations = how(nperm = 5000))

# generate variability tables and calculate confidence intervals for the variance
var_tbl.gen <- variability_table(capscale.gen)
# total inertia - total variance in the table
# constrained - variance explained by the constraints
# unconstrained - variance not explained by the constraints

eigenvalues.cpcoa <- round(capscale.gen$CCA$eig/sum(capscale.gen$CCA$eig),4)*100

# the same variance from both methods
variance1 <- capscale.gen$CCA$tot.chi / capscale.gen$tot.chi
variance2 <- var_tbl.gen["constrained", "proportion"]
varianceITS <- ifelse(variance1 == variance2, variance2, print("ERROR"))

# p. value - how much of the variance is explained by the value we constrain for
p.valITS <- perm_anova.gen[1, 4]

print(varianceITS)

summary_variance <- data.frame(
  Community = c("Bacteria (16S)", "Fungi (ITS)"),
  Constrained_by = c("Site", "Site"),
  Variance_explained = c(variance16S, varianceITS),
  P_value = c(p.val16S, p.valITS)
)

write.table(summary_variance, paste0(figures_combined.dir, "eifel22_25/soilonly_fig1_variance_summary.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
######################
######################
# alluvial plots
######################
######################

# 16S
# Prepare data
asv_table_long_plus <- combined_asv_table_long_plus_16S

asv_table_long_plus$General_site <- factor(asv_table_long_plus$General_site,
                                           levels = c("Eifel site", "CAS"))

####################
asv_table_long_plus_allu <-  prepare_alluvial_data(asv_table_long_plus,
tax_level = "Family",
group_col = c("General_site"),
clean_taxonomy = TRUE
)

asv_table_long_plus_classified <-  classify_taxa_patterns(
  data = asv_table_long_plus_allu,
  tax_level = "Family",
  group_col = c("General_site")
)

p_allu_16S <- plot_alluvial(asv_table_long_plus_classified, 
custom_palette = bact_tax_family_pal_allu,
tax_level = "Family", 
group_col = "General_site",
theme_obj = main_theme_paper,
line_width = 0.2,
x_axis_label = ""
) + 
guides(fill = guide_legend(nrow = 42, title = "Family - bacteria"))+
  theme(
    legend.key.size = unit(0.4, 'cm'))  


summary_allu_16S <- asv_table_long_plus_classified

#####################
# ITS
# Prepare data

asv_table_long_plus <- combined_asv_table_long_plus_ITS

asv_table_long_plus$General_site <- factor(asv_table_long_plus$General_site,
                                           levels = c("Eifel site", "CAS"))
asv_table_long_plus_allu <-  prepare_alluvial_data(asv_table_long_plus,
tax_level = "Family",
group_col = c("General_site"),
clean_taxonomy = TRUE
)

asv_table_long_plus_classified <-  classify_taxa_patterns(
  data = asv_table_long_plus_allu,
  tax_level = "Family",
  group_col = c("General_site")
)

p_allu_ITS <- plot_alluvial(asv_table_long_plus_classified, 
custom_palette = fungi_tax_family_pal_allu,
tax_level = "Family", 
group_col = "General_site",
theme_obj = main_theme_paper,
line_width = 0.2,
x_axis_label = ""
) + 
guides(fill = guide_legend(nrow = 42, title = "Family - fungi"))+
  theme(
    legend.key.size = unit(0.4, 'cm'))  

summary_allu_ITS <- asv_table_long_plus_classified
####################
# assemble into a plot

p_alpha <- (shannon_plot_16S +
  guides(color = guide_legend(nrow = 2, title = "Site"), 
         fill = guide_legend(nrow = 2, title = "Site")) +
              theme(plot.margin = margin(0,0,0,0),
              legend.position = "none", 
    legend.box = "horizontal",
    legend.position.inside =  c(.4, .9)))+
  (shannon_plot_ITS + theme(legend.position = "none", plot.margin = margin(0,0,0,0)))

# panel b - beta

p_beta <- (pCoA_plot_16S + 
             guides(
               # shape = guide_legend(order = 1, nrow = 2, title = "General site"),
                    color = guide_legend(order = 2, nrow = 4, title = "Site"), 
                    fill = guide_legend(order = 2, nrow = 4, title = "Site")) +
             theme(
               legend.position = "none", 
               legend.box = "horizontal",
               # legend.position.inside =  c(.75, .9),
               plot.margin = margin(0,0,0,0))) +
  (pCoA_plot_ITS + 
  theme(legend.position = "none", plot.margin = margin(0,0,0,0)))


p_alluvial <- p_allu_16S +xlab("") + scale_y_continuous(expand = c(0,0),
breaks = seq(0,1, 0.1), limits = c(0,1)) +
theme(aspect.ratio = 3) + p_allu_ITS + scale_y_continuous(expand = c(0,0),
breaks = seq(0,1, 0.1), limits = c(0,1)) + xlab("")+
  theme(aspect.ratio = 3) 

legend_alpha_beta <-  ggpubr::get_legend(
  pCoA_plot_16S + 
  guides(color = guide_legend(nrow = 2, title = "Site"), 
         fill = guide_legend(nrow = 2, title = "Site")) +
  theme(
    legend.position = "top", 
    legend.box = "horizontal",
    # legend.position.inside =  c(.75, .9),
    plot.margin = margin(0,0,0,0)))


# Final figure with labeled panels

p_figure_ab_noleg <- plot_grid(

  p_alpha,
  p_beta,
  ncol = 2,
  labels = c("a", "b"),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1),
  label_x = 0,
  rel_heights = c(1,2),
  rel_widths = c(1,2)
)

p_figure_ab <- plot_grid(
  legend_alpha_beta,
  p_figure_ab_noleg,
  nrow = 2,
  labels = c("", ""),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1),
  label_x = 0,
  rel_heights = c(0.1,1),
  rel_widths = c(1,1)
)

p_figure <- plot_grid(
  p_figure_ab,
  p_alluvial,
  ncol = 1,
  labels = c("", "c"),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1),
  label_x = 0,
  rel_heights = c(0.6,1)
)

ggsave(
  filename = paste0(figures_combined.dir, "eifel22_25/soilonly_figure1_EifelvsCAS.pdf"),
  plot = p_figure,
  width = full_page_width, height = 180, units = "mm", dpi = 600
)


write.table(summary_allu_16S, paste0(figures_combined.dir, "eifel22_25/soilonly_summary_allu_16S_full.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(summary_allu_ITS, paste0(figures_combined.dir, "eifel22_25/soilonly_summary_allu_ITS_full.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

summary_allu_16S_sum <- summary_allu_16S %>%
    group_by(General_site, category) %>%
    dplyr::summarize(total_RA = sum(RA), .groups = "drop") %>%
    dplyr::mutate(
      tax_level = "Family",
      low_abundance_RA_threshold = 0.01)

summary_allu_ITS_sum <- summary_allu_ITS %>%
    group_by(General_site, category) %>%
    dplyr::summarize(total_RA = sum(RA), .groups = "drop") %>%
    dplyr::mutate(
      tax_level = "Family",
      low_abundance_RA_threshold = 0.01)

write.table(summary_allu_16S_sum, paste0(figures_combined.dir, "eifel22_25/soilonly_summary_allu_16S.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(summary_allu_ITS_sum, paste0(figures_combined.dir, "eifel22_25/soilonly_summary_allu_ITS.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)


temp <- summary_allu_ITS %>%
filter(Family %in% c("Mortierellaceae", "Pyronemataceae", "Trichosporonaceae")) %>%
group_by(General_site) %>%
dplyr::summarise(total_RA = sum(RA)) 

write.table(temp, paste0(figures_combined.dir, "eifel22_25/soilonly_summary_allu_ITS_MPT.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)


temp16S <- summary_allu_16S_sum %>%
dplyr::mutate(General_category = case_when(grepl("shared", category) ~ "shared",
                                          grepl("unique", category) ~ "unique",
                                          grepl("unknown", category) ~ "unknown",
                                          TRUE ~ NA
  )) %>%
  group_by(General_site, General_category) %>%
  dplyr::summarise(total_RA_percent = 100*sum(total_RA))
  
write.table(temp16S, paste0(figures_combined.dir, "eifel22_25/soilonly_general_summary_allu_16S.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

tempITS <- summary_allu_ITS_sum %>%
dplyr::mutate(General_category = case_when(grepl("shared", category) ~ "shared",
                                          grepl("unique", category) ~ "unique",
                                          grepl("unknown", category) ~ "unknown",
                                          TRUE ~ NA
  )) %>%
  ungroup() %>%
  group_by(General_site, General_category) %>%
  dplyr::summarise(total_RA_percent = 100*sum(total_RA))

write.table(tempITS, paste0(figures_combined.dir, "eifel22_25/soilonly_general_summary_allu_ITS.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
