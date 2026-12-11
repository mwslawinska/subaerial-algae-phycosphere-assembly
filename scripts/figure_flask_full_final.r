######################
# Figure full - flask experiment
# beta - cPCoA for all samples, chlorophytes and streptophytes alone (below)
# barplot with Bray-Curtis dissimilarities from soil (all timepoints)
# dendrogram with alluvial barplots, average per Treatment and Timepoint (no input)
# enrichment boxplot
######################

######################
# CPCoA

# Load necessary data (preprocessed before)

# rarefied matrix
average_raref_matrix <- read.table(paste0(output_flask_16S.dir, "average_raref_matrix_flask.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)


# mapping
mapping4phyloseq_16S <- read.table(file = paste0(output_flask_16S.dir, "mapping_flask.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping4phyloseq_16S$SampleID <- as.character(mapping4phyloseq_16S$SampleID)

extended_sample_data <- mapping4phyloseq_16S %>%
  filter(SampleID %in% colnames(average_raref_matrix)) %>%
  mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS-derived bacteria", "No alga control"), "No alga", "Alga"),
  Algae_group = ifelse(Treatment == "No alga control", "No alga control", Algae_group),
  Timepoint = gsub("d", "day ", timepoint)) %>%
  filter(Treatment != "Input CAS-derived bacteria") %>%
  mutate(Group = paste(Algae_number, timepoint, sep = "_"))

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]
# PCoA on samples with input

#
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data)


# CPCoA
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Timepoint, Algae_group, Alga_presence) 
sqrt_transform <- T

# CPCoA
cpcoa.formula <- formula(bc_dmat_average ~ Treatment)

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
variance <- ifelse(variance1 == variance2, variance2, print("ERROR"))

# p. value - how much of the variance is explained by the value we constrain for
p.val <- perm_anova.gen[1, 4]

cpcoa_bc_frame_average_subset <- data.frame(capscale.gen$CCA$wa,
                                            SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data) 


# calculate centroids per condition and joining segments
centroids <- aggregate(cbind(cpcoa_bc_frame_average_subset$CAP1, cpcoa_bc_frame_average_subset$CAP2) ~ Treatment, data=cpcoa_bc_frame_average_subset, FUN=mean)
segments <- merge(cpcoa_bc_frame_average_subset, setNames(centroids, c('Treatment','seg_x','seg_y')), by='Treatment', sort=FALSE)

cPCoA_plot_flask_full <- ggplot(cpcoa_bc_frame_average_subset, aes(x = CAP1, y = CAP2, 
                                                                   fill = Treatment, color = Treatment, size = Timepoint)) +
  # section for centroids and segments
  geom_segment(data=segments, mapping=aes(xend=seg_x, yend=seg_y, 
                                          color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(shape = 21,
             alpha = 0.5, stroke = stroke_size) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = flask_pal_treatments, breaks = str_wrap(legend_order_flask), labels = legend_labels_clean_flask) +
  scale_color_manual(values = flask_pal_treatments, breaks = str_wrap(legend_order_flask), labels = legend_labels_clean_flask) +
  guides(color = guide_legend(nrow = 13), fill = guide_legend(nrow = 13),
         size = guide_legend(title = "Timepoint")) +
  scale_size_manual(values = c(
                               "day 14" = day14_size,
                               "day 21" = day21_size,
                               "day 35" = day35_size)) +
  main_theme_paper_beta +
  # scale_x_continuous(limits = c(-0.2, 0.2), breaks = seq(-0.2, 0.2, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.2, 0.2), breaks = seq(-0.2, 0.2, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +

  scale_x_continuous(limits = c(-0.13, 0.13), breaks = seq(-0.1, 0.1, 0.05), expand = c(0,0), labels = function(x) round(x, 2)) +
  scale_y_continuous(limits = c(-0.2, 0.2), breaks = seq(-0.2, 0.2, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
  labs(fill = "Treatment", color = "Treatment", size = "Timepoint",
       title = paste0("~ Treatment,  \n explained variance = ",format(100 * variance, digits=3), " %; P = ", format(p.val, digits=2))) 

cPCoA_plot_flask_full


######################
######################
# average dendrogram
# --- 1) Group ASV matrix (mean within Group) ---
gp_mat <- create_grouped_matrix(
  asv_matrix = average_raref_matrix,
  metadata   = extended_sample_data,
  sample_col = "SampleID",
  group_col  = "Group",
  group_order = "metadata"  # or "alphabetical" or "custom"
)

# --- 2) Dendrogram (Bray + ward.D2 like thesis) ---
dend <- build_dendrogram(
  mat = gp_mat,
  distance_method = "bray",
  cluster_method  = "ward.D2",
  hang = -1
)

dend_obj <- dend$dendrogram

phy <- as.phylo(dend_obj)
p_tree <- ggtree(phy) + geom_tiplab() +
  geom_text2(aes(subset = !isTip, label = node), color = "red")

p_tree <- p_tree %>% ggtree::rotate(node = 31) %>% 
ggtree::rotate(node = 36)  %>% ggtree::rotate(node = 55) %>% 
ggtree::rotate(node = 44) %>% 
ggtree::rotate(node = 57) %>% 
ggtree::rotate(node = 58) %>% 
ggtree::rotate(node = 51) %>% 
ggtree::rotate(node = 53) %>% 
ggtree::rotate(node = 48) %>% 
ggtree::rotate(node = 54) %>% 
ggtree::rotate(node = 34) %>% 
ggtree::rotate(node = 46) %>% 
ggtree::rotate(node = 47) %>% 
ggtree::rotate(node = 40) %>% 
ggtree::rotate(node = 43) %>% 
ggtree::rotate(node = 37) %>% 
ggtree::rotate(node = 41) %>% 
ggtree::rotate(node = 40) 


ggsave(
  filename = paste0(figures_combined.dir, "flask/dend.pdf"),
  plot = p_tree,
  width = full_page_width*2, height = full_page_width, units = "mm", dpi = 600
)
  
leaf_order <- p_tree$data %>%
  dplyr::filter(isTip) %>%
  dplyr::arrange(y) %>%
  dplyr::pull(label)

# --- 3) Dendrogram plot (color tips by Treatment, shape by Soil_layer) ---
dendrogram_plot_average_16S <-  phyloPal::plot_dendrogram(
  dend = dend,
  metadata = extended_sample_data,
  label_from = "Group",
  leaf_order = leaf_order,         
  color_by = "Treatment",
  color_palette = flask_pal_treatments,          
  fill_by = "Treatment",
  fill_palette = flask_pal_treatments,
  default_shape = 21,
  size_by = "Timepoint",
  size_palette = c(
    "day 14" = day14_size,
    "day 21" = day21_size,
    "day 35" = day35_size),
  orientation = "top", 
  theme_obj = main_theme_paper,
  guides_obj = ggplot2::guides(
    color = ggplot2::guide_legend(nrow = 7),
    fill  = ggplot2::guide_legend(nrow = 7),
    shape  = ggplot2::guide_legend(nrow = 7, title = "Timepoint")
  ),
  legend_position = "inside",
  legend_position_inside = c(0.75, 0.8)
)

dendrogram_plot_average_16S <- dendrogram_plot_average_16S +
  ggplot2::scale_color_manual(
    values = flask_pal_treatments,
    breaks = legend_order_flask,
    labels = legend_labels_clean_flask,
    name   = "Treatment"
  ) +
  ggplot2::scale_fill_manual(
    values = flask_pal_treatments,
    breaks = legend_order_flask,
    labels = legend_labels_clean_flask,
    name   = "Treatment"
  )

leaf_order16S <- attr(dendrogram_plot_average_16S, "leaf_order")  



# relative abundances
asv_table_long_plus_16S <- read.table( file = paste0(output_flask_16S.dir, "asv_table_long_plus.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(SampleID %in% extended_sample_data$SampleID) %>%
  mutate(Group = paste(Algae_number, timepoint, sep = "_"))


asv_table_long_plus_16S$Treatment<- factor(asv_table_long_plus_16S$Treatment, levels = legend_order_flask)

asv_table_long_plus_16S$Group <- factor(asv_table_long_plus_16S$Group,
                                        levels = leaf_order16S)
asv_table_long_plus_allu <-  prepare_alluvial_data(asv_table_long_plus_16S,
tax_level = "Family",
group_col = c("Group"),
clean_taxonomy = TRUE
)

asv_table_long_plus_classified <-  classify_taxa_patterns(
  data = asv_table_long_plus_allu,
  tax_level = "Family",
  group_col = c("Group")
)

alluplot_16S_p <- plot_alluvial(asv_table_long_plus_classified, 
custom_palette = bact_tax_family_pal_allu,
tax_level = "Family", 
group_col = "Group",
theme_obj = main_theme_paper,
line_width = 0.2,
x_axis_label = "Treatment"
) + 
guides(fill = guide_legend(nrow = 42, title = "Family - bacteria"))+
  theme(
    legend.key.size = unit(0.4, 'cm'))  


alluplot_16S_dt <- asv_table_long_plus_classified


######################
# CPCoA, chlorophytes only
######################
extended_sample_data_chl <- extended_sample_data %>%
  filter(Algae_group %in% c("Chlorophyceae", "Ulvophyceae", "Trebouxiophyceae", "No alga control"))

average_raref_matrix_chl <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data_chl$SampleID]


# PCoA 
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix_chl)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix_chl)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data_chl)
# CPCoA
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Timepoint, Algae_group, Alga_presence) 
sqrt_transform <- T

# CPCoA
cpcoa.formula <- formula(bc_dmat_average ~ Treatment)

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
variance <- ifelse(variance1 == variance2, variance2, print("ERROR"))

# p. value - how much of the variance is explained by the value we constrain for
p.val <- perm_anova.gen[1, 4]

cpcoa_bc_frame_average_subset_chl <- data.frame(capscale.gen$CCA$wa,
                                                SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data_chl) 


# calculate centroids per condition and joining segments
centroids_chl <- aggregate(cbind(cpcoa_bc_frame_average_subset_chl$CAP1, cpcoa_bc_frame_average_subset_chl$CAP2) ~ Treatment, data=cpcoa_bc_frame_average_subset_chl, FUN=mean)
segments_chl <- merge(cpcoa_bc_frame_average_subset_chl, setNames(centroids_chl, c('Treatment','seg_x','seg_y')), by='Treatment', sort=FALSE)


cPCoA_plot_chl <- ggplot(cpcoa_bc_frame_average_subset_chl, aes(x = CAP1, y = CAP2, 
                                                                fill = Treatment, color = Treatment, size = Timepoint)) +
  # section for centroids and segments
  geom_segment(data=segments_chl, mapping=aes(xend=seg_x, yend=seg_y, 
                                              color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(shape = 21,
             alpha = 0.75, stroke = stroke_size) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = flask_pal_treatments, breaks = str_wrap(legend_order_flask), labels = legend_labels_clean_flask) +
  scale_color_manual(values = flask_pal_treatments, breaks = str_wrap(legend_order_flask), labels = legend_labels_clean_flask) +
  
  guides(color = guide_legend(nrow = 8), fill = guide_legend(nrow = 8),
         size = guide_legend(title = "Timepoint")) +
  scale_size_manual(values = c("day 0" = 0.5,
                               "day 14" = day14_size,
                               "day 21" = day21_size,
                               "day 35" = day35_size)) +
  main_theme_paper_beta +
  scale_x_continuous(limits = c(-0.3, 0.3), breaks = seq(-0.3, 0.3, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  scale_y_continuous(limits = c(-0.3, 0.3), breaks = seq(-0.3, 0.3, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
  labs(fill = "Treatment", color = "Treatment", size = "Timepoint",
       title = paste0("Chlorophyta, ~ Treatment,  \n explained variance = ",format(100 * variance, digits=3), " %; P = ", format(p.val, digits=2))) 

cPCoA_plot_chl

######################
# CPCoA, streptophytes only
######################
extended_sample_data_strep <- extended_sample_data %>%
  filter(Algae_group %in% c("Zygnematophyceae","Klebsormidiophyceae", "No alga control"))

average_raref_matrix_strep <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data_strep$SampleID]


# PCoA 
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix_strep)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix_strep)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data_strep)
# CPCoA
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Timepoint, Algae_group, Alga_presence) 
sqrt_transform <- T

# CPCoA
cpcoa.formula <- formula(bc_dmat_average ~ Treatment)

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
variance <- ifelse(variance1 == variance2, variance2, print("ERROR"))

# p. value - how much of the variance is explained by the value we constrain for
p.val <- perm_anova.gen[1, 4]

cpcoa_bc_frame_average_subset_strep <- data.frame(capscale.gen$CCA$wa,
                                                  SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data_strep) 

# calculate centroids per condition and joining segments
centroids_strep <- aggregate(cbind(cpcoa_bc_frame_average_subset_strep$CAP1, cpcoa_bc_frame_average_subset_strep$CAP2) ~ Treatment, data=cpcoa_bc_frame_average_subset_strep, FUN=mean)
segments_strep <- merge(cpcoa_bc_frame_average_subset_strep, setNames(centroids_strep, c('Treatment','seg_x','seg_y')), by='Treatment', sort=FALSE)


cPCoA_plot_strep <- ggplot(cpcoa_bc_frame_average_subset_strep, aes(x = CAP1, y = CAP2, 
                                                                    fill = Treatment, color = Treatment, size = Timepoint)) +
  # section for centroids and segments
  geom_segment(data=segments_strep, mapping=aes(xend=seg_x, yend=seg_y, 
                                                color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(shape = 21,
             alpha = 0.75, stroke = stroke_size) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = flask_pal_treatments, breaks = str_wrap(legend_order_flask), labels = legend_labels_clean_flask) +
  scale_color_manual(values = flask_pal_treatments, breaks = str_wrap(legend_order_flask), labels = legend_labels_clean_flask) +
  
  guides(color = guide_legend(nrow = 8), fill = guide_legend(nrow = 8),
         size = guide_legend(title = "Timepoint")) +
  scale_size_manual(values = c("day 0" = 0.5,
                               "day 14" = day14_size,
                               "day 21" = day21_size,
                               "day 35" = day35_size)) +
  main_theme_paper_beta +
  scale_x_continuous(limits = c(-0.2, 0.2), breaks = seq(-0.2, 0.2, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  scale_y_continuous(limits = c(-0.2, 0.2), breaks = seq(-0.2, 0.2, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
  labs(fill = "Treatment", color = "Treatment", size = "Timepoint",
       title = paste0("Streptophyta, ~ Treatment,  \n explained variance = ",format(100 * variance, digits=3), " %; P = ", format(p.val, digits=2))) 

cPCoA_plot_strep

######################
# distance from day/night, surface and algae only, 16S
######################

# rarefied matrix
average_raref_matrix_main <- read.table(paste0(output_flask_16S.dir, "average_raref_matrix_flask.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix_main <- as.matrix(average_raref_matrix_main)

# mapping
mapping4phyloseq_16S <- read.table(file = paste0(output_flask_16S.dir, "mapping_flask.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping4phyloseq_16S$SampleID <- as.character(mapping4phyloseq_16S$SampleID)

mapping4phyloseq_16S <- mapping4phyloseq_16S %>%
  filter(medium == "SFW" & experiment == "algae_survey" & Timepoint %in% c("day 14", "day 21", "day 35"))

mapping4phyloseq_16S <- mapping4phyloseq_16S %>%
  mutate(Treatment_color = Treatment) %>%mutate(
    Alga_presence = ifelse(Treatment == "no alga control", "no alga", "alga"))

average_raref_matrix_main <- average_raref_matrix_main[,colnames(average_raref_matrix_main) %in% mapping4phyloseq_16S$SampleID]


######################
# all timepoints included
######################

extended_sample_data <- mapping4phyloseq_16S

average_raref_matrix <- average_raref_matrix_main[,colnames(average_raref_matrix_main) %in% extended_sample_data$SampleID]


######################
# Create an average  no alga control for comparisons
######################
# get samples with reference
ref_soil_samples <- extended_sample_data %>%
  filter(Treatment == "No alga control")

# subset the average_raref_matrix to the control samples
idx  <- colnames(average_raref_matrix) %in% ref_soil_samples$SampleID
ref_sample <- average_raref_matrix[,idx]
# calculate the average rowwise (counts in an averaged, reference control sample to avoid multiple comparisons)
ref_sample_rownames <- rownames(ref_sample)
ref_sample_means <- rowMeans(ref_sample)
ref_sample <- matrix(data = ref_sample_means)
colnames(ref_sample) <- "ref_sample"
rownames(ref_sample) <- ref_sample_rownames

######################
# join the ref sample to the average_raref_matrix
average_raref_matrix <- cbind(ref_sample, average_raref_matrix)

# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")
bc_dmat_average <- as.matrix(bc_dmat_average)


# Subset the distance matrix to have a matrix without the ref_sample
bc_dmat_average_samples <- bc_dmat_average[extended_sample_data$SampleID, extended_sample_data$SampleID]

# Calculate distances from each surface sample to all reference control samples
Distance_from_control <- sapply(extended_sample_data$SampleID, function(sample_id) {
  distance <- bc_dmat_average[sample_id, "ref_sample"]
  return(distance)
})

# Create a data frame with the results
distance_results <- data.frame(
  SampleID = names(Distance_from_control),
  Distance_from_control = Distance_from_control
) %>%
  left_join(extended_sample_data)

summary_distance_results <- distance_results %>%
  group_by(Treatment,  Treatment_color) %>%
  dplyr::summarize(
    mean_distance = mean(Distance_from_control),
    sd_distance = sd(Distance_from_control),
    n = n(),
    se_distance = sd_distance / sqrt(n),
    ci_lower = mean_distance - qt(1 - 0.05 / 2, n - 1) * se_distance,
    ci_upper = mean_distance + qt(1 - 0.05 / 2, n - 1) * se_distance
  ) %>%
  mutate(mean_distance = ifelse(n == 1, 0, mean_distance),
         se_distance = ifelse(n == 1, 0, se_distance),
         ci_lower = ifelse(n == 1, 0, ci_lower),
         ci_upper = ifelse(n == 1, 0, ci_upper))



######################
# 1. One-sample Wilcoxon tests, compare to control
#    with adjustment for multiple comparisons (using the BH method)


reference_group <- distance_results %>%
  filter(Treatment == "No alga control")

# Initialize a list to store results
wilcox_results <- list()

# Get unique treatments excluding the reference
treatments <- unique(distance_results$Treatment)
treatments <- treatments[treatments != "No alga control"]

# Perform Wilcoxon rank-sum test for each treatment against the reference
for (treatment in treatments) {
  treatment_group <- distance_results %>%
    filter(Treatment == treatment)
  
  # Compare treatment's distances to ref_sample vs. reference group's distances to ref_sample
  test_result <- wilcox.test(treatment_group$Distance_from_control,
                             reference_group$Distance_from_control,
                             alternative = "two.sided",
                             exact = T) 
  
  wilcox_results[[treatment]] <- data.frame(
    Treatment = treatment,
    p.value = test_result$p.value
  )
}

# Combine results into a dataframe
wilcox_results_df <- do.call(rbind, wilcox_results)

# Adjust p-values for multiple comparisons
wilcox_results_df$p.adj <- p.adjust(wilcox_results_df$p.value, method = "BH")


# wilcox_results[[timepoint_name]] <- wilcox_results_df
######################
# 2. Re-ordering and plotting the boxplot as specified
#    - Order:  reference ("no alga control") first,
#              then treatments not significantly different (ordered by mean distance),
#              then treatments that are significantly different (ordered by mean distance).
#    - Add a vertical dashed line between non-significant and significant groups.
#    - Add a horizontal line at the mean distance of the reference.
######################

# Define your reference treatment label
ref <- "No alga control"

# Compute mean distance per treatment
mean_dists <- distance_results %>%
  group_by(Treatment) %>%
  dplyr::summarise(mean_distance = mean(Distance_from_control, na.rm = TRUE))

#####################
# pairwise wilcoxon to get letters

# Compute pairwise Wilcoxon test between all treatments
pairwise_wilcox <- distance_results %>%
  rstatix::pairwise_wilcox_test(
    Distance_from_control ~ Treatment,
    p.adjust.method = "BH"
  )
pairwise_wilcox <- pairwise_wilcox %>%
  mutate(group1 = gsub("CC-1690", "CC1690", group1),
         group2 = gsub("CC-1690", "CC1690", group2),
    comparison = paste(group1, group2, sep = "-"))
pvals <- as.vector(pairwise_wilcox$p.adj)
names(pvals) <- pairwise_wilcox$comparison
letters <- multcompView::multcompLetters(pvals, threshold = 0.05)$Letters

# Convert to a data frame
letters_df <- data.frame(
  Treatment = names(letters),
  letter = letters,
  stringsAsFactors = FALSE
)
#####################

# Merge with Wilcoxon significance info (use adjusted p-values)
wilcox_sig <- wilcox_results_df %>%
  dplyr::select(Treatment, p.adj) %>%
  mutate(significance = ifelse(p.adj < 0.05, "significant", "not_significant"))

# Merge the two
order_data <- mean_dists %>%
  left_join(wilcox_sig, by = "Treatment")

# Separate out the reference, non-significant, and significant treatments:
non_sig <- order_data %>%
  filter(Treatment != ref, significance == "not_significant") %>%
  arrange(mean_distance)

sig <- order_data %>%
  filter(Treatment != ref, significance == "significant") %>%
  arrange(mean_distance)

# Create a new factor ordering:
new_order <- c(ref, non_sig$Treatment, sig$Treatment)

# Update treatment_distance_results so that Treatment_layer is an ordered factor:
distance_results_16S  <- distance_results %>%
  mutate(Treatment = factor(Treatment, levels = new_order))

# Compute the x-position at which the transition occurs
# The reference is first; then non_sig treatments come next.
n_non_sig <- nrow(non_sig)
# The vertical dashed line will be drawn after the last non-significant treatment,
# i.e. at x = (1 [ref] + n_non_sig) + 0.5
vline_position <- (1 + n_non_sig) + 0.5

# Calculate the mean distance of the reference (to plot a horizontal line)
ref_mean_16S  <- distance_results_16S  %>%
  filter(Treatment == ref) %>%
  summarise(ref_mean = mean(Distance_from_control, na.rm = TRUE)) %>%
  pull(ref_mean)

# Create significance labels for significant treatments
sig_labels_16S  <- order_data %>%
  mutate(label = case_when(
    p.adj > 0.05 ~ "ns",
    p.adj <= 0.05 & p.adj > 0.01 ~ "*",
    p.adj <= 0.01 & p.adj > 0.001 ~ "**",
    p.adj <= 0.001 & p.adj > 0.0001 ~ "***",
    p.adj <= 0.0001 ~ "****",
    TRUE ~ NA
  ))  


legend_order_flask_ref <- c("reference", legend_order_flask)
legend_labels_clean_ref <- c("reference", legend_labels_clean)


boxplot_p_16S_all <- ggplot(distance_results_16S, aes(x = Treatment, y = Distance_from_control)) +
  geom_boxplot(aes(color = Treatment), outlier.shape = NA, width = 0.5, linewidth = 0.5) +
  geom_jitter(aes(fill = Treatment, color = Treatment, size = Timepoint), width = 0.2, height = 0, alpha = 0.75, stroke = stroke_size) +
  geom_hline(yintercept = ref_mean_16S, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_vline(xintercept = vline_position, linetype = "dashed", color = "black", linewidth = 0.5) +
  geom_text(data = sig_labels_16S, aes(x = Treatment, y = max(distance_results_16S$Distance_from_control) + 0.02, label = label), 
            size = matching_size7, color = "black") +
  guides(fill = guide_legend(title = "Treatment"), color = guide_legend(title = "Treatment")) +
  scale_y_continuous(expand = c(0,0), breaks = seq(0.25,1.05,0.125), limits = c(0.25,1.05)) +
  labs(y = "Bray–Curtis dissimilarity",
       x = "Treatment") +
  main_theme_paper +
  scale_size_manual(values = c(
    "day 14" = day14_size,
    "day 21" = day21_size,
    "day 35" = day35_size)) +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
  ) +
  scale_fill_manual(values = flask_pal_treatments, breaks = str_wrap(legend_order_flask_ref), labels = legend_labels_clean_ref) +
  scale_color_manual(values = flask_pal_treatments, breaks = str_wrap(legend_order_flask_ref), labels = legend_labels_clean_ref) 

boxplot_p_16S_all


######################
# enrichment lineplot

################################
# plot: 
# facet by Treatment
# boxplots: flask enriched, phycosphere enriched, alga (Treatment) enriched
mapping_flask <- read.csv(paste0(output_flask_16S.dir, "mapping_flask.tsv"), sep='\t')  
flask_asv_table_long_plus <- read.csv(paste0(output_flask_16S.dir, "asv_table_long_plus.tsv"), sep='\t')   %>%
  filter(SampleID %in% mapping_flask$SampleID) %>%
  mutate(Treatment_color = Treatment) %>%
  filter(Treatment != "Input CAS-derived bacteria")

flask_enriched <-  read.csv(paste0(output_flask_16S.dir, "wilcoxon_ref_noalgacontrol_filtering005sample1_significant_ASVs_enrichment_extended.tsv"), sep='\t')  


# add a column to the enriched data frame with the status (enriched)
flask_enriched <- flask_enriched %>%
  mutate(ASV_status = "enriched") %>%
  dplyr::rename("ID" = "ASV")

# a data frame with inidividual Treatment_layers enriched ASVs
flask_asv_table_long_plus_ind <- flask_asv_table_long_plus %>%
  left_join(dplyr::rename(flask_enriched, "Treatment" = "Enriched_compartment_description"), relationship = "many-to-many") %>%
  mutate(ASV_status = ifelse(is.na(ASV_status), "not enriched", "Treatment enriched"),
         Enrichment_color = Treatment_color) %>%
  group_by(Treatment, Treatment_color, Timepoint,Enrichment_color, ASV_status, SampleID, Depth) %>%
  dplyr::summarize(
    Counts = sum(Counts), .groups = "drop")  %>%
  mutate(RA = Counts/Depth) %>%
  filter(ASV_status != "not enriched")

# a data frame with flask-enriched ASVs
flask_enriched_ASVs <- flask_enriched %>% 
  filter(Enriched_compartment_description == "enriched in no alga control in comparison with phycosphere samples") 

phycosphere_enriched_ASVs <- flask_enriched %>% 
  filter(Enriched_compartment_description == "enriched in phycosphere samples in comparison with no alga control")

streptophyta_enriched_ASVs <- flask_enriched %>% 
  filter(Enriched_compartment_description == "enriched for Streptophyta hosts")

chlorophyta_enriched_ASVs <- flask_enriched %>% 
  filter(Enriched_compartment_description == "enriched for Chlorophyta hosts")

flask_asv_table_long_plus_flaskphyco<- flask_asv_table_long_plus %>%
  mutate(ASV_status = case_when(ID %in% flask_enriched_ASVs$ID ~ "No alga control enriched",
                                ID %in% phycosphere_enriched_ASVs$ID ~ "Phycospheres enriched",
                                ID %in% streptophyta_enriched_ASVs$ID ~ "Streptophyta phycospheres enriched",
                                ID %in% chlorophyta_enriched_ASVs$ID ~ "Chlorophyta phycospheres enriched",
                                TRUE ~ "not enriched"),
         Enrichment_color = ASV_status) %>%
  group_by(Treatment, Treatment_color, Timepoint, Enrichment_color, ASV_status, SampleID, Depth) %>%
  dplyr::summarize(
    Counts = sum(Counts), .groups = "drop")  %>%
  mutate(RA = Counts/Depth) %>%
  filter(ASV_status != "not enriched")



# join the 2 data frames
flask_asv_table_long_plus_plot <- rbind(flask_asv_table_long_plus_flaskphyco, flask_asv_table_long_plus_ind)

flask_asv_table_long_plus_plot$Treatment <- factor(flask_asv_table_long_plus_plot$Treatment, 
                                                   levels = legend_order_flask[legend_order_flask %in% unique(flask_asv_table_long_plus_plot$Treatment)])
enriched_color_palette <- c(flask_pal_treatments, newpal(c("#522C00",
                                                                      "#928261",
                                                                      "#EC9FA7",
                                                                      "#913857"
                                                                      
), c("No alga control enriched", "Phycospheres enriched",
     "Chlorophyta phycospheres enriched",
     "Streptophyta phycospheres enriched")))

flask_asv_table_long_plus_plot$Enrichment_color <- factor(flask_asv_table_long_plus_plot$Enrichment_color,
                                                          levels = c("No alga control enriched", "Phycospheres enriched",
                                                                     "Chlorophyta phycospheres enriched",
                                                                     "Streptophyta phycospheres enriched", names(flask_pal_treatments)))
flask_asv_table_long_plus_plot$ASV_status <- factor(flask_asv_table_long_plus_plot$ASV_status,
                                                    levels = c("No alga control enriched", "Phycospheres enriched", 
                                                               "Chlorophyta phycospheres enriched",
                                                               "Streptophyta phycospheres enriched", "Treatment enriched"))


legend_order_flask_enriched <- c("No alga control enriched", "Phycospheres enriched",
                                 "Chlorophyta phycospheres enriched",
                                 "Streptophyta phycospheres enriched", legend_order_flask)
legend_labels_clean_enriched <- c("No alga control enriched", "Phycospheres enriched",
                                  "Chlorophyta phycospheres enriched",
                                  "Streptophyta phycospheres enriched", legend_labels_clean_flask)


flask_asv_table_long_plus_plot$Treatment_pretty <- factor(
  flask_asv_table_long_plus_plot$Treatment,
  levels = c(legend_order_flask[legend_order_flask %in% unique(flask_asv_table_long_plus_plot$Treatment)]),
  labels = c(
    "C", "1", "2", "3", "4", "5", "6", "7", "8", "9"
    # , "10"
  )
)


flask_asv_table_long_plus_plot$Timepoint <- factor(flask_asv_table_long_plus_plot$Timepoint,
                                                   levels = c("day 14", "day 21", "day 35"))

# the enrichment plot as a line plot
flask_enrichment_summary <- flask_asv_table_long_plus_plot %>%
  group_by(Treatment_pretty, Timepoint, ASV_status, Enrichment_color) %>%
  dplyr::summarise(
    mean_RA = mean(RA),
    sd_RA = sd(RA),
    n = n(),
    se_RA = sd(RA)/sqrt(n),
    .groups = "drop"
  )


flask_enrichment_lineplot <- ggplot(flask_enrichment_summary, aes(x = Timepoint, y = mean_RA,
                                                                  group = ASV_status, 
                                                                  color = Enrichment_color,
                                                                  fill = Enrichment_color)) +
  geom_line(size = 0.5) +
  geom_point(size = 1.5, shape = 21, stroke = stroke_size) +
  geom_errorbar(aes(ymin = mean_RA - se_RA, ymax = mean_RA + se_RA), width = 0.1, size = 0.25) +
  facet_wrap(~Treatment_pretty, scales = "free_x") +
  scale_y_continuous(expand = c(0,0), breaks = seq(0,1,0.125), limits = c(0,1)) +
  guides(fill = guide_legend(nrow = 3, title = "Enrichment compartment"), 
         color = guide_legend(nrow = 3, title = "Enrichment compartment")) +
  labs(y = "Aggregated relative abundance",
       x = "Timepoint") +
  main_theme_paper +
  theme(
    legend.title.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position  = "bottom",
    plot.margin = margin(0,0,0,10)
    
  ) +
  scale_fill_manual(values = enriched_color_palette,
                    breaks = str_wrap(legend_order_flask_enriched), labels = legend_labels_clean_enriched) +
  scale_color_manual(values = enriched_color_palette,
                     breaks = str_wrap(legend_order_flask_enriched), labels = legend_labels_clean_enriched) +
  facet_wrap2(~ Treatment_pretty,
              scales = "free_x",
              nrow = 1) 

flask_enrichment_lineplot

# Take your ASV-level table with RA + enrichment status
summary_table <- flask_asv_table_long_plus_plot %>%
  group_by(Treatment, Timepoint, ASV_status, SampleID) %>%
  dplyr::summarise(RA_sum = sum(RA), .groups = "drop") %>%
  group_by(Treatment,Timepoint, ASV_status) %>%
  dplyr::summarise(mean_RA = mean(RA_sum), .groups = "drop") %>%
  tidyr::pivot_wider(
    names_from = ASV_status,
    values_from = mean_RA,
    values_fill = 0
  ) 


# save 
write.table(summary_table,
            paste0(output_flask_16S.dir, "enrichment_summary_per_compartment.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)



######################
# assemble into smaller parts that can be assembled together in illustrator


# boxplots + CPCoAs and legends for algae

panel_cpcoa_legend <- ggpubr::get_legend(
  cPCoA_plot_flask_full + 
    guides(fill = guide_legend(ncol =1), color = guide_legend(ncol = 1), size = guide_legend(ncol =1)) + 
    theme(legend.position = "right", 
          legend.box = "horizontal",
          legend.title.position = "top",
          plot.margin = margin(0,0,0,0))
)

ggsave(
  filename = paste0(figures_combined.dir, "flask/figure_flask_full_cpcoa_legend.pdf"),
  plot = panel_cpcoa_legend,
  width = full_page_width, height = 45, units = "mm", dpi = 600
)

p_cpcoa <- plot_grid(
  # panel_cpcoa_legend,
  plot_grid(
    cPCoA_plot_flask_full + 
      theme(
        legend.position = "none",
        plot.margin = margin(0,0,0,0),
        aspect.ratio = 1
      ),
    
    cPCoA_plot_strep + theme(
      legend.position = "none",
      plot.margin = margin(0,7.5,0,0),
      aspect.ratio = 1),
    cPCoA_plot_chl + theme(
      legend.position = "none",
      plot.margin = margin(0,0,0,0),
      aspect.ratio = 1),
    rel_heights = c(1,1,1),
    rel_widths = c(1,1, 1),
    labels = c("a", ""),
    label_size = figlabel_size,
    label_fontface = "bold",
    label_y = c(1, 1),
    label_x = 0,
    align = "hv", axis = "tblr",
    nrow = 1
  ),
  rel_heights = c(0.2,1),
  rel_widths = c(1,1),
  labels = c("", ""),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1),
  label_x = 0,
  align = "hv", axis = "tblr",
  nrow = 1
)
p_cpcoa

ggsave(
  filename = paste0(figures_combined.dir, "flask/figure_flask_full_cpcoa.pdf"),
  plot = p_cpcoa,
  width = full_page_width, height = 45, units = "mm", dpi = 600
)


# dendrogram + alluvial plot
dendrogram_alluplot_16S <- combine_dendrogram_alluvial(
  alluvial_plot   = alluplot_16S_p +
  scale_y_continuous(expand = c(0,0), breaks = seq(0,1,0.1), limits = c(0,1)),
  dendrogram_plot = dendrogram_plot_average_16S,
  dend_position   = "top",
  dend_height     = 0.15,
  strip_alluvial_x = TRUE,
  legend          = "omit",
  legend_source   = "both",       
  legend_position = "bottom",           
  alluvial_margins    = ggplot2::margin(0, 0, 0, 0, unit = "cm"),
  dendrogram_margins    = ggplot2::margin(0, 0, 0.15, 0, unit = "cm"),
  outer_margins    = ggplot2::margin(0.2, 0.2, 0.2, 0.2, unit = "cm"),
  align = "panel",
  x_expand_zero = TRUE,
  align_x_centers = TRUE,
  leaf_order = leaf_order16S,
  overwrite_x_scales = TRUE,
  dend_limits_left = -2.05,  
  dend_limits_right = 0.2
) 
legend_alluplot_16S <- ggpubr::get_legend(alluplot_16S_p + 
                                            guides(
                                              fill = guide_legend(ncol =2, title = "Family")))


legend_dendrogram_16S <- ggpubr::get_legend(
  dendrogram_plot_average_16S + 
    guides(fill = guide_legend(ncol = 2), color = guide_legend(ncol = 2), size = guide_legend(nrow = 3)) + 
    theme(legend.position = "right", 
          legend.box = "vertical",
          legend.title.position = "top",
          plot.margin = margin(0,0,0,0))
)

p_allu <- plot_grid(
  plot_grid(
    as.ggplot(dendrogram_alluplot_16S),
    plot_grid(
      # legend_dendrogram_16S,
      legend_alluplot_16S,
      rel_heights = c(1,1),
      rel_widths = c(1,1),
      ncol = 1,
      align = "hv", axis = "tblr"
    ),
    # rel_heights = c(1,1),
    rel_widths = c(1,0.75),
    ncol = 2,
    align = "hv", axis = "tblr"
  )
)

ggsave(
  filename = paste0(figures_combined.dir, "flask/figure_flask_alludendrogram.pdf"),
  plot = p_allu,
  width = full_page_width, height = 60, units = "mm", dpi = 600
)


p_enrichment <- plot_grid(
  flask_enrichment_lineplot +
    guides(fill = guide_legend(nrow = 3, title = "Enrichment compartment"), 
           color = guide_legend(nrow =3, title = "Enrichment compartment")) +
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.title.position = "top",
      plot.margin = margin(0,0,0,0)
    ),
  rel_heights = c(1),
  rel_widths = c(1),
  labels = c("", "", "c", "d"),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1,1),
  label_x = 0,
  align = "hv", axis = "tblr",
  nrow = 1
)
p_enrichment
ggsave(
  filename = paste0(figures_combined.dir, "flask/figure_flask_enrichment_lineplot.pdf"),
  plot = p_enrichment,
  width = 0.97*full_page_width, height = 62, units = "mm", dpi = 600
)


p_enrichment <- plot_grid(
  flask_enrichment_lineplot +
    guides(fill = guide_legend(ncol = 1, title = "Enrichment compartment"), 
           color = guide_legend(ncol = 1, title = "Enrichment compartment")) +
    theme(
      legend.position = "none",
      legend.box = "vertical",
      legend.title.position = "top",
      plot.margin = margin(0,0,5,5)
    ),
  rel_heights = c(1),
  rel_widths = c(1),
  labels = c("", "", "c", "d"),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1,1),
  label_x = 0,
  align = "hv", axis = "tblr",
  nrow = 1
)
p_enrichment
ggsave(
  filename = paste0(figures_combined.dir, "flask/figure_flask_enrichment_lineplot_nolegend.pdf"),
  plot = p_enrichment,
  width = 0.95*full_page_width, height = 62, units = "mm", dpi = 600
)

p_boxplot <- 
    boxplot_p_16S_all + 
      theme(
        legend.position = "none",
        plot.margin = margin(0,0,0,0),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        aspect.ratio = 115/88
      )
p_boxplot

ggsave(
  filename = paste0(figures_combined.dir, "flask/figure_flask_full_boxplot_v2.pdf"),
  plot = p_boxplot,
  width = 88 , height = 115, units = "mm", dpi = 600
)


