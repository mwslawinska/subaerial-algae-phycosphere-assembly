######################
# Figure 3 - soil experiment
# v3
# beta diversities, bacteria + fungi
# BC-dissimilarity from dark, deep soil and corresponding alluvial plots below for bacteria and fungi

######################
set.seed(360)
#
######################
# with color
######################
# 16S
# cPCoA and variance barplot
######################
######################
# for calculating the influence of chlorophyll
common_samples <- read.table(paste0(output_soil.dir, "common_soil_samples.tsv"), sep = "\t", quote = "", header = T, check.names = F) %>%
  mutate(PotID = case_when(
    grepl("^\\d+_\\d+_\\d+_d\\d+$", SampleID) ~ sub("^(\\d+_\\d+)_.*", "\\1", SampleID),
    grepl("^[A-Z]_\\d+", SampleID) ~ sub("^([A-Z]_\\d+)_.*", "\\1", SampleID),
    TRUE ~ SampleID  # fallback if nothing matches, keeps it as-is
  )) 

observations_perpot <- read.table(file = paste0(output_soil_chl.dir, "total_chlorophyll_content_perpot.tsv"), sep = "\t", quote = "", header = T, check.names = F)%>%
  filter(PotID %in% common_samples$PotID) %>%
  dplyr::select(-Timepoint) %>%
  unique() %>%
  # change the names of Treatments to be consistent with other plots
  mutate(
    Treatment = Treatment %>%
      # Clean up "no alga control" capitalization
      gsub("^no", "No", ., ignore.case = TRUE) %>%
      
      # Remove MEL codes like "(MEL 1030 B)" or "(MEL 1122 B)"
      gsub("\\s*\\(MEL\\s*\\d+\\s*B\\)", "", .) %>%
      
      # Fix spacing
      trimws() %>%
      
      # Fix specific replacements 
      recode(
        "Chlamydomonas reinhardtii (CC-1690)" = "C. reinhardtii (CC-1690)",
        "Chlamydomonas sp." = "L. mokradensis",
        "Chlorosarcina cf." = "Rhexinema sp.",
        "Pleurastrum sp." = "H. basiliensis",
        "Microthamnion sp." = "Microthamnion sp.",
        "Klebsormidium sp." = "Klebsormidium sp.",
        "Spirogloea muscicola" = "S. muscicola",
        "Stichococcus sp." = "Mesotaenium sp.",
        "Actinotaenium globosum" = "Cosmarium sp.",
        "Cylindrocystis sp." = "Actinotaenium sp."
      )
  )

# order Treatments 
observations_perpot$Treatment <- factor(observations_perpot$Treatment, 
levels = legend_order[legend_order != "Input CAS"])

# with a standard deviation per treatment
observations_perpot <- observations_perpot %>%
  group_by(Treatment) %>%
  dplyr::summarise(
    Chl_mean = mean(Chl_tot_per_g_soil, na.rm = TRUE),
    Chl_sd = sd(Chl_tot_per_g_soil, na.rm = TRUE),
    Chl_se = sd(Chl_tot_per_g_soil, na.rm = TRUE) / sqrt(n()),  # SE = SD / sqrt(n)
    .groups = "drop"
  )


observations_perpot <- observations_perpot %>% 
# for dark and deep soil samples, 0 (to avoid negative values)
dplyr::select(Treatment, Chl_mean) %>%
mutate(Treatment_layer = paste0(Treatment, ", surface"),
  Chl_mean = ifelse(Treatment == "No alga control, dark", 0, Chl_mean)) %>% 
  rbind(data.frame(Treatment = c("No alga control, dark", "No alga control, day/night"),
  Treatment_layer = c("No alga control, dark, deep", "No alga control, day/night, deep"),
  Chl_mean = c(0,0)))
# Load necessary data (preprocessed before)

# rarefied matrix
average_raref_matrix <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)


# mapping_filtered
mapping_filtered4phyloseq_16S <- read.table(file = paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping_filtered4phyloseq_16S$SampleID <- as.character(mapping_filtered4phyloseq_16S$SampleID)

extended_sample_data <- mapping_filtered4phyloseq_16S %>%
  mutate(
  Alga_presence = ifelse(Treatment %in% c("Input CAS", 
  "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"),
  Algae_group = ifelse(Treatment %in% c("Input CAS", 
  "No alga control, dark", "No alga control, day/night"), "No alga control", Algae_group))

# no input
extended_sample_data <- extended_sample_data %>%
  filter(Treatment != "Input CAS")

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]


######################
# PCoA on samples without input
#
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data) %>%
  left_join(observations_perpot)

#####################
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Soil_layer, Algae_group, Alga_presence, Treatment_layer, Light, Chl_mean, PotID) 
sqrt_transform <- T

# Treatment and soil layer together as Treatment layer
# How much variance is explained by which parameter? --> unadjusted, each parameter is tested alone
parameters_names <- c("Treatment_layer", "Algae_group", "Alga_presence", "Light", "Chl_mean")

# Pre-allocate the output dataframe with the correct types and length
variance_df <- data.frame(Parameter = character(length(parameters_names)), 
                          Variance_explained = numeric(length(parameters_names)), 
                          pvalue = numeric(length(parameters_names)), 
                          stringsAsFactors = FALSE)

# Loop over the parameters
for(par_idx in seq_along(parameters_names)){
  parameter_name <- parameters_names[par_idx]
  
  # Construct the formula correctly using paste() and as.formula()
  cpcoa.formula <- as.formula(paste("bc_dmat_average ~", parameter_name))
  
  # Run the constrained analysis of principal coordinates (adjust these arguments as needed)
  capscale.gen <- capscale(cpcoa.formula,
                           data = design_subset_cpcoa,
                           add = FALSE,         # set to FALSE to not add a constant to make distances Euclidean
                           sqrt.dist = sqrt_transform)
set.seed(360)  
  # Perform ANOVA-like permutation analysis
  # perm_anova.gen <- anova.cca(capscale.gen, permutations = how(nperm = 5000))
  perm_design <- how(nperm = 5000)
setBlocks(perm_design) <- design_subset_cpcoa$PotID

perm_anova.gen <- anova.cca(
  capscale.gen,
  permutations = perm_design
)

  # Generate variability table to calculate confidence intervals for the variance
  var_tbl.gen <- variability_table(capscale.gen)
  
  # Calculate eigenvalues (percentage variance per axis)
  eigenvalues.cpcoa <- round(capscale.gen$CCA$eig / sum(capscale.gen$CCA$eig), 4) * 100
  
  # Calculate the variance explained using two methods
  variance1 <- capscale.gen$CCA$tot.chi / capscale.gen$tot.chi
  variance2 <- var_tbl.gen["constrained", "proportion"]
  
  # Check if both methods agree, otherwise throw an error
  if(variance1 != variance2){
    stop("ERROR: Variance estimates do not match.")
  }
  
  # Store results in the output dataframe (multiplied by 100 to express as a percentage)
  variance_df[par_idx, "Parameter"] <- parameter_name
  variance_df[par_idx, "Variance_explained"] <- variance2 * 100
  variance_df[par_idx, "pvalue"] <- perm_anova.gen[1, 4]
}

sum_variance_explained <- sum(variance_df$Variance_explained)
variance_df[nrow(variance_df)+1,"Parameter"] <- "Residual"
variance_df[nrow(variance_df),"Variance_explained"] <- 100-sum_variance_explained

variance_df$Parameter <- factor(variance_df$Parameter, levels = c("Residual", "Alga_presence", "Algae_group", 
"Treatment_layer", "Light", "Chl_mean"))
levels(variance_df$Parameter) <- c("Residual", "Alga presence", "Algal class", 
"Treatment, soil layer", "Light regime", "Chlorophyll content")

variance_df <- arrange(variance_df, -Variance_explained)

write.table(variance_df, paste0(figures_combined.dir, "soil/variance_df_16S.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)


#####################
# Do bacterial communities in algal phycospheres differ from each other and
# from no alga controls in the same conditions (day/night, nsurface soil)?
# accounting for non-independence of subsamples (PotID) or not
# Only on day/night, surface soil samples to avoid confounding factors.
subset_phycosphere <- design_subset_cpcoa %>%
  filter(
    Treatment != "No alga control, dark",
    Soil_layer == "surface",
    Light == "day/night"
  )

phyco_ids <- subset_phycosphere$SampleID

bc_phyco <- as.dist(
  as.matrix(bc_dmat_average)[phyco_ids, phyco_ids]
)


adonis_host <- adonis2(
  bc_phyco ~ Treatment,
  data = subset_phycosphere,
  permutations = 9999,
  by = "margin",
  strata = subset_phycosphere$PotID
) 


adonis_table <- as.data.frame(adonis_host) %>%
  tibble::rownames_to_column("Parameter") %>%
  filter(Parameter != "Total") %>%
  dplyr::select(
    Parameter,
    Df,
    R2,
    `Pr(>F)`
  ) %>%
  dplyr::rename(
    Variance_explained = R2,
    pvalue = `Pr(>F)`
  ) %>%
  mutate(
    Variance_explained = Variance_explained * 100
  )
write.table(
  adonis_table,
  paste0(figures_combined.dir, "soil/adonis2_16S.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

adonis_host <- adonis2(
  bc_phyco ~ Treatment,
  data = subset_phycosphere,
  permutations = 9999,
  by = "margin"
) 


adonis_table <- as.data.frame(adonis_host) %>%
  tibble::rownames_to_column("Parameter") %>%
  filter(Parameter != "Total") %>%
  dplyr::select(
    Parameter,
    Df,
    R2,
    `Pr(>F)`
  ) %>%
  dplyr::rename(
    Variance_explained = R2,
    pvalue = `Pr(>F)`
  ) %>%
  mutate(
    Variance_explained = Variance_explained * 100
  )
write.table(
  adonis_table,
  paste0(figures_combined.dir, "soil/adonis2_nopotsstrata_16S.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)



#######################
# CPCoA
cpcoa.formula <- formula(bc_dmat_average ~ Treatment_layer)

capscale.gen <- capscale(cpcoa.formula,
                         data=design_subset_cpcoa,
                         add=F, #set to F to not add a constant to make distances Euclidean
                         sqrt.dist=sqrt_transform)

# ANOVA-like permutation analysis
set.seed(360)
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

cpcoa_bc_frame_average_subset_16S <- data.frame(capscale.gen$CCA$wa,
                                                SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data) 


# calculate centroids per condition and joining segments
centroids_16S <- aggregate(cbind(cpcoa_bc_frame_average_subset_16S$CAP1, cpcoa_bc_frame_average_subset_16S$CAP2) ~ Treatment_layer, data=cpcoa_bc_frame_average_subset_16S, FUN=mean)
segments_16S <- merge(cpcoa_bc_frame_average_subset_16S, setNames(centroids_16S, c('Treatment_layer','seg_x','seg_y')), by='Treatment_layer', sort=FALSE)

cPCoA_plot_16S <- ggplot(cpcoa_bc_frame_average_subset_16S, aes(x = CAP1, y = CAP2, 
                                                                fill = Treatment, color = Treatment, shape = Soil_layer)) +
  # section for centroids and segments
  geom_segment(data=segments_16S, mapping=aes(xend=seg_x, yend=seg_y, 
                                              color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(size = pcoa_size,
             alpha = 0.75, stroke = stroke_size) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("surface" = 21, "deep" = 23)) +
  main_theme_paper_beta +
  # scale_x_continuous(limits = c(-0.3, 0.3), breaks = seq(-0.3, 0.3, 0.15), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.3, 0.3),breaks = seq(-0.3, 0.3, 0.15), expand = c(0,0), labels = function(y) round(y, 2)) +
  theme(aspect.ratio=1/1, 
        legend.position = "bottom", 
        legend.title.position = "top",
        legend.box = "horizontal",
        legend.text = element_text(margin = margin(b = 0, t = 0))) +        # reduces height of individual legend keys) +
  guides(color = guide_legend(nrow = 6, title = "Treatment"), 
         fill = guide_legend(nrow = 6, title = "Treatment"),
         shape = guide_legend(title = "Soil layer", nrow =2)) +
  labs(fill = "Treatment", color = "Treatment", shape = "Soil layer",
       title = paste0("~ Treatment, soil layer; \n explained variance = ", format(100 * variance, digits = 3), " %; ",
                      "P = ",format(p.val, digits = 2)))

# cPCoA_plot_16S


######################
# 16S
# BC-dissimilarity from soil, boxplot
######################
######################
set.seed(360)

# rarefied matrix
average_raref_matrix_main <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix_main <- as.matrix(average_raref_matrix_main)

# mapping_filtered
mapping_filtered4phyloseq_16S <- read.table(file = paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping_filtered4phyloseq_16S$SampleID <- as.character(mapping_filtered4phyloseq_16S$SampleID)

extended_sample_data <- mapping_filtered4phyloseq_16S %>%
  mutate(Treatment_color = Treatment) %>%
  mutate(
  Alga_presence = ifelse(Treatment %in% c("Input CAS", 
  "No alga control, dark", "No alga control, day/night"), "No alga", "alga")) %>%
  filter(Treatment != "Input CAS")

average_raref_matrix_main <- average_raref_matrix_main[,colnames(average_raref_matrix_main) %in% extended_sample_data$SampleID]


######################
# Create an average deep dark soil sample for comparisons
######################
# get samples with reference soil (dark, deep soil) 
ref_soil_samples <- extended_sample_data %>%
  filter(Treatment_layer == "No alga control, dark, deep")

# subset the average_raref_matrix to the deep dark soil samples
idx  <- colnames(average_raref_matrix_main) %in% ref_soil_samples$SampleID
ref_sample <- average_raref_matrix_main[,idx]
# calculate the average rowwise (counts in an averaged, reference soil sample to avoid multiple comparisons)
ref_sample_rownames <- rownames(ref_sample)
ref_sample_means <- rowMeans(ref_sample)
ref_sample <- matrix(data = ref_sample_means)
colnames(ref_sample) <- "ref_sample"
rownames(ref_sample) <- ref_sample_rownames

######################
# join the ref sample to the average_raref_matrix
average_raref_matrix <- cbind(ref_sample, average_raref_matrix_main)

# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")
bc_dmat_average <- as.matrix(bc_dmat_average)


# Subset the distance matrix to have a matrix without the ref_sample
rownames(bc_dmat_average) == colnames(bc_dmat_average)
bc_dmat_average_samples <- bc_dmat_average[extended_sample_data$SampleID, extended_sample_data$SampleID]

# Calculate distances from each surface sample to all reference soil samples
distance_from_soil <- sapply(extended_sample_data$SampleID, function(sample_id) {
  distance <- bc_dmat_average[sample_id, "ref_sample"]
  return(distance)
})

# Create a data frame with the results
distance_results <- data.frame(
  SampleID = names(distance_from_soil),
  Distance_from_soil = distance_from_soil
) %>%
  left_join(extended_sample_data) %>%
  mutate(Pot_number = str_extract(PotID, "(?<=_).*")) %>%
  mutate(Pot_number = case_when(
    Pot_number == "4" ~ "1",
    Pot_number == "5" ~ "2",
    Pot_number == "6" ~ "3",
    TRUE ~ Pot_number
  )) 

summary_distance_results <- distance_results %>%
  group_by(PotID, Treatment, Treatment_layer, Treatment_color, Pot_number) %>%
  dplyr::summarize(
    mean_distance = mean(Distance_from_soil),
    sd_distance = sd(Distance_from_soil),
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
# 1. One-sample Wilcoxon tests, compare to deep dark soil
#    with adjustment for multiple comparisons (using the BH method)


reference_group <- distance_results %>%
  filter(Treatment_layer == "No alga control, dark, deep")

# Initialize a list to store results
wilcox_results <- list()

# Get unique treatments excluding the reference
treatments <- unique(distance_results$Treatment_layer)
treatments <- treatments[treatments != "No alga control, dark, deep"]

# Perform Wilcoxon rank-sum test for each treatment against the reference
for (treatment in treatments) {
  treatment_group <- distance_results %>%
    filter(Treatment_layer == treatment)
  
  # Compare treatment's distances to ref_sample vs. reference group's distances to ref_sample
  test_result <- wilcox.test(treatment_group$Distance_from_soil,
                             reference_group$Distance_from_soil,
                             alternative = "two.sided",
                             exact = FALSE) # exact = FALSE for large samples
  
  wilcox_results[[treatment]] <- data.frame(
    Treatment_layer = treatment,
    p.value = test_result$p.value
  )
}

# Combine results into a dataframe
wilcox_results_df <- do.call(rbind, wilcox_results)

# Adjust p-values for multiple comparisons
wilcox_results_df$p.adj <- p.adjust(wilcox_results_df$p.value, method = "BH")



######################
# 2. Re-ordering and plotting the boxplot as specified
#    - Order:  reference ("no alga control, dark, deep") first,
#              then treatments not significantly different (ordered by mean distance),
#              then treatments that are significantly different (ordered by mean distance).
#    - Add a vertical dashed line between non-significant and significant groups.
#    - Add a horizontal line at the mean distance of the reference.
######################

# Define your reference treatment label
ref <- "No alga control, dark, deep"

# Compute mean distance per treatment
mean_dists <- distance_results %>%
  group_by(Treatment_layer, Treatment) %>%
  dplyr::summarise(mean_distance = mean(Distance_from_soil, na.rm = TRUE))

# Merge with Wilcoxon significance info (use adjusted p-values)
wilcox_sig <- wilcox_results_df %>%
  dplyr::select(Treatment_layer, p.adj) %>%
  mutate(significance = ifelse(p.adj < 0.05, "significant", "not_significant"))

# Merge the two
order_data <- mean_dists %>%
  left_join(wilcox_sig, by = "Treatment_layer")

# Separate out the reference, non-significant, and significant treatments:
non_sig <- order_data %>%
  filter(Treatment_layer != ref, significance == "not_significant") %>%
  arrange(mean_distance)

sig <- order_data %>%
  filter(Treatment_layer != ref, significance == "significant") %>%
  arrange(mean_distance)

# Create a new factor ordering:
new_order <- c(ref, non_sig$Treatment_layer, sig$Treatment_layer)

# Update treatment_distance_results so that Treatment_layer is an ordered factor:
distance_results_16S <- distance_results %>%
  mutate(Treatment_layer = factor(Treatment_layer, levels = new_order))

# Compute the x-position at which the transition occurs
# The reference is first; then non_sig treatments come next.
n_non_sig <- nrow(non_sig)
# The vertical dashed line will be drawn after the last non-significant treatment,
# i.e. at x = (1 [ref] + n_non_sig) + 0.5
vline_position <- (1 + n_non_sig) + 0.5

# Calculate the mean distance of the reference (to plot a horizontal line)
ref_mean_16S <- distance_results_16S %>%
  filter(Treatment_layer == ref) %>%
  summarise(ref_mean = mean(Distance_from_soil, na.rm = TRUE)) %>%
  pull(ref_mean)

# Create significance labels for significant treatments
sig_labels_16S <- order_data %>%
  mutate(label = case_when(
    p.adj > 0.05 ~ "ns",
    p.adj <= 0.05 & p.adj > 0.01 ~ "*",
    p.adj <= 0.01 & p.adj > 0.001 ~ "**",
    p.adj <= 0.001 & p.adj > 0.0001 ~ "***",
    p.adj <= 0.0001 ~ "****",
    TRUE ~ NA
  ))  


# Create the boxplot 
BC_boxplot_16S <- ggplot(distance_results_16S, aes(x = Treatment_layer, y = Distance_from_soil)) +
  geom_boxplot(aes(color = Treatment_color), outlier.shape = NA, width = 0.5, linewidth = 0.5) +
  geom_jitter(aes(fill = Treatment_color, color = Treatment_color, shape = Soil_layer), width = 0.2, height = 0, alpha = 0.75, size = point_size, stroke = stroke_size) +
  geom_hline(yintercept = ref_mean_16S, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_vline(xintercept = vline_position, linetype = "dashed", color = "black", linewidth = 0.5) +
  geom_text(data = sig_labels_16S, aes(x = Treatment_layer, y = max(distance_results_16S$Distance_from_soil) + 0.025, label = label), 
            size = matching_size7, color = "black") +
  scale_shape_manual(values = c("surface" = 21, "deep" = 23)) +
  scale_y_continuous(expand = c(0,0), breaks = seq(0.25,0.875,0.125), limits = c(0.2,0.925)) +
  guides(fill = guide_legend(nrow = 6, title = "Treatment"), color = guide_legend(nrow = 6, title = "Treatment"),
         shape = guide_legend(nrow = 2, title = "Soil layer")) +
  labs(y = "Bray–Curtis dissimilarity",
       x = "Treatment") +
  main_theme_paper +
  theme(
    axis.text.x = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(.7,.25)
  ) +
  scale_fill_manual(values = pal_treatments_ref, breaks = str_wrap(legend_order_ref), labels = legend_labels_clean_ref) +
  scale_color_manual(values = pal_treatments_ref, breaks = str_wrap(legend_order_ref), labels = legend_labels_clean_ref) 


######################
######################
# ITS
# BC-dissimilarity from soil, boxplot
######################
######################

# rarefied matrix
average_raref_matrix_main <- read.table(paste0(output_soil_ITS.dir, "average_raref_matrix_soil_1500_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix_main <- as.matrix(average_raref_matrix_main)

# mapping_filtered
mapping_filtered4phyloseq_ITS <- read.table(file = paste0(output_soil_ITS.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping_filtered4phyloseq_ITS$SampleID <- as.character(mapping_filtered4phyloseq_ITS$SampleID)

extended_sample_data <- mapping_filtered4phyloseq_ITS %>%
  mutate(Treatment_color = Treatment) %>%
  mutate(
  Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", 
  "No alga control, day/night"), "No alga", "Alga"),
  Algae_group = ifelse(Treatment %in% c("Input CAS", 
  "No alga control, dark", "No alga control, day/night"), "No alga control", Algae_group)) %>%
  filter(Treatment != "Input CAS")

average_raref_matrix_main <- average_raref_matrix_main[,colnames(average_raref_matrix_main) %in% extended_sample_data$SampleID]


######################
# Create an average deep dark soil sample for comparisons
######################
# get samples with reference soil (dark, deep soil) 
ref_soil_samples <- extended_sample_data %>%
  filter(Treatment_layer == "No alga control, dark, deep")

# subset the average_raref_matrix to the deep dark soil samples
idx  <- colnames(average_raref_matrix_main) %in% ref_soil_samples$SampleID
ref_sample <- average_raref_matrix_main[,idx]
# calculate the average rowwise (counts in an averaged, reference soil sample to avoid multiple comparisons)
ref_sample_rownames <- rownames(ref_sample)
ref_sample_means <- rowMeans(ref_sample)
ref_sample <- matrix(data = ref_sample_means)
colnames(ref_sample) <- "ref_sample"
rownames(ref_sample) <- ref_sample_rownames

######################
# join the ref sample to the average_raref_matrix
average_raref_matrix <- cbind(ref_sample, average_raref_matrix_main)

# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")
bc_dmat_average <- as.matrix(bc_dmat_average)


# Subset the distance matrix to have a matrix without the ref_sample
bc_dmat_average_samples <- bc_dmat_average[extended_sample_data$SampleID, extended_sample_data$SampleID]

# Calculate distances from each surface sample to all reference soil samples
distance_from_soil <- sapply(extended_sample_data$SampleID, function(sample_id) {
  distance <- bc_dmat_average[sample_id, "ref_sample"]
  return(distance)
})

# Create a data frame with the results
distance_results <- data.frame(
  SampleID = names(distance_from_soil),
  Distance_from_soil = distance_from_soil
) %>%
  left_join(extended_sample_data) %>%
  mutate(Pot_number = str_extract(PotID, "(?<=_).*")) %>%
  mutate(Pot_number = case_when(
    Pot_number == "4" ~ "1",
    Pot_number == "5" ~ "2",
    Pot_number == "6" ~ "3",
    TRUE ~ Pot_number
  )) 

summary_distance_results <- distance_results %>%
  group_by(PotID, Treatment, Treatment_layer, Treatment_color, Pot_number) %>%
  dplyr::summarize(
    mean_distance = mean(Distance_from_soil),
    sd_distance = sd(Distance_from_soil),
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
# 1. One-sample Wilcoxon tests, compare to deep dark soil
#    with adjustment for multiple comparisons (using the BH method)


reference_group <- distance_results %>%
  filter(Treatment_layer == "No alga control, dark, deep")

# Initialize a list to store results
wilcox_results <- list()

# Get unique treatments excluding the reference
treatments <- unique(distance_results$Treatment_layer)
treatments <- treatments[treatments != "No alga control, dark, deep"]

# Perform Wilcoxon rank-sum test for each treatment against the reference
for (treatment in treatments) {
  treatment_group <- distance_results %>%
    filter(Treatment_layer == treatment)
  
  # Compare treatment's distances to ref_sample vs. reference group's distances to ref_sample
  test_result <- wilcox.test(treatment_group$Distance_from_soil,
                             reference_group$Distance_from_soil,
                             alternative = "two.sided",
                             exact = FALSE) # exact = FALSE for large samples
  
  wilcox_results[[treatment]] <- data.frame(
    Treatment_layer = treatment,
    p.value = test_result$p.value
  )
}

# Combine results into a dataframe
wilcox_results_df <- do.call(rbind, wilcox_results)

# Adjust p-values for multiple comparisons
wilcox_results_df$p.adj <- p.adjust(wilcox_results_df$p.value, method = "BH")



######################
# 2. Re-ordering and plotting the boxplot as specified
#    - Order:  reference ("no alga control, dark, deep") first,
#              then treatments not significantly different (ordered by mean distance),
#              then treatments that are significantly different (ordered by mean distance).
#    - Add a vertical dashed line between non-significant and significant groups.
#    - Add a horizontal line at the mean distance of the reference.
######################

# Define your reference treatment label
ref <- "No alga control, dark, deep"

# Compute mean distance per treatment
mean_dists <- distance_results %>%
  group_by(Treatment_layer, Treatment) %>%
  dplyr::summarise(mean_distance = mean(Distance_from_soil, na.rm = TRUE))

# Merge with Wilcoxon significance info (use adjusted p-values)
wilcox_sig <- wilcox_results_df %>%
  dplyr::select(Treatment_layer, p.adj) %>%
  mutate(significance = ifelse(p.adj < 0.05, "significant", "not_significant"))

# Merge the two
order_data <- mean_dists %>%
  left_join(wilcox_sig, by = "Treatment_layer")

# Separate out the reference, non-significant, and significant treatments:
non_sig <- order_data %>%
  filter(Treatment_layer != ref, significance == "not_significant") %>%
  arrange(mean_distance)

sig <- order_data %>%
  filter(Treatment_layer != ref, significance == "significant") %>%
  arrange(mean_distance)

# Create a new factor ordering:
new_order <- c(ref, non_sig$Treatment_layer, sig$Treatment_layer)

# Update treatment_distance_results so that Treatment_layer is an ordered factor:
distance_results_ITS <- distance_results %>%
  mutate(Treatment_layer = factor(Treatment_layer, levels = new_order))

# Compute the x-position at which the transition occurs
# The reference is first; then non_sig treatments come next.
n_non_sig <- nrow(non_sig)
# The vertical dashed line will be drawn after the last non-significant treatment,
# i.e. at x = (1 [ref] + n_non_sig) + 0.5
vline_position <- (1 + n_non_sig) + 0.5

# Calculate the mean distance of the reference (to plot a horizontal line)
ref_mean_ITS <- distance_results_ITS %>%
  filter(Treatment_layer == ref) %>%
  dplyr::summarise(ref_mean = mean(Distance_from_soil, na.rm = TRUE)) %>%
  pull(ref_mean)

# Create significance labels for significant treatments
sig_labels_ITS <- order_data %>%
  mutate(label = case_when(
    p.adj > 0.05 ~ "ns",
    p.adj <= 0.05 & p.adj > 0.01 ~ "*",
    p.adj <= 0.01 & p.adj > 0.001 ~ "**",
    p.adj <= 0.001 & p.adj > 0.0001 ~ "***",
    p.adj <= 0.0001 ~ "****",
    TRUE ~ NA
  ))  


# Create the boxplot 

BC_boxplot_ITS <- ggplot(distance_results_ITS, aes(x = Treatment_layer, y = Distance_from_soil)) +
  geom_boxplot(aes(color = Treatment_color), outlier.shape = NA, width = 0.5, linewidth = 0.5) +
  geom_jitter(aes(fill = Treatment_color, color = Treatment_color, shape = Soil_layer), width = 0.2, height = 0, alpha = 0.75, size = point_size, stroke = stroke_size) +
  geom_hline(yintercept = ref_mean_ITS, linetype = "solid", color = "black", linewidth = 0.5) +
  geom_vline(xintercept = vline_position, linetype = "dashed", color = "black", linewidth = 0.5) +
  geom_text(data = sig_labels_ITS, aes(x = Treatment_layer, y = max(distance_results_ITS$Distance_from_soil) + 0.05, label = label), 
            size = matching_size7, color = "black") +
  scale_shape_manual(values = c("surface" = 21, "deep" = 23)) +
  scale_y_continuous(expand = c(0,0), breaks = seq(0.25,0.875,0.125), limits = c(0.25,0.875)) +
  guides(fill = guide_legend(nrow = 6, title = "Treatment"), color = guide_legend(nrow = 6, title = "Treatment"),
         shape = guide_legend(nrow = 2, title = "Soil layer")) +
  labs(y = "Bray–Curtis dissimilarity",
       x = "Treatment") +
  main_theme_paper +
  theme(
    axis.text.x = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(.7,.2)
  ) +
  scale_fill_manual(values = pal_treatments_ref, breaks = str_wrap(legend_order_ref), labels = legend_labels_clean_ref) +
  scale_color_manual(values = pal_treatments_ref, breaks = str_wrap(legend_order_ref), labels = legend_labels_clean_ref) 

# BC_boxplot_ITS

######################
######################
# ITS
# cPCoA and variance barplot
######################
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
  mutate(
  Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", 
  "No alga control, day/night"), "No alga", "Alga"),
  Algae_group = ifelse(Treatment %in% c("Input CAS", 
  "No alga control, dark", "No alga control, day/night"), "Unplanted", Algae_group))

# no input
extended_sample_data <- extended_sample_data %>%
  filter(Treatment != "Input CAS")

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]


######################
# PCoA on samples without input
#
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data) %>%
  left_join(observations_perpot)

#####################
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Soil_layer, Algae_group, Alga_presence, Treatment_layer, Light, Chl_mean, PotID) 
sqrt_transform <- T


# Treatment and soil layer together as Treatment layer
# How much variance is explained by which parameter?
parameters_names <- c("Treatment_layer", "Algae_group", "Alga_presence", "Light", "Chl_mean")

# Pre-allocate the output dataframe with the correct types and length
variance_df <- data.frame(Parameter = character(length(parameters_names)), 
                          Variance_explained = numeric(length(parameters_names)), 
                          pvalue = numeric(length(parameters_names)), 
                          stringsAsFactors = FALSE)

# Loop over the parameters
for(par_idx in seq_along(parameters_names)){
  parameter_name <- parameters_names[par_idx]
  
  # Construct the formula correctly using paste() and as.formula()
  cpcoa.formula <- as.formula(paste("bc_dmat_average ~", parameter_name))
  
  # Run the constrained analysis of principal coordinates (adjust these arguments as needed)
  capscale.gen <- capscale(cpcoa.formula,
                           data = design_subset_cpcoa,
                           add = FALSE,         # set to FALSE to not add a constant to make distances Euclidean
                           sqrt.dist = sqrt_transform)
 set.seed(360) 
  # Perform ANOVA-like permutation analysis
  # perm_anova.gen <- anova.cca(capscale.gen, permutations = how(nperm = 5000))
    perm_design <- how(nperm = 5000)
setBlocks(perm_design) <- design_subset_cpcoa$PotID
perm_anova.gen <- anova.cca(
  capscale.gen,
  permutations = perm_design
)
  # Generate variability table to calculate confidence intervals for the variance
  var_tbl.gen <- variability_table(capscale.gen)
  
  # Calculate eigenvalues (percentage variance per axis)
  eigenvalues.cpcoa <- round(capscale.gen$CCA$eig / sum(capscale.gen$CCA$eig), 4) * 100
  
  # Calculate the variance explained using two methods
  variance1 <- capscale.gen$CCA$tot.chi / capscale.gen$tot.chi
  variance2 <- var_tbl.gen["constrained", "proportion"]
  
  # Check if both methods agree, otherwise throw an error
  if(variance1 != variance2){
    stop("ERROR: Variance estimates do not match.")
  }
  
  # Store results in the output dataframe (multiplied by 100 to express as a percentage)
  variance_df[par_idx, "Parameter"] <- parameter_name
  variance_df[par_idx, "Variance_explained"] <- variance2 * 100
  variance_df[par_idx, "pvalue"] <- perm_anova.gen[1, 4]
}

sum_variance_explained <- sum(variance_df$Variance_explained)
variance_df[nrow(variance_df)+1,"Parameter"] <- "Residual"
variance_df[nrow(variance_df),"Variance_explained"] <- 100-sum_variance_explained

variance_df$Parameter <- factor(variance_df$Parameter, levels = c("Residual", "Alga_presence", "Algae_group", 
"Treatment_layer", "Light", "Chl_mean"))
levels(variance_df$Parameter) <- c("Residual", "Alga presence", "Algal class", 
"Treatment, soil layer", "Light regime", "Chlorophyll content")

variance_df <- arrange(variance_df, -Variance_explained)


write.table(variance_df, paste0(figures_combined.dir, "soil/variance_df_ITS.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
# CPCoA
cpcoa.formula <- formula(bc_dmat_average ~ Treatment_layer)

capscale.gen <- capscale(cpcoa.formula,
                         data=design_subset_cpcoa,
                         add=F, #set to F to not add a constant to make distances Euclidean
                         sqrt.dist=sqrt_transform)

# ANOVA-like permutation analysis
set.seed(360)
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

cpcoa_bc_frame_average_subset_ITS <- data.frame(capscale.gen$CCA$wa,
                                                SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data) 


# calculate centroids per condition and joining segments
centroids_ITS <- aggregate(cbind(cpcoa_bc_frame_average_subset_ITS$CAP1, cpcoa_bc_frame_average_subset_ITS$CAP2) ~ Treatment_layer, data=cpcoa_bc_frame_average_subset_ITS, FUN=mean)
segments_ITS <- merge(cpcoa_bc_frame_average_subset_ITS, setNames(centroids_ITS, c('Treatment_layer','seg_x','seg_y')), by='Treatment_layer', sort=FALSE)

cPCoA_plot_ITS <- ggplot(cpcoa_bc_frame_average_subset_ITS, aes(x = CAP1, y = CAP2, 
                                                                fill = Treatment, color = Treatment, shape = Soil_layer)) +
  # section for centroids and segments
  geom_segment(data=segments_ITS, mapping=aes(xend=seg_x, yend=seg_y, 
                                              color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(size = pcoa_size,
             alpha = 0.75, stroke = stroke_size) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("surface" = 21, "deep" = 23)) +
  main_theme_paper_beta +
  # scale_x_continuous(limits = c(-0.32, 0.32), breaks = seq(-0.3, 0.3, 0.15), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.32, 0.32),breaks = seq(-0.3, 0.3, 0.15), expand = c(0,0), labels = function(y) round(y, 2)) +
  theme(aspect.ratio=1/1, 
        legend.position = "bottom", 
        legend.title.position = "top",
        legend.box = "horizontal",
        legend.text = element_text(margin = margin(b = 0, t = 0))) +        # reduces height of individual legend keys) +
  guides(color = guide_legend(nrow = 6, title = "Treatment"), 
         fill = guide_legend(nrow = 6, title = "Treatment"),
         shape = guide_legend(title = "Soil layer", nrow =2)) +
  labs(fill = "Treatment", color = "Treatment", shape = "Soil layer",
       title = paste0("~ Treatment, soil layer; \n explained variance = ", format(100 * variance, digits = 3), " %; ",
                      "P = ",format(p.val, digits = 2)))

# cPCoA_plot_ITS

#####################
# Do fungal communities in algal phycospheres differ from each other and
# from no alga controls in the same conditions (day/night, nsurface soil)?
# accounting for non-independence of subsamples (PotID) or not
# Only on day/night, surface soil samples to avoid confounding factors.
subset_phycosphere <- design_subset_cpcoa %>%
  filter(
    Treatment != "No alga control, dark",
    Soil_layer == "surface",
    Light == "day/night"
  )

phyco_ids <- subset_phycosphere$SampleID

bc_phyco <- as.dist(
  as.matrix(bc_dmat_average)[phyco_ids, phyco_ids]
)


adonis_host <- adonis2(
  bc_phyco ~ Treatment,
  data = subset_phycosphere,
  permutations = 9999,
  by = "margin",
  strata = subset_phycosphere$PotID
) 


adonis_table <- as.data.frame(adonis_host) %>%
  tibble::rownames_to_column("Parameter") %>%
  filter(Parameter != "Total") %>%
  dplyr::select(
    Parameter,
    Df,
    R2,
    `Pr(>F)`
  ) %>%
  dplyr::rename(
    Variance_explained = R2,
    pvalue = `Pr(>F)`
  ) %>%
  mutate(
    Variance_explained = Variance_explained * 100
  )
write.table(
  adonis_table,
  paste0(figures_combined.dir, "soil/adonis2_ITS.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

adonis_host <- adonis2(
  bc_phyco ~ Treatment,
  data = subset_phycosphere,
  permutations = 9999,
  by = "margin"
) 


adonis_table <- as.data.frame(adonis_host) %>%
  tibble::rownames_to_column("Parameter") %>%
  filter(Parameter != "Total") %>%
  dplyr::select(
    Parameter,
    Df,
    R2,
    `Pr(>F)`
  ) %>%
  dplyr::rename(
    Variance_explained = R2,
    pvalue = `Pr(>F)`
  ) %>%
  mutate(
    Variance_explained = Variance_explained * 100
  )
write.table(
  adonis_table,
  paste0(figures_combined.dir, "soil/adonis2_nopotsstrata_ITS.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
######################
######################
# Combine plots
######################
######################


######################
# dendrogram on averages, 16S
######################

# Load necessary data (preprocessed before)

# rarefied matrix
average_raref_matrix <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)


# mapping_filtered
mapping_filtered4phyloseq_16S <- read.table(file = paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping_filtered4phyloseq_16S$SampleID <- as.character(mapping_filtered4phyloseq_16S$SampleID)

extended_sample_data <- mapping_filtered4phyloseq_16S %>%
  mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"),
  Group = paste(Algae_number, Soil_layer, sep = "_"))


average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]

######################
# average dendrogram
# --- 1 Group ASV matrix (mean within Group) ---
gp_mat <- create_grouped_matrix(
  asv_matrix = average_raref_matrix,
  metadata   = extended_sample_data,
  sample_col = "SampleID",
  group_col  = "Group",
  group_order = "metadata"  # or "alphabetical" or "custom"
)

# --- 2 Dendrogram (Bray + ward.D2 like thesis) ---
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

p_tree <- p_tree %>% ggtree::rotate(node = 18) %>% 
ggtree::rotate(node = 22) %>% 
ggtree::rotate(node = 23)

p_tree <- p_tree %>% ggtree::rotate(node = 19) %>% 
ggtree::rotate(node = 27) 

p_tree <- p_tree + geom_tiplab() +
  geom_text2(aes(subset = !isTip, label = node), color = "red")


leaf_order <- p_tree$data %>%
  dplyr::filter(isTip) %>%
  dplyr::arrange(y) %>%
  dplyr::pull(label)


# --- 3 Dendrogram plot (color tips by Treatment, shape by Soil_layer) ---
dendrogram_plot_average_16S <- phyloPal::plot_dendrogram(
  dend = dend,
  metadata = extended_sample_data,
  label_from = "Group",
  leaf_order = leaf_order,         
  color_by = "Treatment",
  color_palette = pal_treatments,          
  fill_by = "Treatment",
  fill_palette = pal_treatments,
  shape_by = "Soil_layer",
  shape_palette = c("bulk soil" = 22, "surface" = 21, "deep" = 23),
  orientation = "top", 
  theme_obj = main_theme_paper,
  guides_obj = ggplot2::guides(
    color = ggplot2::guide_legend(nrow = 7, title = "Treatment"),
    fill  = ggplot2::guide_legend(nrow = 7, title = "Treatment"),
    shape  = ggplot2::guide_legend(nrow = 7, title = "Soil layer")
  ),
  legend_position = "inside",
  legend_position_inside = c(0.75, 0.8)
)

leaf_order16S <- attr(dendrogram_plot_average_16S, "leaf_order")  


######################
# dendrogram on averages, ITS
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
  mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"),
  Group = paste(Algae_number, Soil_layer, sep = "_"))

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]

######################
# average dendrogram

# --- 1 Group ASV matrix (mean within Group) ---
gp_mat <- create_grouped_matrix(
  asv_matrix = average_raref_matrix,
  metadata   = extended_sample_data,
  sample_col = "SampleID",
  group_col  = "Group",
  group_order = "metadata"  # or "alphabetical" or "custom"
)

# --- 2 Dendrogram (Bray + ward.D2 like thesis) ---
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

p_tree <- p_tree %>% ggtree::rotate(node = 18) %>% 
ggtree::rotate(node = 19) %>% 
ggtree::rotate(node = 20) %>% 
ggtree::rotate(node = 22) 


p_tree <- p_tree + geom_tiplab() +
  geom_text2(aes(subset = !isTip, label = node), color = "red")

ggsave( 
  filename = paste0(figures_combined.dir, "soil/temps.pdf"),
  plot = p_tree,
  width = full_page_width*1.5, height = 120, units = "mm", dpi = 10
)

leaf_order <- p_tree$data %>%
  dplyr::filter(isTip) %>%
  dplyr::arrange(y) %>%
  dplyr::pull(label)

# --- 3 Dendrogram plot (color tips by Treatment, shape by Soil_layer) ---
dendrogram_plot_average_ITS <-  phyloPal::plot_dendrogram(
  dend = dend,
  metadata = extended_sample_data,
  label_from = "Group",
  leaf_order = leaf_order,         
  color_by = "Treatment",
  color_palette = pal_treatments,          
  fill_by = "Treatment",
  fill_palette = pal_treatments,
  shape_by = "Soil_layer",
  shape_palette = c("bulk soil" = 22, "surface" = 21, "deep" = 23),
  orientation = "top", 
  theme_obj = main_theme_paper,
  guides_obj = ggplot2::guides(
    color = ggplot2::guide_legend(nrow = 7, title = "Treatment"),
    fill  = ggplot2::guide_legend(nrow = 7, title = "Treatment"),
    shape  = ggplot2::guide_legend(nrow = 7, title = "Soil layer")
  ),
  legend_position = "inside",
  legend_position_inside = c(0.75, 0.8)
)

leaf_orderITS <- attr(dendrogram_plot_average_ITS, "leaf_order")  


######################
# Relative abundances - 16S
######################
asv_table_long_plus_16S <- read.table( file = paste0(output_soil_16S.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  mutate(
         Group = paste(Algae_number, Soil_layer, sep = "_")) 

asv_table_long_plus_16S$Treatment_layer <- factor(asv_table_long_plus_16S$Treatment_layer, levels = treatment_layer_legend_order)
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
# Relative abundances - ITS
######################
asv_table_long_plus_ITS <- read.table( file = paste0(output_soil_ITS.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  mutate(Group = paste(Algae_number, Soil_layer, sep = "_"))


asv_table_long_plus_ITS$Treatment_layer <- factor(asv_table_long_plus_ITS$Treatment_layer, levels = treatment_layer_legend_order)
asv_table_long_plus_ITS$Group <- factor(asv_table_long_plus_ITS$Group,
                                        levels = leaf_orderITS)

asv_table_long_plus_allu <-  prepare_alluvial_data(asv_table_long_plus_ITS,
tax_level = "Family",
group_col = c("Group"),
clean_taxonomy = TRUE
)

asv_table_long_plus_classified <-  classify_taxa_patterns(
  data = asv_table_long_plus_allu,
  tax_level = "Family",
  group_col = c("Group")
)

alluplot_ITS_p <- plot_alluvial(asv_table_long_plus_classified, 
custom_palette = fungi_tax_family_pal_allu,
tax_level = "Family", 
group_col = "Group",
theme_obj = main_theme_paper,
line_width = 0.2,
x_axis_label = "Treatment"
) + 
guides(fill = guide_legend(nrow = 42, title = "Family - fungi"))+
  theme(
    legend.key.size = unit(0.4, 'cm'))  


alluplot_ITS_dt <- asv_table_long_plus_classified


######################

# global legend
p_legend1 <- ggpubr::get_legend(
  cPCoA_plot_16S + 
    guides(fill = guide_legend(ncol = 4), color = guide_legend(ncol = 4)) +
    theme(legend.position = "top", plot.margin = margin(0,0,0,0))
)


######################
# pieces of the figure to combine into one final fgure in illustrator
######################

# 16S
# global legend
p_legend1 <- ggpubr::get_legend(
  cPCoA_plot_16S + 
    guides(fill = guide_legend(nrow = 2), color = guide_legend(nrow = 2)) +
    theme(legend.position = "top", plot.margin = margin(0,0,0,0))
)
# panels BC-dissimilarity boxplot + CPCoAs
BC_cpcoa_var_16S <- plot_grid(
  # BC boxplot with legend inside to save some space
  
  cPCoA_plot_16S + theme(
    legend.position = "none",
    plot.margin = margin(0,5,0,0)),
  BC_boxplot_16S + 
  theme(aspect.ratio = 1 / 2.75,
                         axis.title.x = element_blank(),
                         axis.ticks.x = element_blank(),
                         axis.text.x = element_blank(),
                         legend.position = "none", plot.margin = margin(0,0,0,0)),
  labels = c("a", "b"),
  rel_widths = c(1,3),
  rel_heights = c(1, 1),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1,1),
  label_x = 0,
  align = "hv", axis = "tblr",
  ncol = 2
)


# ITS
BC_cpcoa_var_ITS <- plot_grid(
  cPCoA_plot_ITS + theme(legend.position = "none",plot.margin = margin(0,5,0,0)),
  BC_boxplot_ITS + theme(aspect.ratio = 1 / 2.75,
                         axis.title.x = element_blank(),
                         axis.ticks.x = element_blank(),
                         axis.text.x = element_blank(),
                         legend.position = "none", plot.margin = margin(0,0,0,0)),
  labels = c("c", "d"),
  rel_widths = c(1,3),
  rel_heights = c(1,1),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1,1),
  label_x = 0,
  align = "hv", axis = "tblr",
  ncol = 2
)

# Final figure with labeled panels
p_figure <- plot_grid(
  p_legend1, 
  BC_cpcoa_var_16S,
  BC_cpcoa_var_ITS,
  rel_heights = c(0.25,1,1),
  nrow = 3,
  align = "hv", axis = "tblr"
  
)
ggsave(
  filename = paste0(figures_combined.dir, "soil/cpcoa_boxplots.pdf"),
  plot = p_figure,
  width = full_page_width, height = 120, units = "mm", dpi = 600
)

# dendrograms + alluvial plots
dendrogram_barplot_16S <- combine_dendrogram_alluvial(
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
  dend_limits_left = -0.69,
  dend_limits_right = 0.18
) 



legend_barplot_16S <- ggpubr::get_legend(alluplot_16S_p + 
                                           guides(
                                             fill = guide_legend(ncol = 3, title = "Family - bacteria")))


dendrogram_barplot_ITS <- combine_dendrogram_alluvial(
  alluvial_plot   = alluplot_ITS_p +
  scale_y_continuous(expand = c(0,0), breaks = seq(0,1,0.1), limits = c(0,1)),
  dendrogram_plot = dendrogram_plot_average_ITS,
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
  leaf_order = leaf_orderITS,
  overwrite_x_scales = TRUE,
  dend_limits_left = -0.69, 
  dend_limits_right = 0.18
) 


legend_barplot_ITS <- ggpubr::get_legend(alluplot_ITS_p + 
                                           guides(
                                             fill = guide_legend(ncol = 2, title = "Family - fungi")))



dends <- plot_grid(
  as.ggplot(dendrogram_barplot_16S),
  as.ggplot(dendrogram_barplot_ITS),
  labels = c("e", "f"),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1),
  label_x = 0,
  rel_heights = c(1,1),
  rel_widths = c(1,1),
  nrow = 1,
  align = "hv", axis = "tblr"
)

dends_legends <- plot_grid(
  legend_barplot_16S,
  legend_barplot_ITS,
  rel_heights = c(1,1),
  rel_widths = c(1,1),
  nrow = 1,
  align = "hv", axis = "l"
)

p_dends <- plot_grid(
  dends,
  dends_legends,
  rel_heights = c(1,1),
  rel_widths = c(1,0.75),
  nrow =2,
  align = "hv", axis = "tblr"
)

p_legend2 <- ggpubr::get_legend(
  dendrogram_plot_average_16S +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("bulk soil" = 22, "surface" = 21, "deep" = 23)) +
  guides(fill = guide_legend(nrow = 3), color = guide_legend(nrow = 3), shape = guide_legend(ncol =1, title = "Soil layer")) + 
    theme(legend.position = "top", 
          legend.box = "horizontal",
          legend.title.position = "top",
          plot.margin = margin(0,0,0,0))
)



p_dends_legend <- plot_grid(
  p_legend2,
  p_dends,
  rel_heights = c(0.15,1),
  rel_widths = c(1,1),
  nrow = 2,
  align = "hv", axis = "l"
)
# p_dends
# p_dends_legend
ggsave(
  filename = paste0(figures_combined.dir, "soil/alludendrogram.pdf"),
  plot = p_dends_legend,
  width = full_page_width, height = 120, units = "mm", dpi = 600
)
ggsave(
  filename = paste0(figures_combined.dir, "soil/alludendrogram_nolegend.pdf"),
  plot = p_dends,
  width = full_page_width, height = 120, units = "mm", dpi = 600
)


write.table(alluplot_16S_dt, paste0(figures_combined.dir, "soil/alluplot_16S_dt.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(alluplot_ITS_dt, paste0(figures_combined.dir, "soil/alluplot_ITS_dt.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

