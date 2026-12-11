######################
# Eifel 2025 ITS diversity
######################

mapping <- read.table(paste0(metadata.dir, "eifel_combined_mapping.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") 
extended_sample_data <- mapping

extended_sample_data <- extended_sample_data %>%
mutate(Level = factor(Level, levels = c("lower", "medium", "upper")),
Type = factor(Type, levels = c("liverwort", "soil", "moss")),
Sampling_year = factor(Sampling_year, levels = c("2022", "2025")))

extended_sample_data <- extended_sample_data %>%
  arrange(Sampling_year, Type, Level, Description, Subsite) %>%   # hierarchical sorting
  mutate(
    Description = factor(Description, levels = unique(Description)),
    Subsite     = factor(Subsite, levels = unique(Subsite))
  )


# Load necessary data (preprocessed before)
average_raref_matrix_1 <- read.table(paste0(output_Eifel25_ITS.dir, "average_raref_matrix_11000.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix <- average_raref_matrix_1

######################
# Calculate Shannon index with the vegan package
alphadiv <- vegan::diversity(t(average_raref_matrix), index = "shannon")

alphadiv_df <- data.frame(SampleID = names(alphadiv),
                          Shannon_index = as.vector(alphadiv)) %>%
  left_join(extended_sample_data)


alphadiv_df$Subsite <- factor(alphadiv_df$Subsite, levels = unique(extended_sample_data$Subsite))

# Get summary to conduct statistical testing
summary_alphadiv_df <- alphadiv_df %>%
  group_by(Subsite) %>%
  dplyr::summarize(
    mean_diversity = mean(Shannon_index),
    sd_diversity = sd(Shannon_index),
    n = n(),
    se_diversity = sd_diversity / sqrt(n),
    ci_lower = mean_diversity - qt(1 - 0.05 / 2, n - 1) * se_diversity,
    ci_upper = mean_diversity + qt(1 - 0.05 / 2, n - 1) * se_diversity
  )


# order the tax_time according to the levels
summary_alphadiv_df$Subsite <- factor(summary_alphadiv_df$Subsite, levels = levels(extended_sample_data$Subsite))


#####################
# Plot 
# Plot the alpha diversity (Shannon index) per Subsite 
shannon_plot_ITS <- ggplot(alphadiv_df, aes(x = Subsite, y = Shannon_index)) +
  # geom_boxplot(aes(color = Subsite_info), linewidth = boxplot_linewidth, outlier.shape = NA) +
  geom_point(aes(fill = Description, 
                 color = Description),
             shape = 21,
             size = point_size,  # make sure point_size is defined in your environment
             alpha = 0.75,
             position = position_jitter(width = 0.05, height = 0, seed = 10)) +
  scale_fill_manual(values = eifel_description_type_pal) +
  scale_color_manual(values = eifel_description_type_pal) +
  scale_y_continuous(limits = c(0, 5.25), breaks = seq(0, 5, by = 1), expand = c(0, 0)) +
  main_theme_paper +  
  guides(fill = guide_legend(title = "Subsite", ncol = 2), color = guide_legend(title = "Subsite", ncol = 2)) +
  labs(x = "Subsite",
       y = "Shannon index",
       title =  "Fungi") +
  # stat_pvalue_manual(wilcox_df,
  #                    label = "p.adj.signif",
  #                    tip.length = 0.025,
  #                    label.size = matching_size7,
  #                    bracket.size = 0.5) +
  # annotate("text", x = 1.5, y = 1, label = as.character(as.expression(bquote(italic(p) == .(round(pval, 2))))), parse = TRUE, size = matching_size7) +
  theme(
    legend.position = "top",
    legend.title.position = "top",
        legend.position.inside = c(0.6, 0.95),
        aspect.ratio = 1/2)


ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_alpha_subsite.pdf"),
    plot = shannon_plot_ITS,
  width = twothirds_page_width, height = half_page_width, units = "mm", dpi = 300
)


######################
# Calculate Shannon index with the vegan package
alphadiv_df$Description <- factor(alphadiv_df$Description, levels = unique(extended_sample_data$Description))


# Kruskal-Wallis test
kruskal_res <- kruskal.test(Shannon_index ~ Description, data = alphadiv_df)

# Pairwise Wilcoxon post hoc test
pairwise_res <- pairwise.wilcox.test(alphadiv_df$Shannon_index, alphadiv_df$Description, p.adjust.method = "BH")
pvals <- pairwise_res$p.value

# Get all levels
all_levels <- levels(alphadiv_df$Description)[levels(alphadiv_df$Description) %in% unique(alphadiv_df$Description)]

# Create an empty square matrix with all levels as row and column names
pvals_full <- matrix(NA, nrow = length(all_levels), ncol = length(all_levels),
                     dimnames = list(all_levels, all_levels))

# Fill in the existing p-values
# The original pvals matrix may not be square and may have missing levels
rownames_in <- rownames(pvals)
colnames_in <- colnames(pvals)
pvals_full[rownames_in, colnames_in] <- pvals

cld <- multcompLetters(pvals_full, threshold = 0.05)$Letters
cld_df <- data.frame(Description = names(cld), group = cld)
# Get summary to conduct statistical testing
summary_alphadiv_df <- alphadiv_df %>%
  group_by(Description) %>%
  dplyr::summarize(
    mean_diversity = mean(Shannon_index),
    sd_diversity = sd(Shannon_index),
    n = n(),
    se_diversity = sd_diversity / sqrt(n),
    ci_lower = mean_diversity - qt(1 - 0.05 / 2, n - 1) * se_diversity,
    ci_upper = mean_diversity + qt(1 - 0.05 / 2, n - 1) * se_diversity
  ) %>%
  left_join(cld_df)


# order the tax_time according to the levels
summary_alphadiv_df$Description <- factor(summary_alphadiv_df$Description, levels = levels(extended_sample_data$Description))


#####################
# Plot 
# Plot the alpha diversity (Shannon index) per Subsite 
shannon_plot_ITS <- ggplot(alphadiv_df, aes(x = Description, y = Shannon_index)) +
  geom_boxplot(aes(color = Description), linewidth = boxplot_linewidth, outlier.shape = NA) +
  geom_point(aes(fill = Description, 
                 color = Description),
             shape = 21,
             size = point_size,  # make sure point_size is defined in your environment
             alpha = 0.75,
             position = position_jitter(width = 0.05, height = 0, seed = 10)) +
  scale_fill_manual(values = eifel_description_type_pal) +
  scale_color_manual(values = eifel_description_type_pal) +
  scale_y_continuous(limits = c(0, 5.25), breaks = seq(0, 5, by = 1), expand = c(0, 0)) +
  main_theme_paper +  
  guides(fill = guide_legend(title = "Description", ncol = 2), color = guide_legend(title = "Description", ncol = 2)) +
  labs(x = "",
       y = "Shannon index",
       title =  "Fungi") +
  geom_text(
    data = summary_alphadiv_df,
    aes(x = Description, y = max(alphadiv_df$Shannon_index)+0.25, label = group),
    color = "black",
    size = matching_size7,
    fontface = "bold"
  ) +
  theme(
    legend.position = "top",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.title.position = "top",
        # legend.position.inside = c(0.6, 0.95),
        aspect.ratio = 1/2) 


ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_alpha_description.pdf"),
    plot = shannon_plot_ITS,
  width = twothirds_page_width, height = half_page_width, units = "mm", dpi = 300
)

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

pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = Level, 
                                                   fill = Subsite, color = Subsite)) +
  geom_point(size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_fill_manual(values = eifel_subsite_type_pal) +
  scale_color_manual(values = eifel_subsite_type_pal) +
  guides(
    shape = guide_legend(order = 1, ncol = 1, title = "Level"),
    color = guide_legend(order = 2, ncol = 3, title = "Subsite"), 
    fill = guide_legend(order = 2, ncol = 3, title = "Subsite")) +
main_theme_paper_beta +
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_beta.pdf"),
    plot = pCoA_plot_ITS,
  width = twothirds_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)


pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = Level, 
                                                   fill = Description, color = Description)) +
  geom_point(size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_fill_manual(values = eifel_description_type_pal) +
  scale_color_manual(values = eifel_description_type_pal) +
  guides(
    shape = guide_legend(order = 1, ncol = 1, title = "Level"),
    color = guide_legend(order = 2, ncol = 1, title = "Description"), 
    fill = guide_legend(order = 2, ncol = 1, title = "Description")) +
main_theme_paper_beta +
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_beta_description.pdf"),
    plot = pCoA_plot_ITS,
  width = twothirds_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)




######################
# Can we use an average for each Bio_SampleID? 

#####################
m <- lmerTest::lmer(Shannon_index ~ 1 + (1 | Bio_SampleID), data = alphadiv_df)
# 1 The fixed-effect intercept only;  estimates a single global mean Shannon value across all samples.
# A random intercept for each biological sample. (PCR replicate nested in Bio_SampleID
summary(m)
VarCorr(m)

varcomp <- as.data.frame(VarCorr(m))
bio_var <- varcomp$vcov[varcomp$grp == "Bio_SampleID"]
res_var <- varcomp$vcov[varcomp$grp == "Residual"]

bio_var / (bio_var + res_var) # 0.4281862 

icc(m)

metadata <- extended_sample_data %>%
  filter(SampleID %in% rownames(as.matrix(bc_dmat_average))) %>%
  arrange(match(SampleID, rownames(as.matrix(bc_dmat_average))))

adonis_res <- adonis2(
  bc_dmat_average ~ Bio_SampleID,
  data = metadata,
  permutations = 999
)

adonis_res # quite high R2, significant

# We can use an average for each Bio_SampleID
#####################
# This only once, otherwise read in the averaged matrix
# average_by_biosample_matrix <- create_grouped_matrix(average_raref_matrix,
# extended_sample_data,
# sample_col = "SampleID",
# group_col = "Bio_SampleID")


# write.table(average_by_biosample_matrix, paste0(output_Eifel25_ITS.dir, "average_raref_matrix_11000_Bio_SampleIDaverage.tsv"), sep = "\t", quote = F,
#             row.names = T, col.names = T)

average_by_biosample_matrix <- read.table(paste0(output_Eifel25_ITS.dir, "average_raref_matrix_11000_Bio_SampleIDaverage.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_by_biosample_matrix <- as.matrix(average_by_biosample_matrix)
######################
# repeat alpha and beta
average_raref_matrix <- average_by_biosample_matrix
extended_sample_data <- mapping %>%
dplyr::select(-SampleID) %>%
filter(Bio_SampleID %in% colnames(average_raref_matrix)) %>%
unique()

extended_sample_data <- extended_sample_data %>%
mutate(Level = factor(Level, levels = c("lower", "medium", "upper")),
Type = factor(Type, levels = c("liverwort", "soil", "moss")),
Sampling_year = factor(Sampling_year, levels = c("2022", "2025"))) %>%
  arrange(Sampling_year, Type, Level, Description, Subsite) %>%   # hierarchical sorting
  mutate(
    Description = factor(Description, levels = unique(Description)),
    Subsite     = factor(Subsite, levels = unique(Subsite))
  )

######################
# Calculate Shannon index with the vegan package
alphadiv <- vegan::diversity(t(average_raref_matrix), index = "shannon")

alphadiv_df <- data.frame(Bio_SampleID = names(alphadiv),
                          Shannon_index = as.vector(alphadiv)) %>%
  left_join(extended_sample_data)


alphadiv_df$Subsite <- factor(alphadiv_df$Subsite, levels = unique(extended_sample_data$Subsite))

# Get summary to conduct statistical testing
summary_alphadiv_df <- alphadiv_df %>%
  group_by(Subsite) %>%
  dplyr::summarize(
    mean_diversity = mean(Shannon_index),
    sd_diversity = sd(Shannon_index),
    n = n(),
    se_diversity = sd_diversity / sqrt(n),
    ci_lower = mean_diversity - qt(1 - 0.05 / 2, n - 1) * se_diversity,
    ci_upper = mean_diversity + qt(1 - 0.05 / 2, n - 1) * se_diversity
  )


# order the tax_time according to the levels
summary_alphadiv_df$Subsite <- factor(summary_alphadiv_df$Subsite, levels = levels(extended_sample_data$Subsite))


#####################
# Plot 
# Plot the alpha diversity (Shannon index) per Subsite 
shannon_plot_ITS <- ggplot(alphadiv_df, aes(x = Subsite, y = Shannon_index)) +
  # geom_boxplot(aes(color = Subsite_info), linewidth = boxplot_linewidth, outlier.shape = NA) +
  geom_point(aes(fill = Description, 
                 color = Description),
             shape = 21,
             size = point_size,  # make sure point_size is defined in your environment
             alpha = 0.75,
             position = position_jitter(width = 0.05, height = 0, seed = 10)) +
  scale_fill_manual(values = eifel_description_type_pal) +
  scale_color_manual(values = eifel_description_type_pal) +
  scale_y_continuous(limits = c(0, 5.25), breaks = seq(0, 5, by = 1), expand = c(0, 0)) +
  main_theme_paper +  
  guides(fill = guide_legend(title = "Description", ncol = 2), color = guide_legend(title = "Description", ncol = 2)) +
  labs(x = "Subsite",
       y = "Shannon index",
       title =  "Fungi") +
#   stat_pvalue_manual(wilcox_df,
#                      label = "p.adj.signif",
#                      tip.length = 0.025,
#                      label.size = matching_size7,
#                      bracket.size = 0.5) +
#   annotate("text", x = 1.5, y = 1, label = as.character(as.expression(bquote(italic(p) == .(round(pval, 2))))), parse = TRUE, size = matching_size7) +
  theme(
    legend.position = "top",
    legend.title.position = "top",
        # legend.position.inside = c(0.6, 0.95),
        aspect.ratio = 1/2)


ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_avgBio_SampleID_alpha_subsite.pdf"),
    plot = shannon_plot_ITS,
  width = twothirds_page_width, height = half_page_width, units = "mm", dpi = 300
)


######################
# Calculate Shannon index with the vegan package
alphadiv_df$Description <- factor(alphadiv_df$Description, levels = levels(extended_sample_data$Description))

# Kruskal-Wallis test
kruskal_res <- kruskal.test(Shannon_index ~ Description, data = alphadiv_df)

# Pairwise Wilcoxon post hoc test
pairwise_res <- pairwise.wilcox.test(alphadiv_df$Shannon_index, alphadiv_df$Description, p.adjust.method = "BH")
pw_mat <- pairwise_res$p.value
pvals <- pw_mat
# Get all levels
all_levels <- levels(alphadiv_df$Description)[levels(alphadiv_df$Description) %in% unique(alphadiv_df$Description)]

# Create an empty square matrix with all levels as row and column names
pvals_full <- matrix(NA, nrow = length(all_levels), ncol = length(all_levels),
                     dimnames = list(all_levels, all_levels))

# Fill in the existing p-values
# The original pvals matrix may not be square and may have missing levels
rownames_in <- rownames(pvals)
colnames_in <- colnames(pvals)
pvals_full[rownames_in, colnames_in] <- pvals

cld <- multcompLetters(pvals_full, threshold = 0.05)$Letters
cld_df <- data.frame(Description = names(cld), group = cld)
# Get summary to conduct statistical testing
summary_alphadiv_df <- alphadiv_df %>%
  group_by(Description) %>%
  dplyr::summarize(
    mean_diversity = mean(Shannon_index),
    sd_diversity = sd(Shannon_index),
    n = n(),
    se_diversity = sd_diversity / sqrt(n),
    ci_lower = mean_diversity - qt(1 - 0.05 / 2, n - 1) * se_diversity,
    ci_upper = mean_diversity + qt(1 - 0.05 / 2, n - 1) * se_diversity
  ) %>%
  left_join(cld_df)


# order the tax_time according to the levels
summary_alphadiv_df$Description <- factor(summary_alphadiv_df$Description, levels = levels(extended_sample_data$Description))


#####################
# Plot 
# Plot the alpha diversity (Shannon index) per Subsite 
shannon_plot_ITS <- ggplot(alphadiv_df, aes(x = Description, y = Shannon_index)) +
  geom_boxplot(aes(color = Description), linewidth = boxplot_linewidth, outlier.shape = NA) +
  geom_point(aes(fill = Description, 
                 color = Description),
             shape = 21,
             size = point_size,  # make sure point_size is defined in your environment
             alpha = 0.75,
             position = position_jitter(width = 0.05, height = 0, seed = 10)) +
  scale_fill_manual(values = eifel_description_type_pal) +
  scale_color_manual(values = eifel_description_type_pal) +
  scale_y_continuous(limits = c(0, 5.25), breaks = seq(0, 5, by = 1), expand = c(0, 0)) +
  main_theme_paper +  
  guides(fill = guide_legend(title = "Subsite", ncol = 2), color = guide_legend(title = "Subsite", ncol = 2)) +
  labs(x = "",
       y = "Shannon index",
       title =  "Fungi") +
  geom_text(
    data = summary_alphadiv_df,
    aes(x = Description, y = max(alphadiv_df$Shannon_index)+0.25, label = group),
    color = "black",
    size = matching_size7,
    fontface = "bold"
  ) +
  theme(
    legend.position = "top",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.title.position = "top",
        # legend.position.inside = c(0.6, 0.95),
        aspect.ratio = 1/2) 


ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_alpha_avgBio_SampleID_description.pdf"),
    plot = shannon_plot_ITS,
  width = twothirds_page_width, height = half_page_width, units = "mm", dpi = 300
)

# no letters
# Plot the alpha diversity (Shannon index) per Subsite 
shannon_plot_ITS <- ggplot(alphadiv_df, aes(x = Description, y = Shannon_index)) +
  geom_point(aes(fill = Description, 
                 color = Description),
             shape = 21,
             size = point_size,  # make sure point_size is defined in your environment
             alpha = 0.75,
             position = position_jitter(width = 0.05, height = 0, seed = 10)) +
  scale_fill_manual(values = eifel_description_type_pal) +
  scale_color_manual(values = eifel_description_type_pal) +
  scale_y_continuous(limits = c(0, 5.25), breaks = seq(0, 5, by = 1), expand = c(0, 0)) +
  main_theme_paper +  
  guides(fill = guide_legend(title = "Subsite", ncol = 2), color = guide_legend(title = "Subsite", ncol = 2)) +
  labs(x = "",
       y = "Shannon index",
       title =  "Fungi") +
  theme(
    legend.position = "top",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.title.position = "top",
        # legend.position.inside = c(0.6, 0.95),
        aspect.ratio = 1/2) 


ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_alpha_avgBio_SampleID_description_noletters.pdf"),
    plot = shannon_plot_ITS,
  width = twothirds_page_width, height = half_page_width, units = "mm", dpi = 300
)


######################
# Calculate Shannon index with the vegan package
# Comparison of types
alphadiv_df$Description <- factor(alphadiv_df$Type, levels = levels(extended_sample_data$Type))

# Kruskal-Wallis test
kruskal_res <- kruskal.test(Shannon_index ~ Type, data = alphadiv_df)

# Pairwise Wilcoxon post hoc test
pairwise_res <- pairwise.wilcox.test(alphadiv_df$Shannon_index, alphadiv_df$Type, p.adjust.method = "BH")
pw_mat <- pairwise_res$p.value
pvals <- pw_mat
# Get all levels
all_levels <- levels(alphadiv_df$Type)[levels(alphadiv_df$Type) %in% unique(alphadiv_df$Type)]

# Create an empty square matrix with all levels as row and column names
pvals_full <- matrix(NA, nrow = length(all_levels), ncol = length(all_levels),
                     dimnames = list(all_levels, all_levels))

# Fill in the existing p-values
# The original pvals matrix may not be square and may have missing levels
rownames_in <- rownames(pvals)
colnames_in <- colnames(pvals)
pvals_full[rownames_in, colnames_in] <- pvals

cld <- multcompLetters(pvals_full, threshold = 0.05)$Letters
cld_df <- data.frame(Type = names(cld), group = cld)
# Get summary to conduct statistical testing
summary_alphadiv_df <- alphadiv_df %>%
  group_by(Type) %>%
  dplyr::summarize(
    mean_diversity = mean(Shannon_index),
    sd_diversity = sd(Shannon_index),
    n = n(),
    se_diversity = sd_diversity / sqrt(n),
    ci_lower = mean_diversity - qt(1 - 0.05 / 2, n - 1) * se_diversity,
    ci_upper = mean_diversity + qt(1 - 0.05 / 2, n - 1) * se_diversity
  ) %>%
  left_join(cld_df)


# order the tax_time according to the levels
summary_alphadiv_df$Type <- factor(summary_alphadiv_df$Type, levels = levels(extended_sample_data$Type))


#####################
# Plot 
# Plot the alpha diversity (Shannon index) per Subsite 
shannon_plot_ITS <- ggplot(alphadiv_df, aes(x = Type, y = Shannon_index)) +
  geom_boxplot(aes(color = Type), linewidth = boxplot_linewidth, outlier.shape = NA) +
  geom_point(aes(fill = Type, 
                 color = Type),
             shape = 21,
             size = point_size,  # make sure point_size is defined in your environment
             alpha = 0.75,
             position = position_jitter(width = 0.05, height = 0, seed = 10)) +
  scale_fill_manual(values = eifel_type_pal) +
  scale_color_manual(values = eifel_type_pal) +
  scale_y_continuous(limits = c(0, 5.25), breaks = seq(0, 5, by = 1), expand = c(0, 0)) +
  main_theme_paper +  
  guides(fill = guide_legend(title = "Type", nrow = 1), color = guide_legend(title = "Type", nrow = 1)) +
  labs(x = "",
       y = "Shannon index",
       title =  "Fungi") +
  geom_text(
    data = summary_alphadiv_df,
    aes(x = Type, y = max(alphadiv_df$Shannon_index)+0.25, label = group),
    color = "black",
    size = matching_size7,
    fontface = "bold"
  ) +
  theme(
    legend.position = "top",
    # axis.text.x = element_blank(),
    # axis.ticks.x = element_blank(),
    legend.title.position = "top",
        # legend.position.inside = c(0.6, 0.95),
        aspect.ratio = 2/1) 


ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_alpha_avgBio_SampleID_type.pdf"),
    plot = shannon_plot_ITS,
  width = half_page_width/2, height = half_page_width, units = "mm", dpi = 300
)

######################
# BC-dissimilarity
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, Bio_SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data)

eigenvalues <- round(bc_variances,4)*100 #transform from fraction to percentage
print(eigenvalues)

pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = Level, 
                                                   fill = Subsite, color = Subsite)) +
  geom_point(size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_shape_manual(values = c(21,24,22)) +
  scale_fill_manual(values = eifel_subsite_type_pal) +
  scale_color_manual(values = eifel_subsite_type_pal) +
  guides(
    shape = guide_legend(order = 1, ncol = 1, title = "Level"),
    color = guide_legend(order = 2, ncol = 3, title = "Subsite"), 
    fill = guide_legend(order = 2, ncol = 3, title = "Subsite")) +
#   scale_x_continuous(limits = c(-0.5, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(x) round(x, 2)) +
#   scale_y_continuous(limits = c(-0.5, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(y) round(y, 2)) +
  main_theme_paper_beta +
  theme(
    legend.position = "top",
    # legend.position.inside = c(0.25, 0.82),
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_avgBio_SampleID_beta.pdf"),
    plot = pCoA_plot_ITS,
  width = twothirds_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)

pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = Level, 
                                                   fill = Subsite, color = Subsite)) +
  geom_point(size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_shape_manual(values = c(21,24,22)) +
  scale_fill_manual(values = eifel_subsite_type_pal) +
  scale_color_manual(values = eifel_subsite_type_pal) +
  ggrepel::geom_text_repel(
    data = pcoa_bc_average_frame,
    aes(x = Axis.1, y = Axis.2, label = Subsite, color = Subsite),
    inherit.aes = FALSE,
    size = matching_size7,
    show.legend = FALSE
  ) +
  guides(
    shape = guide_legend(order = 1, ncol = 1, title = "Level"),
    color = guide_legend(order = 2, ncol = 3, title = "Subsite"), 
    fill = guide_legend(order = 2, ncol = 3, title = "Subsite")) +
main_theme_paper_beta +
  theme(
    legend.position = "top",
    # legend.position.inside = c(0.25, 0.82),
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_avgBio_SampleID_beta_labelled.pdf"),
    plot = pCoA_plot_ITS,
  width = twothirds_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)

pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = Level, 
                                                   fill = Description, color = Description)) +
  geom_point(size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_shape_manual(values = c(21,24,22)) +
  scale_fill_manual(values = eifel_description_type_pal) +
  scale_color_manual(values = eifel_description_type_pal) +
  guides(
    shape = guide_legend(order = 1, ncol = 1, title = "Level"),
    color = guide_legend(order = 2, ncol = 1, title = "Description"), 
    fill = guide_legend(order = 2, ncol = 1, title = "Description")) +
#   scale_x_continuous(limits = c(-0.5, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(x) round(x, 2)) +
#   scale_y_continuous(limits = c(-0.5, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(y) round(y, 2)) +
  main_theme_paper_beta +
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_avgBio_SampleID_beta_description.pdf"),
    plot = pCoA_plot_ITS,
  width = twothirds_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)

pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = Level, 
                                                   fill = Type, color = Type)) +
  geom_point(size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_shape_manual(values = c(21,24,22)) +
  scale_fill_manual(values = eifel_type_pal) +
  scale_color_manual(values = eifel_type_pal) +
  guides(
    shape = guide_legend(order = 1, ncol = 1, title = "Level"),
    color = guide_legend(order = 2, ncol = 1, title = "Type"), 
    fill = guide_legend(order = 2, ncol = 1, title = "Type")) +
#   scale_x_continuous(limits = c(-0.5, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(x) round(x, 2)) +
#   scale_y_continuous(limits = c(-0.5, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(y) round(y, 2)) +
  main_theme_paper_beta +
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_avgBio_SampleID_beta_type.pdf"),
    plot = pCoA_plot_ITS,
  width = twothirds_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)

######################
# check how much variance is explained by different factors
sqrt_transform <- T

factors_to_test <- c("Subsite", "Type", "Level", "Description")
results_list <- list()

for (fac in factors_to_test) {

design_subset_cpcoa <- pcoa_bc_average_frame %>% dplyr::select(all_of(fac))
  
cpcoa.formula <- as.formula(paste("bc_dmat_average ~", fac))

capscale.gen <- capscale(cpcoa.formula,
                         data=design_subset_cpcoa,
                         add=F, #set to F to not add a constant to make distances Euclidean
                         sqrt.dist=sqrt_transform)

# ANOVA-like permutation analysis

perm_anova.gen <- anova.cca(capscale.gen)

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
p.val <- perm_anova.gen[1, 4]

# Store results
  results_list[[fac]] <- data.frame(
    factor = fac,
    variance_percent = round(varianceITS * 100, 2),
    p_value = p.val
  )
}

# Combine results into a table
variance_summary_table <- do.call(rbind, results_list)
print(variance_summary_table)

variance_summary_table <- variance_summary_table %>%
arrange(-variance_percent)

write.table(variance_summary_table, paste0(output_Eifel25_ITS.dir, "variance_summary_table_Eifel25_Bio_SampleIDaverage.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

######################
# Analyse together with 2022 data and CAS data
# Analyse whether:
# the samplings form 2022 and 2025 are significantly different
# the CAS and Eifel rock communities are significantly different
# the CAS and soil samples from the 2025 Eifel sampling differ
######################
average_raref_matrix0 <- average_by_biosample_matrix

extended_sample_data0 <- mapping %>%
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
         Exposition = NA) %>%
dplyr::select(-SampleID) %>%
dplyr::select("Bio_SampleID", "Sampling_year", "Subsite", "Subsite_info",
"Level", "Description", "Type", "Exposition", "General_site") 


mapping_df <- rbind(extended_sample_data0, mapping_df2)
mapping_df$Bio_SampleID <- as.character(mapping_df$Bio_SampleID)

mapping_df <- mapping_df %>%
mutate(Level = factor(Level, levels = c("lower", "medium", "upper", "CAS")),
Type = factor(Type, levels = c("liverwort", "soil", "moss")),
Sampling_year = factor(Sampling_year, levels = c("2022", "2024", "2025")))  %>%
  arrange(Sampling_year, Type, Level, Description, Subsite) %>%   # hierarchical sorting
  mutate(
    Description = factor(Description, levels = unique(Description)),
    Subsite     = factor(Subsite, levels = unique(Subsite))
  )

extended_sample_data <- mapping_df

# Load necessary data (preprocessed before)
average_raref_matrix_2 <- read.table(paste0(output_soil_ITS.dir, "average_raref_matrix_input_11000.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix_3 <- read.table(paste0(output_Eifel_ITS.dir, "average_raref_matrix_11000.tsv"), sep = "\t", quote = "", header = T, check.names = F)

# Add prefix to column names
colnames(average_raref_matrix_3) <- paste0("2022_", colnames(average_raref_matrix_3))

average_raref_matrix_2 <- average_raref_matrix_2[,colnames(average_raref_matrix_2) %in% mapping_df$Bio_SampleID]
average_raref_matrix_3 <- average_raref_matrix_3[,colnames(average_raref_matrix_3) %in% mapping_df$Bio_SampleID]

# join the matrices
average_raref_matrix <- cbind_fill_rownames(
  as.matrix(average_raref_matrix0),
  as.matrix(average_raref_matrix_2),
  as.matrix(average_raref_matrix_3)
)
# keep only samples present in mapping_df$SampleID
idx <- colnames(average_raref_matrix) %in% mapping_df$Bio_SampleID
average_raref_matrix <- average_raref_matrix[, idx, drop = FALSE]

######################
######################
# BC-dissimilarity
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, Bio_SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data)

eigenvalues <- round(bc_variances,4)*100 #transform from fraction to percentage
print(eigenvalues)

pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = General_site,
                                                   fill = Subsite, color = Subsite)) +
  geom_point(
    # size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_fill_manual(values = eifel_subsite_type_pal_CAS) +
  scale_color_manual(values = eifel_subsite_type_pal_CAS) +
  guides(
    shape = guide_legend(order = 1, ncol = 1, title = "Site"),
    color = guide_legend(order = 2, ncol = 4, title = "Subsite"), 
    fill = guide_legend(order = 2, ncol = 4, title = "Subsite")) +
    
  # scale_x_continuous(limits = c(-0.5, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.5, 0.6), breaks = seq(-0.5, 0.6, 0.25), expand = c(0,0), labels = function(y) round(y, 2)) +
  main_theme_paper_beta +
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_EifelvsCAS_beta.pdf"),
    plot = pCoA_plot_ITS,
  width = twothirds_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)

pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = Sampling_year,
                                                   fill = Description, color = Description)) +
  geom_point(
    # size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_fill_manual(values = eifel_description_type_pal_CAS) +
  scale_color_manual(values = eifel_description_type_pal_CAS) +
  guides(
    shape = guide_legend(order = 1, ncol = 1, title = "Sampling year"),
    color = guide_legend(order = 2, ncol = 1, title = "Description"), 
    fill = guide_legend(order = 2, ncol = 1, title = "Description")) +
 main_theme_paper_beta +
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_EifelvsCAS_beta_description.pdf"),
    plot = pCoA_plot_ITS,
  width = twothirds_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)

pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = Sampling_year,
                                                   fill = Description, color = Description)) +
  geom_point(
    # size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_fill_manual(values = eifel_description_type_pal_CAS) +
  scale_color_manual(values = eifel_description_type_pal_CAS) +
  guides(
    shape = guide_legend(order = 1, ncol = 1, title = "Sampling year"),
    color = guide_legend(order = 2, ncol = 2, title = "Description"), 
    fill = guide_legend(order = 2, ncol = 2, title = "Description")) +
  ggnewscale::new_scale_color() +
  ggrepel::geom_text_repel(
    data = pcoa_bc_average_frame,
    aes(x = Axis.1, y = Axis.2, label = Subsite, color = Subsite),
    inherit.aes = FALSE,
    size = matching_size7,
    show.legend = FALSE,
    max.overlaps = 50
  ) +
  scale_color_manual(values = eifel_subsite_type_pal) +
 main_theme_paper_beta +
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_EifelvsCAS_beta_description_labelled.pdf"),
    plot = pCoA_plot_ITS,
  width = full_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)


pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = Level,
                                                   size = Sampling_year,
                                                   fill = Description, color = Description)) +
  geom_point(
    # size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_fill_manual(values = eifel_description_type_pal_CAS) +
  scale_color_manual(values = eifel_description_type_pal_CAS) +
  scale_size_manual(values = c("2022" = 1.5, "2024" = 2, "2025" = 2.5)) +
  guides(
    shape = guide_legend(order = 2, ncol = 1, title = "Level"),
    size = guide_legend(order = 1, ncol = 1, title = "Sampling year"),
    color = guide_legend(order = 3, ncol = 1, title = "Description"), 
    fill = guide_legend(order = 3, ncol = 1, title = "Description")) +
 main_theme_paper_beta +
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_EifelvsCAS_beta_description_levelshape.pdf"),
    plot = pCoA_plot_ITS,
  width = twothirds_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)

pCoA_plot_ITS <- ggplot(pcoa_bc_average_frame, aes(x = Axis.1, y = Axis.2, 
                                                   shape = Level,
                                                   size = Sampling_year,
                                                   fill = Type, color = Type)) +
  geom_point(
    # size = pcoa_size, 
            #  shape = 21,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('PCoA2 ', eigenvalues[2], '%')) +
  xlab(paste0('PCoA1 ', eigenvalues[1], '%')) +
  labs(title = "Fungi") +
  scale_fill_manual(values = eifel_type_pal) +
  scale_color_manual(values = eifel_type_pal) +
  scale_size_manual(values = c("2022" = 1.5, "2024" = 2, "2025" = 2.5)) +
  guides(
    shape = guide_legend(order = 2, ncol = 1, title = "Level"),
    size = guide_legend(order = 1, ncol = 1, title = "Sampling year"),
    color = guide_legend(order = 3, ncol = 1, title = "Type"), 
    fill = guide_legend(order = 3, ncol = 1, title = "Type")) +
 main_theme_paper_beta +
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    legend.title.position = "top",
    aspect.ratio=1/1)

  ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_EifelvsCAS_beta_type_levelshape.pdf"),
    plot = pCoA_plot_ITS,
  width = twothirds_page_width, height = twothirds_page_width, units = "mm", dpi = 300
)


######################
# check how much variance is explained by different factors
sqrt_transform <- T

factors_to_test <- c("Subsite", "Type", "Level", "Description", "Sampling_year", "General_site")
results_list <- list()

for (fac in factors_to_test) {

design_subset_cpcoa <- pcoa_bc_average_frame %>% dplyr::select(all_of(fac))
  
cpcoa.formula <- as.formula(paste("bc_dmat_average ~", fac))

capscale.gen <- capscale(cpcoa.formula,
                         data=design_subset_cpcoa,
                         add=F, #set to F to not add a constant to make distances Euclidean
                         sqrt.dist=sqrt_transform)

# ANOVA-like permutation analysis

perm_anova.gen <- anova.cca(capscale.gen)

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
p.val <- perm_anova.gen[1, 4]

# Store results
  results_list[[fac]] <- data.frame(
    factor = fac,
    variance_percent = round(varianceITS * 100, 2),
    p_value = p.val
  )
}

# Combine results into a table
variance_summary_table <- do.call(rbind, results_list)
print(variance_summary_table)

variance_summary_table <- variance_summary_table %>%
arrange(-variance_percent)

write.table(variance_summary_table, paste0(output_Eifel25_ITS.dir, "variance_summary_table_EifelvsCAS_Bio_SampleIDaverage.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)


######################
# Calculate Shannon index with the vegan package
alphadiv <- vegan::diversity(t(average_raref_matrix), index = "shannon")

alphadiv_df <- data.frame(Bio_SampleID = names(alphadiv),
                          Shannon_index = as.vector(alphadiv)) %>%
  left_join(extended_sample_data) %>%
  mutate(General_site = ifelse(General_site == "CAS", General_site, paste(General_site, Sampling_year, sep = ", ")))


alphadiv_df$General_site <- factor(alphadiv_df$General_site, levels = c("CAS", "Eifel site, 2022", "Eifel site, 2025"))

# Kruskal-Wallis test
kruskal_res <- kruskal.test(Shannon_index ~ General_site, data = alphadiv_df)

# Pairwise Wilcoxon post hoc test
pairwise_res <- pairwise.wilcox.test(alphadiv_df$Shannon_index, alphadiv_df$General_site, p.adjust.method = "BH")
pvals <- pairwise_res$p.value

# Get all levels
all_levels <- levels(alphadiv_df$General_site)

# Create an empty square matrix with all levels as row and column names
pvals_full <- matrix(NA, nrow = length(all_levels), ncol = length(all_levels),
                     dimnames = list(all_levels, all_levels))

# Fill in the existing p-values
# The original pvals matrix may not be square and may have missing levels
rownames_in <- rownames(pvals)
colnames_in <- colnames(pvals)
pvals_full[rownames_in, colnames_in] <- pvals

cld <- multcompLetters(pvals_full, threshold = 0.05)$Letters
cld_df <- data.frame(General_site = names(cld), group = cld)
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
  ) %>%
  left_join(cld_df)


# order the tax_time according to the levels
summary_alphadiv_df$General_site <- factor(summary_alphadiv_df$General_site, levels = c("CAS", "Eifel site, 2022", "Eifel site, 2025"))


#####################
# Plot 
# Plot the alpha diversity (Shannon index) per Subsite 
shannon_plot_ITS <- ggplot(alphadiv_df, aes(x = General_site, y = Shannon_index)) +
  geom_boxplot(aes(color = General_site), linewidth = boxplot_linewidth, outlier.shape = NA) +
  geom_point(aes(fill = General_site, 
                 color = General_site),
             shape = 21,
             size = point_size,  # make sure point_size is defined in your environment
             alpha = 0.75,
             position = position_jitter(width = 0.05, height = 0, seed = 10)) +
  scale_fill_manual(values = c("CAS" = "#000000", "Eifel site, 2025" = "#9e764d", "Eifel site, 2022" = "#AA9486" )) +
  scale_color_manual(values = c("CAS" = "#000000","Eifel site, 2025" = "#9e764d", "Eifel site, 2022" = "#AA9486")) +
  scale_y_continuous(limits = c(0, 5.25), breaks = seq(0, 5, by = 1), expand = c(0, 0)) +
  main_theme_paper +  
  guides(fill = guide_legend(title = "Site", ncol = 1), color = guide_legend(title = "Site", ncol = 1)) +
  labs(x = "Site",
       y = "Shannon index",
       title =  "Fungi") +
  geom_text(
    data = summary_alphadiv_df,
    aes(x = General_site, y = max(alphadiv_df$Shannon_index)+0.25, label = group),
    color = "black",
    size = matching_size7,
    fontface = "bold"
  ) +
  theme(
    legend.position = "top",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.title.position = "top",
        # legend.position.inside = c(0.3, 0.25),
        aspect.ratio = 2/1) 


ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_alpha_EifelvsCAS.pdf"),
    plot = shannon_plot_ITS,
  width = half_page_width/2, height = half_page_width, units = "mm", dpi = 300
)


######################
# Calculate Shannon index with the vegan package
alphadiv <- vegan::diversity(t(average_raref_matrix), index = "shannon")

alphadiv_df <- data.frame(Bio_SampleID = names(alphadiv),
                          Shannon_index = as.vector(alphadiv)) %>%
  left_join(extended_sample_data) %>%
  mutate(General_site = ifelse(General_site == "CAS", General_site, paste(General_site, Sampling_year, sep = ", ")),
  Type_site = paste(General_site, Type, sep = ", ")) %>%
  mutate(
    Type = factor(Type, levels = c("liverwort", "soil", "moss")),
    General_site = factor(General_site, levels = c("CAS", "Eifel site, 2022", "Eifel site, 2025"))) %>%
  arrange(Type, General_site) %>%
  mutate(
    Type_site = factor(Type_site, levels = unique(Type_site))
  )
  

# Kruskal-Wallis test
kruskal_res <- kruskal.test(Shannon_index ~ Type_site, data = alphadiv_df)

# Pairwise Wilcoxon post hoc test
pairwise_res <- pairwise.wilcox.test(alphadiv_df$Shannon_index, alphadiv_df$Type_site, p.adjust.method = "BH")
pvals <- pairwise_res$p.value

# Get all levels
all_levels <- levels(alphadiv_df$Type_site)

# Create an empty square matrix with all levels as row and column names
pvals_full <- matrix(NA, nrow = length(all_levels), ncol = length(all_levels),
                     dimnames = list(all_levels, all_levels))

# Fill in the existing p-values
# The original pvals matrix may not be square and may have missing levels
rownames_in <- rownames(pvals)
colnames_in <- colnames(pvals)
pvals_full[rownames_in, colnames_in] <- pvals

cld <- multcompLetters(pvals_full, threshold = 0.05)$Letters
cld_df <- data.frame(Type_site = names(cld), group = cld)
# Get summary to conduct statistical testing
summary_alphadiv_df <- alphadiv_df %>%
  group_by(Type_site) %>%
  dplyr::summarize(
    mean_diversity = mean(Shannon_index),
    sd_diversity = sd(Shannon_index),
    n = n(),
    se_diversity = sd_diversity / sqrt(n),
    ci_lower = mean_diversity - qt(1 - 0.05 / 2, n - 1) * se_diversity,
    ci_upper = mean_diversity + qt(1 - 0.05 / 2, n - 1) * se_diversity
  ) %>%
  left_join(cld_df)


# order the tax_time according to the levels
summary_alphadiv_df$Type_site <- factor(summary_alphadiv_df$Type_site, levels = levels(alphadiv_df$Type_site))


#####################
# Plot 
# Plot the alpha diversity (Shannon index) per Subsite 
shannon_plot_ITS <- ggplot(alphadiv_df, aes(x = Type_site, y = Shannon_index)) +
  geom_boxplot(aes(color = Type), linewidth = boxplot_linewidth, outlier.shape = NA) +
  geom_point(aes(fill = Type, 
                 color = Type),
             shape = 21,
             size = point_size,  # make sure point_size is defined in your environment
             alpha = 0.75,
             position = position_jitter(width = 0.05, height = 0, seed = 10)) +
  scale_fill_manual(values = eifel_type_pal) +
  scale_color_manual(values = eifel_type_pal) +
  scale_y_continuous(limits = c(0, 5.25), breaks = seq(0, 5, by = 1), expand = c(0, 0)) +
  main_theme_paper +  
  guides(fill = guide_legend(title = "Type", nrow = 1), color = guide_legend(title = "Type", nrow = 1)) +
  labs(x = "Type, site, sampling year",
       y = "Shannon index",
       title =  "Fungi") +
  geom_text(
    data = summary_alphadiv_df,
    aes(x = Type_site, y = max(alphadiv_df$Shannon_index)+0.25, label = group),
    color = "black",
    size = matching_size7,
    fontface = "bold"
  ) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1),
    # axis.ticks.x = element_blank(),
    legend.title.position = "top",
        # legend.position.inside = c(0.3, 0.25),
        aspect.ratio = 2/1) 


ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "ITS_alpha_EifelvsCAS_type.pdf"),
    plot = shannon_plot_ITS,
  width = half_page_width, height = half_page_width, units = "mm", dpi = 300
)

