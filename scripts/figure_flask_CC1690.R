######################
# Figure - flask experiment for control and CC-1690 only
# beta - cPCoA for all samples, chlorophytes and streptophytes alone
# dendrogram with barplots, average per Treatment and Timepoint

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
  Timepoint = gsub("d", "day ", timepoint),
  Algae_group = ifelse(Treatment %in% c("Input CAS-derived bacteria", "No alga control"), "No alga control", Algae_group)) %>%
  filter(Treatment %in% c("Input CAS-derived bacteria", "No alga control", "C. reinhardtii (CC-1690)"))

average_raref_matrix <- average_raref_matrix[, (colnames(average_raref_matrix) %in% extended_sample_data$SampleID)]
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
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = flask_pal_treatments, breaks = str_wrap(legend_order_flask), labels = legend_labels_clean_flask) +
  scale_color_manual(values = flask_pal_treatments, breaks = str_wrap(legend_order_flask), labels = legend_labels_clean_flask) +
  guides(color = guide_legend(nrow = 13), fill = guide_legend(nrow = 13),
         size = guide_legend(title = "Timepoint")) +
  scale_size_manual(values = c("day 0" = 1,
                               "day 14" =1.5,
                               "day 21" = 2,
                               "day 35" = 2.5)) +
  main_theme_paper_beta +
  scale_x_continuous(limits = c(-0.3, 0.25), breaks = seq(-0.3, 0.25, 0.15), expand = c(0,0), labels = function(x) round(x, 2)) +
  scale_y_continuous(limits = c(-0.6, 0.2), breaks = seq(-0.6, 0.2, 0.15), expand = c(0,0), labels = function(y) round(y, 2)) +
  # coord_fixed(1) +
  theme(aspect.ratio = 1) +
  labs(fill = "Treatment", color = "Treatment", size = "Timepoint",
       title = paste0("~ Treatment,  \n explained variance = ",format(100 * variance, digits=3), " %; P=", format(p.val, digits=2))) 

cPCoA_plot_flask_full




asv_table_long_plus_16S <- read.table( file = paste0(output_flask_16S.dir, "asv_table_long_plus.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(SampleID %in% extended_sample_data$SampleID) %>%
  mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS-derived bacteria", "No alga control"), "No alga", "Alga"),
  Timepoint = gsub("d", "day ", timepoint),
  Tax_Time = paste(Treatment, Timepoint, sep = ", "))

# remove NAs
asv_table_long_plus_16S <- replace_incertae_sedis_NAs(asv_table_long_plus_16S) 


######################
# barplot
asv_table_long_plus_16S_4barplot <- asv_table_long_plus_16S

asv_table_long_plus_16S_4barplot <- asv_table_long_plus_16S %>%
  ungroup() %>%
  group_by(SampleID, Timepoint, Treatment, Tax_Time, Family) %>%
  # calculate a sum of RA per family
  dplyr::summarize(RA = sum(RA), .groups = "drop") %>%
  ungroup() %>%
  group_by(SampleID) %>%
  # if a Family is missing in a sample, add it with RA = 0
  complete(Family = unique(pull(asv_table_long_plus_16S_4barplot, Family)), fill = list(RA = 0)) %>%
  # fill in the other info for the newly added rows (according to the SampleID)
  fill(Timepoint, Treatment, Tax_Time, .direction = "downup") %>%
  ungroup()  %>%
  # group by Treatment, Timepoint, Tax_Time and Family to calculate average RA per condition
  group_by(Timepoint, Treatment, Tax_Time, Family) %>%
  dplyr::summarize(RA = mean(RA), .groups = "drop") %>%
  # re-normalize RA per condition
  group_by(Timepoint, Treatment, Tax_Time) %>%
  dplyr::mutate(RA = RA / sum(RA)) %>%
  # assign low abundant to "low abundant", here RA below 1%
  mutate(Family = ifelse(RA < 0.01, "low abundant", Family)) %>%
  filter(Tax_Time %in% c("Input CAS-derived bacteria, day 0",
                                                      "No alga control, day 14",
                                                      "C. reinhardtii (CC-1690), day 14",
                                                      "No alga control, day 21",
                                                      "C. reinhardtii (CC-1690), day 21",
                                                      "No alga control, day 35" ,
                                                      "C. reinhardtii (CC-1690), day 35"
                                           ))
  

asv_table_long_plus_16S_4barplot$Tax_Time <- factor(asv_table_long_plus_16S_4barplot$Tax_Time,
                                           levels = c("Input CAS-derived bacteria, day 0",
                                                      "No alga control, day 14",
                                                      "C. reinhardtii (CC-1690), day 14",
                                                      "No alga control, day 21",
                                                      "C. reinhardtii (CC-1690), day 21",
                                                      "No alga control, day 35" ,
                                                      "C. reinhardtii (CC-1690), day 35"
                                           ))

asv_table_long_plus_16S_4barplot$Treatment <- factor(asv_table_long_plus_16S_4barplot$Treatment,
                                                    levels = c("Input CAS-derived bacteria", "No alga control", "C. reinhardtii (CC-1690)"))

asv_table_long_plus_16S_4barplot$Family <- factor(asv_table_long_plus_16S_4barplot$Family,
                                                     levels = names(bact_tax_family_pal)[names(bact_tax_family_pal) %in% asv_table_long_plus_16S_4barplot$Family])

barplot_CC1690v <- asv_table_long_plus_16S_4barplot %>%
  ggplot(aes(x = Treatment, y = RA, fill = Family)) +
  geom_col(color = "black", width = 0.8, linewidth = 0.2) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0,1, 0.1)
                     ) +
  main_theme_paper +
  scale_x_discrete(labels = legend_labels_clean_flask) +
  theme(axis.text.x = element_text(angle = 45, hjust =1)) +
  facet_grid(.~Timepoint,
             scales = "free", space = "free_x",
  ) +
  scale_fill_manual(values = bact_tax_family_pal, limits = force, na.value = "black") +
  labs(y = "Relative abundance", x = element_blank()) +
  guides(
    fill = guide_legend(ncol =1, title = "Family"))



######################
# assemble together


######################
# with barplot

cPCoA2save <- cPCoA_plot_flask_full +
  guides(fill = guide_legend(ncol = 1), color = guide_legend(ncol = 1), size = guide_legend(nrow = 1)) + 
    theme(legend.position = "inside", 
          legend.position.inside = c(0.55,0.35),
          legend.box = "vertical",
          plot.margin = margin(0,0,0,0))

cPCoA2savenl <- cPCoA_plot_flask_full +
  guides(fill = guide_legend(ncol = 1), color = guide_legend(ncol = 1), size = guide_legend(nrow = 1)) + 
  theme(legend.position = "none", 
        legend.position.inside = c(0.55,0.35),
        legend.box = "vertical",
        plot.margin = margin(0,0,0,0))
ggsave(
  filename = paste0(figures_combined.dir, "flask_CC1690/figure_flask_CC1690_cpcoa.pdf"),
  plot = cPCoA2save,
  width = full_page_width/3, height = 60, units = "mm", dpi = 600
)

ggsave(
  filename = paste0(figures_combined.dir, "flask_CC1690/figure_flask_CC1690_cpcoanolegend.pdf"),
  plot = cPCoA2savenl,
  width = full_page_width/3, height = 60, units = "mm", dpi = 600
)
ggsave(
  filename = paste0(figures_combined.dir, "flask_CC1690/figure_flask_CC1690_barplotvertical.pdf"),
  plot = barplot_CC1690v,
  width = twothirds_page_width, height = 80, units = "mm", dpi = 600
)
