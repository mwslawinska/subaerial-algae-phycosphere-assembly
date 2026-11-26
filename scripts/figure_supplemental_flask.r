######################
# Supplemental figures related to figure 5:
# flask experiment
######################
######################
mapping <- read.table(file = paste0(output_flask_16S.dir, "mapping_flask.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 


######################
# heatmap
asv_table_long_plus <- read.table( file = paste0(output_flask_16S.dir, "asv_table_long_plus.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
                                       filter(experiment == "algae_survey") %>%
                                       filter(SampleID %in% mapping$SampleID) %>%
         replace_incertae_sedis_NAs() %>%
      group_by(SampleID, Treatment, Timepoint, Tax_Time, Family) %>%
      dplyr::summarize(RA = sum(RA), .groups = "drop") %>%
      ungroup() %>%
      group_by(SampleID) %>%
      complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
      fill(Treatment, Timepoint, Tax_Time, .direction = "downup")


# --- 1. Filter families with >=1% mean RA in at least one site ---
fam_filter <- asv_table_long_plus %>%
  group_by(Treatment, Timepoint, Tax_Time, Family) %>%
  dplyr::summarise(mean_RA = mean(RA, na.rm = TRUE), .groups = "drop") %>%
  group_by(Family) %>%
  dplyr::summarise(max_mean_RA = max(mean_RA, na.rm = TRUE)) %>%
  filter(Family != "unknown") %>%
  filter(max_mean_RA >= 0.01) %>%
  pull(Family)

filtered_df <- asv_table_long_plus %>%
  filter(Family %in% fam_filter)

## ---- 2. Pivot to matrix ----
lfc_mat <- filtered_df %>%
  arrange(Family) %>%
  dplyr::select(SampleID, Family, RA) %>%
  pivot_wider(names_from = SampleID, values_from = RA, values_fill = 0) %>%
  as.data.frame(check.names = FALSE)

rownames(lfc_mat) <- lfc_mat$Family
lfc_mat <- lfc_mat %>%
  dplyr::select(-Family) %>%
  as.matrix()


## ---- 3. Column annotations ----
# Collect metadata for samples
sample_meta <- asv_table_long_plus %>%
  distinct(SampleID, Treatment, Timepoint, Tax_Time) %>%
  filter(SampleID %in% colnames(lfc_mat))

# Factor Treatment according to palette order
sample_meta$Treatment <- factor(
  sample_meta$Treatment, 
  levels = names(flask_pal_treatments)
)

# Factor Timepoint
sample_meta$Timepoint <- factor(
  sample_meta$Timepoint, 
  levels = c("day 0", "day 14", "day 21", "day 35")
)

# Arrange metadata by Treatment + Timepoint
sample_meta <- sample_meta %>%
  arrange(Treatment, Timepoint)

# Reorder matrix columns to match
lfc_mat <- lfc_mat[, sample_meta$SampleID]

## ---- 4. Column annotations (after reordering) ----

col_anno_df <- data.frame(
  Treatment = sample_meta$Treatment,
  Timepoint = sample_meta$Timepoint
)
rownames(col_anno_df) <- sample_meta$SampleID

# Color palettes
pal_treatment <- flask_pal_treatments
pal_time <- c(
  "day 0"  = sequential_hcl(n = 4, palette = "Terrain", rev = T, c = 20, h = 20, p = 2)[1],
  "day 14" = sequential_hcl(n = 4, palette = "Terrain", rev = T, c = 20, h = 20, p = 2)[2],
  "day 21" = sequential_hcl(n = 4, palette = "Terrain", rev = T, c = 20, h = 20, p = 2)[3],
  "day 35" = sequential_hcl(n = 4, palette = "Terrain", rev = T, c = 20, h = 20, p = 2)[4]
)

col_palettes <- list(
  Treatment = pal_treatment,
  Timepoint = pal_time
)
## ---- 4. Build heatmap ----
ht <- generate_heatmap_with_annotations(
  lfc_mat             = lfc_mat,
  color_type_diverging = FALSE,
  col_annotations     = col_anno_df,
  col_palettes        = col_palettes,
  heatmap_title       = "Family Relative Abundance",
  fontsize            = 10,
  width               = 21,
  height              = 16,
  show_row_names      = TRUE,
  show_col_names      = FALSE,
  separate_zero       = TRUE
)


## ---- 5. Legends ----
lgd_treatment <- Legend(
  title = "Treatment",
  at = names(pal_treatment),
  legend_gp = gpar(fill = unname(pal_treatment)),
  ncol = 1
)

lgd_time <- Legend(
  title = "Timepoint",
  at = names(pal_time),
  legend_gp = gpar(fill = unname(pal_time)),
  ncol = 1
)

lgd_heat <- Legend(
  title = "Relative abundance",
  col_fun = generate_col_fun_RA(lfc_mat, separate_zero = TRUE),
  direction = "horizontal"
)

combined_lgd <- list(lgd_treatment, lgd_time, lgd_heat)


## ---- 6. Save to PDF ----
pdf(paste0(figures_supplemental.dir, "flask/S_bacteria_heatmap_family_RA.pdf"),
    width = 21, height = 14)

draw(
  ht,
  ht_gap = unit(0.5, "inch"),
  annotation_legend_list = combined_lgd,
  annotation_legend_side = "right",
  padding = unit(c(1,1,1,1), "cm")
)

dev.off()

######################
# ratio of RA in a Treatment at a given Timepoint to the control RA at this timepoint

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
  Timepoint = gsub("d", "day ", timepoint)) %>%
  filter(Treatment != "Input CAS-derived bacteria")

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]



asv_table_long_plus_16S <- read.table( file = paste0(output_flask_16S.dir, "asv_table_long_plus.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
                                       
asv_table_long_plus_16S <- asv_table_long_plus_16S %>%
  filter(SampleID %in% extended_sample_data$SampleID) %>%
  filter(SampleID %in% mapping$SampleID) %>%
  mutate(Group = paste(Algae_number, timepoint, sep = "_")) %>%
  replace_incertae_sedis_NAs() %>%
  group_by(SampleID, Timepoint, Treatment, Tax_Time, Family) %>%
    dplyr::summarize(RA = sum(RA), .groups = "drop") %>%
    ungroup() %>%
  group_by(SampleID) %>%
  # if a Family is missing in a sample, add it with RA = 0
  complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
  # fill in the other info for the newly added rows (according to the SampleID)
  fill(Timepoint, Treatment, Tax_Time, .direction = "downup") %>%
  group_by(Timepoint, Treatment, Tax_Time, Family) %>%
    dplyr::summarize(RA = mean(RA), .groups = "drop") %>%
    group_by(Timepoint, Treatment, Tax_Time) %>%
    dplyr::mutate(RA = RA / sum(RA))


asv_table_long_plus_16S$Treatment<- factor(asv_table_long_plus_16S$Treatment, levels = legend_order_flask)

################################
# Ratio of families vs control
################################

avg_df <- asv_table_long_plus_16S %>%          
  ungroup()

families_keep <- avg_df %>%
  filter(!is.na(Family), !Family %in% c("unknown", "Unknown", "unclassified")) %>%
  group_by(Family) %>%
  dplyr::summarise(max_RA = max(RA, na.rm = TRUE), .groups = "drop") %>%
  filter(max_RA >= 0.01) %>%
  pull(Family)

# Get the reference abundances 
ref_df <- avg_df %>%
  ungroup() %>%
  filter(Treatment == "No alga control") %>%
  dplyr::select(Family, Timepoint, ref_RA = RA)

# Join reference back and compute ratios
ratio_df <- avg_df %>%
  filter(Treatment != "No alga control") %>%
  group_by(Treatment) %>%
  # Ensure all Family × Treatment combinations exist
  complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
  left_join(ref_df) %>%
  mutate(Ratio = RA / ref_RA,
         case_type = case_when(
           !is.na(RA) & is.na(ref_RA) ~ "only Treatment",
           RA != 0 & ref_RA == 0 ~ "only Treatment",
           is.na(RA) & !is.na(ref_RA) ~ "only control",
           RA == 0 & ref_RA != 0 ~ "only control",
           RA == 0 & ref_RA == 0 ~ "not detected",
           TRUE ~ "normal"
         )) %>%
  filter(Family %in% families_keep & Family %in% ref_df$Family) 

# Squish ratios to avoid extreme range
squish_limit <- 50
ratio_df <- ratio_df %>%
  mutate(Ratio_squish = scales::squish(Ratio, c(1/squish_limit, squish_limit)),
         Ratio_label = case_when(
           case_type == "only Treatment" ~ "",
           case_type == "only control" ~ "",
           case_type == "not detected" ~ "",
           TRUE ~ sprintf("%.1f", Ratio)
         ))

# Color palette (colorblind safe, diverging through white)

cb_palette <- diverging_hcl(7, palette = "Blue-Red 3")

deep_red <- cb_palette[length(cb_palette)]  # deep red for "only trt"
deep_blue <- cb_palette[1]                  # deep blue for "only ctrl"

# Preserve Family order from your palette
ratio_df$Family <- factor(
  ratio_df$Family,
  levels = rev(names(bact_tax_family_pal)[names(bact_tax_family_pal) %in% unique(ratio_df$Family)])
)


ratio_df$Treatment <- factor(ratio_df$Treatment, 
                                   levels = legend_order_flask[legend_order_flask %in% unique(ratio_df$Treatment)])


# Plot
ratio_tiles <- ggplot(ratio_df, aes(x = Treatment, y = Family)) +
  # normal ratios
  geom_tile(data = subset(ratio_df, case_type == "normal"),
            aes(fill = Ratio_squish), color = "white") +
  # special cases
  geom_tile(data = subset(ratio_df, case_type == "only Treatment"),
            fill = deep_red, color = "white") +
  geom_tile(data = subset(ratio_df, case_type == "only control"),
            fill = deep_blue, color = "white") +
  geom_tile(data = subset(ratio_df, case_type == "not detected"),
            fill = "white", color = "white") +
  geom_text(aes(label = Ratio_label), size = 2) +
  
  # continuous scale for ratios
  scale_fill_gradientn(
    name = "RA in Treatment / RA in No alga control",
    colors = cb_palette,
    limits = c(1/squish_limit, squish_limit),
    trans = "log10",
    breaks = c(1/squish_limit, 1, squish_limit),
    labels = c(paste(1/squish_limit), "1", paste0( squish_limit)),
    guide = guide_colorbar(order = 1)
  ) +
  
  ggnewscale::new_scale_fill() +
  
  # special cases legend
  geom_tile(data = subset(ratio_df, case_type != "normal"),
            aes(fill = case_type), color = "white") +
  scale_fill_manual(
    name = "Special cases",
    values = c("only Treatment" = deep_red,
               "only control" = deep_blue,
               "not detected" = "white"
               ),
    labels = c("only Treatment" = "Present only in Treatment",
               "only control" = "Present only in No alga control",
               "not detected" = "Not detected in either"),
    guide = guide_legend(order = 2)
  ) +
  ylab("Family") +
  xlab("Treatment")+
  scale_y_discrete(
    limits = levels(ratio_df$Family) 
  ) +
  scale_x_discrete(labels = legend_labels_clean_flask) +
  main_theme_paper +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.box = "vertical",
        legend.title.position = "top") +
  facet_wrap2(.~Timepoint)


ggsave(filename = paste0(figures_supplemental.dir, "flask/S_flask_ratio2control.pdf"),
       plot = ratio_tiles,
       width = full_page_width, height = full_page_width, units = "mm", dpi = 600)


# ratio of Comamonadaceae RA to Pseudomonadaceae RA
# Aggregate data at the chosen taxonomic level and normalize RA per site
pre_ratio_df <- asv_table_long_plus_16S %>%     
  ungroup()

comamo_df <- pre_ratio_df %>%
  filter(Family == "Comamonadaceae") %>% 
  dplyr::rename("Comamonadaceae_RA" = "RA") %>%
  dplyr::select(-Family)

pseudo_df <- pre_ratio_df %>%
  filter(Family == "Pseudomonadaceae")%>% 
  dplyr::rename("Pseudomonadaceae_RA" = "RA") %>%
  dplyr::select(-Family)

ratio_df <- comamo_df %>%
  left_join(pseudo_df) %>%
  mutate(Ratio_C2P = case_when(
    Pseudomonadaceae_RA == 0 & Comamonadaceae_RA > 0 ~ Inf,
    Pseudomonadaceae_RA == 0 & Comamonadaceae_RA == 0 ~ NA_real_,
    TRUE ~ Comamonadaceae_RA / Pseudomonadaceae_RA
  ))

# Prepare the ratio_df summary if not already done
ratio_df_summary <- ratio_df %>%
  group_by(Treatment, Timepoint) %>%
  dplyr::summarise(mean_ratio = mean(Ratio_C2P, na.rm = TRUE),
            se = sd(Ratio_C2P, na.rm = TRUE)/sqrt(n()), .groups = "drop") %>%
  mutate(Ratio_label = round(mean_ratio, 2))

# Factor for pretty Treatment labels
ratio_df_summary$Treatment_pretty <- factor(
  ratio_df_summary$Treatment,
  levels = rev(legend_order_flask[legend_order_flask %in% unique(ratio_df_summary$Treatment)])
)

# Squish the ratio to limit extremes
squish_limit <- 50
ratio_df_summary$Ratio_squish <- scales::squish(ratio_df_summary$mean_ratio, range = c(1/squish_limit, squish_limit))

# Color palette
cb_palette <- diverging_hcl(100, h = c(240, 0), c = 100, l = c(35, 95), power = 1)
deep_red <- cb_palette[length(cb_palette)]

# Tile plot
ratio_tile_treatment <- ggplot(ratio_df_summary, aes(x = Timepoint, y = Treatment_pretty, fill = Ratio_squish)) +
  geom_tile(color = "white") +
  geom_text(aes(label = Ratio_label), size = 3) +
  scale_fill_gradientn(
    name = "Comamonadaceae / Pseudomonadaceae",
    colors = cb_palette,
    limits = c(1/squish_limit, squish_limit),
    trans = "log10",
    breaks = c(1/squish_limit, 1, squish_limit),
    labels = c(paste0( 1/squish_limit), "1", paste0(squish_limit))
  ) +
  ylab("Treatment") +
  scale_y_discrete(labels = legend_labels_clean_flask) +
  xlab("Timepoint") +
  main_theme_paper +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 8),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title.position = "top"
  )

ratio_tile_treatment

ggsave(filename = paste0(figures_supplemental.dir, "flask/S_flask_Comamonadaceae2Pseudomonadaceae_treatment_tiles.pdf"),
       plot = ratio_tile_treatment,
       width = half_page_width, height = twothirds_page_width, units = "mm", dpi = 600)

######################
# Alluvial plot on ASV level
######################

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
  filter(Treatment != "Input CAS-derived bacteria")

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]

######################
# average dendrogram
# transpose ASV table to samples x ASVs
asv_table_t <- t(average_raref_matrix) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("SampleID")

# merge with metadata
asv_with_meta <- asv_table_t %>%
  left_join(extended_sample_data, by = "SampleID")

# create grouping variable
asv_with_meta <- asv_with_meta %>%
  mutate(Group = paste(Algae_number, timepoint, sep = "_"))

# average ASV abundances per group
asv_grouped <- asv_with_meta %>%
  dplyr::select(-colnames(extended_sample_data)) %>% # drop non-numeric cols except Group
  group_by(Group) %>%
  dplyr::summarise(across(everything(), mean, na.rm = TRUE))

# convert back to matrix with ASVs as rows, groups as columns
asv_grouped_matrix <- asv_grouped %>%
  column_to_rownames("Group") %>%
  t()


# now calculate Bray-Curtis on transposed grouped matrix
bc_dmat_grouped <- vegan::vegdist(t(asv_grouped_matrix), method = "bray")


bc_dmat_hc <- hclust(bc_dmat_grouped, method = "ward.D2")

dend <- as.dendrogram(bc_dmat_hc)

extended_sample_data_short <- extended_sample_data %>%
  dplyr::select(c("Algae_number", "timepoint", "Treatment", "Timepoint")) %>%
  unique() %>%
  mutate(Group = paste(Algae_number, timepoint, sep = "_"))
# Extract Treatment information
site_info <- data.frame(Group = colnames(asv_grouped_matrix)) %>%
  left_join(extended_sample_data_short) %>%
  dplyr::select(c(Group, Timepoint, Treatment))

# Create a mapping from SampleID to Treatment
site_mapping <- setNames(site_info$Treatment, site_info$Group)

color_mapping <- flask_pal_treatments[site_mapping]

# # Assign colors to labels in the dendrogram
labels_colors(dend) <- color_mapping[order.dendrogram(dend)]
# 
# # Optionally, color branches by Treatment_pot
dend <- color_branches(dend, col = color_mapping[order.dendrogram(dend)])

# Assign colors to labels and branches
dend <- dend %>%
  set("branches_lwd", 0.5) %>%  
  set("labels_cex", 0.8)      # Smaller label size

#####################
# plot the dendrogram in a nice way
# transform dendrogram into phylo obejct suitable for ggtree
phylo_tree <- as.phylo(dend)


# Create a data frame for the leaf labels and their corresponding site
leaf_labels_average <- data.frame(
  label = labels(dend),
  Treatment = extended_sample_data_short$Treatment[match(labels(dend), extended_sample_data_short$Group)],
  Timepoint = extended_sample_data_short$Timepoint[match(labels(dend), extended_sample_data_short$Group)]
)

# Plot the phylogenetic tree using ggtree
p1_average <- ggtree(phylo_tree) + main_theme_paper  +
geom_tree(size = 0.25)   # thinner dendrogram lines
  
p1_average_check <- p1_average + geom_text(aes(label=node), hjust=-.3) + geom_tiplab(color = "blue")
# check how to best visualize
p1_average_check
# to have no alga control on the left
p1_average <- ggtree::rotate(p1_average, 31) 
p1_average <- ggtree::rotate(p1_average, 38) 
p1_average <- ggtree::rotate(p1_average, 43) 
p1_average <- ggtree::rotate(p1_average, 47) 
p1_average <- ggtree::rotate(p1_average, 39) 
p1_average <- ggtree::rotate(p1_average, 53) 
p1_average <- ggtree::rotate(p1_average, 36) 
p1_average <- ggtree::rotate(p1_average, 34) 

p1_average_check <- p1_average + geom_text(aes(label=node), hjust=-.3) + geom_tiplab(color = "blue")

# Determine the maximum x-coordinate for the tips
max_x_average <- max(p1_average$data$x)

# Reorder leaf_labels to match the order of labels in the dendrogram
p1_tiplabels <- p1_average$data %>%
  filter(isTip == T) %>%
  arrange(y) %>%
  dplyr::select(label)

leaf_labels_average <- leaf_labels_average[match(p1_tiplabels$label, leaf_labels_average$label), ]
# Add points at the tips


dendrogram_plot_average <- p1_average +
  scale_size_manual(values = c(
    "day 14" = day14_size,
    "day 21" = day21_size,
    "day 35" = day35_size)) +
  scale_fill_manual(values = flask_pal_treatments, breaks = legend_order_flask, labels = legend_labels_clean_flask) +
  scale_color_manual(values = flask_pal_treatments, breaks = legend_order_flask, labels = legend_labels_clean_flask) +
  guides(color = guide_legend(nrow = 6), fill = guide_legend(nrow = 6),
         size = guide_legend(title = "Timepoint")) +
  geom_point(data = leaf_labels_average, aes(y = seq_along(label), x = max_x_average, 
                                             size = Timepoint,
                                             fill = Treatment, color = Treatment), 
             shape = 21, alpha = 1) +
  scale_size_manual(values = c(
    "day 14" = day14_size,
    "day 21" = day21_size,
    "day 35" = day35_size)) +
  labs(
    size = "Timepoint",
    fill = "Treatment", color = "Treatment") +
  coord_flip(clip = "off") +
  scale_x_reverse() +
  theme(legend.position = "inside",
        legend.position.inside = c(0.25, 0.87))


# relative abundances
asv_table_long_plus_16S <- read.table( file = paste0(output_flask_16S.dir, "asv_table_long_plus.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(SampleID %in% extended_sample_data$SampleID) %>%
  mutate(Group = paste(Algae_number, timepoint, sep = "_"))


# remove NAs
asv_table_long_plus_16S <- replace_incertae_sedis_NAs(asv_table_long_plus_16S) 


asv_table_long_plus_16S$Treatment<- factor(asv_table_long_plus_16S$Treatment, levels = legend_order_flask)

asv_table_long_plus_16S$Group <- factor(asv_table_long_plus_16S$Group,
                                        levels = p1_tiplabels$label)

# change ASV IDs to the pretty ones
prettyID <- asv_table_long_plus_16S %>%
dplyr::select(ID) %>%
unique()

prettyID$newID <- paste0("ASV_", seq_len(nrow(prettyID)))

write.table(prettyID, file = paste0(output.dir, "16S_ID2prettyID.tsv"), 
                                       sep = "\t", quote = FALSE, row.names = FALSE)

prettyID <- prettyID %>%
dplyr::select(ID, newID)

asv_table_long_plus_16S <- asv_table_long_plus_16S %>% 
left_join(prettyID)

alluplot_16S <- plot_alluvial_tax_flexible(data = asv_table_long_plus_16S,
                                           tax_level = "newID",
                                           group_col = "Group",
                                           groups = levels(asv_table_long_plus_16S$Group),
                                           low_abund_threshold = 0.01,
                                           line_width = 0.2,
                                           theme_obj = main_theme_paper,
                                           x_axis_label = "Treatment")

alluplot_16S_p <- alluplot_16S$plot 


# dendrogram + alluvial plot
dendrogram_alluplot_16S <- (alluplot_16S_p + 
                              theme(
                                axis.title.x = element_blank(),
                                axis.ticks.x = element_blank(),
                                axis.text.x = element_blank(),
                                legend.position = "none",plot.margin = margin(0,0,0,0))) %>% 
  insert_top((dendrogram_plot_average +
              guides(fill = "none", color = "none", size = "none")), height = 0.25) 

legend_alluplot_16S <- ggpubr::get_legend(alluplot_16S_p + 
                                            guides(
                                              fill = guide_legend(ncol =4, title = "ASV")))


legend_dendrogram_16S <- ggpubr::get_legend(
  dendrogram_plot_average + 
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
  filename = paste0(figures_supplemental.dir, "flask/S_figure_flask_alludendrogram_ASV.pdf"),
  plot = p_allu,
  # plot = as.ggplot(dendrogram_alluplot_16S),
  width = full_page_width, height = 60, units = "mm", dpi = 600
)


######################
# Heatmap
# RA of an ASV for each Sample 
# annotation columns: Sample (Treatment, Timepoint)
# annotation rows: Which compartment the ASV was enriched in?

######################

# --- 1. Load and prep ASV table ---
asv_table_long_plus <- read.table(
  file = paste0(output_flask_16S.dir, "asv_table_long_plus.tsv"),
  sep = "\t", quote = "", header = TRUE, check.names = FALSE, fill = TRUE, comment.char = "?"
) %>% filter(experiment == "algae_survey") %>%
                                       filter(SampleID %in% mapping$SampleID) %>%
  filter(Treatment != "Input CAS-derived bacteria") %>%
  group_by(SampleID, Treatment, Timepoint, Tax_Time, ID) %>%
  dplyr::summarise(RA = sum(RA), .groups = "drop") %>%
  ungroup() %>%
  group_by(SampleID) %>%
  complete(ID = unique(pull(., ID)), fill = list(RA = 0)) %>%
  fill(Treatment, Timepoint, Tax_Time, .direction = "downup")

# Load flask enriched 

flask_enriched <-  read.csv(paste0(output_flask_16S.dir, "wilcoxon_ref_noalgacontrol_filtering005sample1_significant_ASVs_enrichment_extended.tsv"), sep='\t')  

# add a column to the enriched data frame with the status (enriched)
flask_enriched <- flask_enriched %>%
  mutate(ASV_status = "enriched") %>%
  dplyr::rename("ID" = "ASV")  


# --- 2. Keep only ASVs enriched somewhere ---
asv_to_keep <- unique(flask_enriched$ID)
asv_filtered <- asv_table_long_plus %>% 
filter(ID %in% asv_to_keep)

# --- 3. Pivot to RA matrix (rows = ASVs, columns = samples) ---
asv_mat <- asv_filtered %>%
  dplyr::select(SampleID, ID, RA) %>%
  pivot_wider(names_from = SampleID, values_from = RA, values_fill = 0) %>%
  as.data.frame(check.names = FALSE)

rownames(asv_mat) <- asv_mat$ID
asv_mat <- asv_mat %>% 
dplyr::select(-ID) %>% as.matrix()

# --- 4. Build sample annotations ---
sample_meta <- asv_filtered %>%
  distinct(SampleID, Treatment,Timepoint) %>%
  filter(SampleID %in% colnames(asv_mat)) %>%
  arrange(match(SampleID, colnames(asv_mat)))

# Ensure factor order for Treatment_layer
sample_meta$Treatment <- factor(
  sample_meta$Treatment,
  levels = legend_order_flask[legend_order_flask %in% unique(sample_meta$Treatment)]  # or set manually for a specific order
)

# Order samples by Treatment_layer (and within, by Treatment or Soil_layer if needed)
sample_meta <- sample_meta %>%
  arrange(Treatment, Timepoint)

# Reorder columns in the abundance matrix
asv_mat <- asv_mat[, sample_meta$SampleID]

pal_time <- c(
    "day 14" = sequential_hcl(n = 4, palette = "Terrain", rev = T, c = 20, h = 20, p = 2)[2],
  "day 21" = sequential_hcl(n = 4, palette = "Terrain", rev = T, c = 20, h = 20, p = 2)[3],
  "day 35" = sequential_hcl(n = 4, palette = "Terrain", rev = T, c = 20, h = 20, p = 2)[4]
)

col_palettes <- list(
  Timepoint = pal_time,
  Treatment = flask_pal_treatments
)
# Reorder column annotations
col_anno_df <- data.frame(
  Timepoint = sample_meta$Timepoint,
  Treatment  = sample_meta$Treatment
)
rownames(col_anno_df) <- sample_meta$SampleID




# --- 5. Build binary enrichment matrix ---
enrich_categories <- unique(flask_enriched$Enriched_compartment_description)
enrichment_matrix <- expand.grid(
  ID = unique(flask_enriched$ID),
  Enriched_compartment_description = enrich_categories
) %>%
  left_join(
    flask_enriched %>% mutate(Enriched = TRUE) %>%
      dplyr::select(ID, Enriched_compartment_description, Enriched),
    by = c("ID", "Enriched_compartment_description")
  ) %>%
  mutate(Enriched = ifelse(is.na(Enriched), FALSE, Enriched)) %>%
  pivot_wider(
    names_from = Enriched_compartment_description,
    values_from = Enriched,
    values_fill = FALSE
  )

enrichment_matrix <- as.data.frame(enrichment_matrix)
rownames(enrichment_matrix) <- enrichment_matrix$ID
enrichment_matrix <- enrichment_matrix %>% dplyr::select(-ID)

# --- 6. Align with abundance matrix ---
enrichment_matrix <- enrichment_matrix[rownames(asv_mat), , drop = FALSE]

# --- 7. Define colors for each enrichment category 

enrich_colors <- c(
    flask_pal_treatments[!(names(flask_pal_treatments) %in% c("Input CAS-derived bacteria", "No alga control"))],
setNames(c("#522C00", "#928261", "#EC9FA7", "#913857"),
c("enriched in no alga control in comparison with phycosphere samples", 
"enriched in phycosphere samples in comparison with no alga control",
"enriched for Streptophyta hosts",
"enriched for Chlorophyta hosts"  )
)
) 

enrichment_matrix <- enrichment_matrix[, names(enrich_colors), drop = F]

# Ensure enrichments align with colors and data
common_enrichments <- intersect(colnames(enrichment_matrix), names(enrich_colors))

dot_annos <- lapply(common_enrichments, function(cat) {
  vals <- enrichment_matrix[[cat]]
  vals_logical <- ifelse(is.na(vals), FALSE, as.logical(vals))

  # vector of colors for the points: color if TRUE, NA (no point) if FALSE
  pt_cols <- ifelse(vals_logical, enrich_colors[[cat]], NA)

  anno_simple(
    vals_logical,
    which = "row",
    pch = 16,                           # solid circle
    pt_gp = gpar(col = pt_cols),        # <-- color dots directly
    pt_size = unit(2.5, "mm"),
    gp = gpar(col = NA, fill = NA),     # no background rectangles
    border = FALSE,
    col = c("TRUE" = "white", "FALSE" = "white")  # dummy col mapping
  )
})
names(dot_annos) <- common_enrichments

dot_anno <- do.call(
  rowAnnotation,
  c(dot_annos,
    list(
      show_annotation_name = FALSE,
      width = unit(length(common_enrichments) * 3, "mm"),
      show_legend = FALSE
    )
  )
)

## ---- 9. Add annotation according to bacterial families ----
bact_anno <- read.table(
  file = paste0(base.dir, "output/flask/16S/16S_taxonomy.tsv"),
  sep = "\t", quote = "", header = TRUE, check.names = FALSE, fill = TRUE, comment.char = "?"
) %>%
replace_incertae_sedis_NAs() %>%
filter(ID %in% asv_to_keep) %>%
dplyr::select(ID, Family)

# reorder based on asv_mat rownames
bact_anno <- as.data.frame(bact_anno)
rownames(bact_anno) <- bact_anno$ID

bact_anno <- bact_anno %>%
dplyr::select(-ID)


bact_anno <- bact_anno[rownames(asv_mat),, drop = FALSE]
all(rownames(bact_anno) == rownames(asv_mat))

bact_anno_obj <- HeatmapAnnotation(
  df = bact_anno,
  col = list(
    Family = bact_tax_family_pal[
      names(bact_tax_family_pal) %in% unique(bact_anno$Family)
    ]
  ),  
  show_legend = FALSE,
  which = "row",
  show_annotation_name = FALSE
) 
## ---- 10. Legends ----
names(flask_pal_treatments) %in% c("Input CAS-derived bacteria", "No alga control")
lgd_treatment <- Legend(
  title = "Treatment",
  at = names(flask_pal_treatments)[!(names(flask_pal_treatments) %in% c("Input CAS-derived bacteria", "No alga control"))],
  labels = names(flask_pal_treatments)[!(names(flask_pal_treatments) %in% c("Input CAS-derived bacteria", "No alga control"))],
  legend_gp = gpar(fill = unname(flask_pal_treatments[!(names(flask_pal_treatments) %in% c("Input CAS-derived bacteria", "No alga control"))])),
  ncol = 1,
  labels_gp = gpar(fontsize = 7)
)

lgd_time <- Legend(
  title = "Timepoint",
  at = names(pal_time),
  legend_gp = gpar(fill = unname(pal_time)),
  ncol = 1,
  labels_gp = gpar(fontsize = 7)
)

lgd_enrichment <- Legend(
  title = "Enrichment category",
  at = names(enrich_colors),
  labels = names(enrich_colors),
  legend_gp = gpar(fill = unname(enrich_colors)),
  ncol = 1,
  labels_gp = gpar(fontsize = 7)
)

lgd_bact_family <- Legend(
  title = "Bacteria - family",
  at = names(bact_tax_family_pal)[
      names(bact_tax_family_pal) %in% unique(bact_anno$Family)],
  legend_gp = gpar(fill = bact_tax_family_pal[
      names(bact_tax_family_pal) %in% unique(bact_anno$Family)
    ]),
  ncol = 1,
  labels_gp = gpar(fontsize = 7)
)
combined_lgd <- list(lgd_time, lgd_treatment, lgd_enrichment, lgd_bact_family)


# --- 11. Build abundance heatmap ---

# color function
col_fun <- generate_col_fun_RA_auto(asv_mat, 
quantile_probs = c(0.01, 0.5, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.975, 1),
separate_zero = T)


ht <- Heatmap(
  asv_mat,
  name = "Relative abundance",
  col = col_fun,
  heatmap_legend_param = list(
    at = attr(col_fun, "legend_breaks"),
    labels = attr(col_fun, "legend_labels")
  ),
  top_annotation = HeatmapAnnotation(df = col_anno_df, col = col_palettes,  
  show_legend = FALSE,
  show_annotation_name = FALSE),
  left_annotation = dot_anno,
  right_annotation = bact_anno_obj,
  show_row_names = FALSE,
  show_column_names = FALSE,
  show_row_dend = FALSE, 
  cluster_columns = F,
  cluster_rows = T
)




# --- 12. Save ---
pdf(paste0(figures_supplemental.dir, "flask/S_ASV_RA_heatmap_with_enrichment_dots.pdf"),
    width = 21, height = 14)

draw(
  ht,
  ht_gap = unit(0.5, "inch"),
  annotation_legend_list = combined_lgd,
  annotation_legend_side = "right",
  padding = unit(c(1,1,1,1), "cm")
)

dev.off()