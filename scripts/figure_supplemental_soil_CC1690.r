######################
# Supplemental figures related to figure 2:
# soil, CC-1690
######################
######################

asv_table_long_plus_16S <- read.table( file = paste0(output_soil_16S.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")
asv_table_long_plus_16S <- asv_table_long_plus_16S %>%
  mutate(Group = paste(Algae_number, Soil_layer, sep = "_")) %>%
 replace_incertae_sedis_NAs() %>%
  group_by(SampleID, Treatment_layer, Treatment, Soil_layer,Family) %>%
    dplyr::summarize(RA = sum(RA), .groups = "drop") %>%ungroup() %>%
  group_by(SampleID) %>%
  # if a Family is missing in a sample, add it with RA = 0
  complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
  # fill in the other info for the newly added rows (according to the SampleID)
  fill(Treatment_layer, Treatment, Soil_layer, .direction = "downup") %>% 
  group_by(Treatment_layer, Treatment, Soil_layer, Family) %>%
  dplyr::summarize(RA = mean(RA)) %>%
  group_by(Treatment, Treatment_layer, Soil_layer) %>%
  dplyr::mutate(RA = RA/sum(RA)) 

asv_table_long_plus_16S$Treatment_layer <- factor(asv_table_long_plus_16S$Treatment_layer, levels = treatment_layer_legend_order)


################################
# Ratio of families vs Input CAS
################################

# Aggregate at Family level
avg_df <- asv_table_long_plus_16S %>%               # normalize
  group_by(Treatment_layer, Family) %>%
  dplyr::summarise(RA = sum(RA), .groups = "drop") %>%     # sum across ASVs in each family
  ungroup()

families_keep <- avg_df %>%
  filter(!is.na(Family), !Family %in% c("unknown", "Unknown", "unclassified")) %>%
  group_by(Family) %>%
  dplyr::summarise(max_RA = max(RA, na.rm = TRUE), .groups = "drop") %>%
  filter(max_RA >= 0.01) %>%
  pull(Family)

# Get the reference abundances (Input CAS)
ref_df <- avg_df %>%
  ungroup() %>%
  filter(Treatment_layer == "Input CAS, bulk soil") %>%
  dplyr::select(Family, ref_RA = RA)

# Join reference back and compute ratios
ratio_df <- avg_df %>%
  filter(Treatment_layer != "Input CAS, bulk soil") %>%
  ungroup() %>%
  group_by(Treatment_layer) %>%
  # Ensure all Family × Treatment combinations exist
  complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
  left_join(ref_df, by = c("Family")) %>%
  mutate(Ratio = RA / ref_RA,
         case_type = case_when(
           !is.na(RA) & is.na(ref_RA) ~ "only Treatment",
           RA != 0 & ref_RA == 0 ~ "only Treatment",
           is.na(RA) & !is.na(ref_RA) ~ "only Input CAS",
           RA == 0 & ref_RA != 0 ~ "only Input CAS",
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
           case_type == "only Input CAS" ~ "",
           case_type == "not detected" ~ "",
           TRUE ~ sprintf("%.1f", Ratio)
         ))

# Color palette (colorblind safe, diverging through white)

cb_palette <- diverging_hcl(7, palette = "Blue-Red 3")

deep_red <- cb_palette[length(cb_palette)]  # deep red for "only trt"
deep_blue <- cb_palette[1]                  # deep blue for "only CAS"

# Preserve Family order from your palette
ratio_df$Family <- factor(
  ratio_df$Family,
  levels = rev(names(bact_tax_family_pal_allu)[names(bact_tax_family_pal_allu) %in% unique(ratio_df$Family)])
)

ratio_df_cc1690 <- ratio_df %>%
  filter(Treatment_layer == "C. reinhardtii (CC-1690), surface")

ratio_df_cc1690$Treatment_layer <- factor(ratio_df_cc1690$Treatment_layer, 
                                                  levels = treatment_layer_legend_order)




ratio_tiles <- ggplot(ratio_df_cc1690, aes(x = Treatment_layer, y = Family)) +
  # normal ratios
  geom_tile(data = subset(ratio_df_cc1690, case_type == "normal"),
            aes(fill = Ratio_squish), color = "white") +
  # special cases
  geom_tile(data = subset(ratio_df_cc1690, case_type == "only Treatment"),
            fill = deep_red, color = "white") +
  geom_tile(data = subset(ratio_df_cc1690, case_type == "only Input CAS"),
            fill = deep_blue, color = "white") +
  geom_tile(data = subset(ratio_df_cc1690, case_type == "not detected"),
            fill = "white", color = "white") +
  geom_text(aes(label = Ratio_label), size = 2) +
  
  # continuous scale for ratios
  scale_fill_gradientn(
    name = "RA in treatment / RA in Input CAS",
    colors = cb_palette,
    limits = c(1/squish_limit, squish_limit),
    trans = "log10",
    breaks = c(1/squish_limit, 1, squish_limit),
    labels = c(paste(1/squish_limit), "1", paste0( squish_limit)),
    guide = guide_colorbar(order = 1)
  ) +
  
  ggnewscale::new_scale_fill() +
  
  # special cases legend
  geom_tile(data = subset(ratio_df_cc1690, case_type != "normal"),
            aes(fill = case_type), color = "white") +
  scale_fill_manual(
    name = "Special cases",
    values = c("only Treatment" = deep_red,
               "only control" = deep_blue,
               "not detected" = "white"
               ),
    labels = c("only Treatment" = "Present only in CC-1690 phycosphere",
               "only control" = "Present only in Input CAS",
               "not detected" = "Not detected in either"),
    guide = guide_legend(order = 2)
  ) +
  ylab("Family") +
  xlab("")+
  main_theme_paper +
  scale_y_discrete(limits = levels(ratio_df_cc1690$Family)) +
  scale_x_discrete(labels = treatment_layer_labels_clean) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.box = "vertical",
        legend.title.position = "top")


ggsave(filename = paste0(figures_supplemental.dir, "soil_CC1690/S_soil_bacteria_ratio2input_CC1690.pdf"),
       plot = ratio_tiles,
       width = half_page_width, height = 180, units = "mm", dpi = 600)


######################
# fungi
######################

# Load necessary data (preprocessed before)

######################
asv_table_long_plus_ITS <- read.table( file = paste0(output_soil_ITS.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

asv_table_long_plus_ITS <- asv_table_long_plus_ITS %>%
  mutate(Group = paste(Algae_number, Soil_layer, sep = "_")) %>%
  replace_incertae_sedis_NAs() %>%
  group_by(SampleID, Treatment_layer, Treatment, Soil_layer,Family) %>%
    dplyr::summarize(RA = sum(RA), .groups = "drop") %>%
   ungroup() %>%
  group_by(SampleID) %>%
  # if a Family is missing in a sample, add it with RA = 0
  complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
  # fill in the other info for the newly added rows (according to the SampleID)
  fill(Treatment_layer, Treatment, Soil_layer, .direction = "downup") %>% 
  group_by(Treatment_layer, Treatment, Soil_layer, Family) %>%
  dplyr::summarize(RA = mean(RA)) %>%
  group_by(Treatment, Treatment_layer, Soil_layer) %>%
  dplyr::mutate(RA = RA/sum(RA)) 


asv_table_long_plus_ITS$Treatment_layer <- factor(asv_table_long_plus_ITS$Treatment_layer, levels = treatment_layer_legend_order)


################################
# Ratio of families vs Input CAS
################################

# Aggregate at Family level
avg_df <- asv_table_long_plus_ITS %>%                # normalize
  group_by(Treatment_layer, Family) %>%
  dplyr::summarise(RA = sum(RA), .groups = "drop") %>%     # sum across ASVs in each family
  ungroup()

families_keep <- avg_df %>%
  filter(!is.na(Family), !Family %in% c("unknown", "Unknown", "unclassified")) %>%
  group_by(Family) %>%
  dplyr::summarise(max_RA = max(RA, na.rm = TRUE), .groups = "drop") %>%
  filter(max_RA >= 0.01) %>%
  pull(Family)

# Get the reference abundances (Input CAS)
ref_df <- avg_df %>%
  ungroup() %>%
  filter(Treatment_layer == "Input CAS, bulk soil") %>%
  dplyr::select(Family, ref_RA = RA)

# Join reference back and compute ratios
ratio_df <- avg_df %>%
  filter(Treatment_layer != "Input CAS, bulk soil") %>%
  group_by(Treatment_layer) %>%
  # Ensure all Family × Treatment combinations exist
  complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
  left_join(ref_df, by = c("Family")) %>%
  mutate(Ratio = RA / ref_RA,
         case_type = case_when(
           !is.na(RA) & is.na(ref_RA) ~ "only Treatment",
           RA != 0 & ref_RA == 0 ~ "only Treatment",
           is.na(RA) & !is.na(ref_RA) ~ "only Input CAS",
           RA == 0 & ref_RA != 0 ~ "only Input CAS",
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
           case_type == "only Input CAS" ~ "",
           case_type == "not detected" ~ "",
           TRUE ~ sprintf("%.1f", Ratio)
         ))

# Color palette (colorblind safe, diverging through white)

cb_palette <- diverging_hcl(7, palette = "Blue-Red 3")

deep_red <- cb_palette[length(cb_palette)]  # deep red for "only trt"
deep_blue <- cb_palette[1]                  # deep blue for "only CAS"

# Preserve Family order from your palette
ratio_df$Family <- factor(
  ratio_df$Family,
  levels = rev(names(fungi_tax_family_pal_allu)[names(fungi_tax_family_pal_allu) %in% unique(ratio_df$Family)])
)


ratio_df$Treatment_layer <- factor(ratio_df$Treatment_layer, 
                                   levels = treatment_layer_legend_order)


ratio_df_cc1690 <- ratio_df %>%
  filter(Treatment_layer == "C. reinhardtii (CC-1690), surface")

ratio_tiles <- ggplot(ratio_df_cc1690, aes(x = Treatment_layer, y = Family)) +
  # normal ratios
  geom_tile(data = subset(ratio_df_cc1690, case_type == "normal"),
            aes(fill = Ratio_squish), color = "white") +
  # special cases
  geom_tile(data = subset(ratio_df_cc1690, case_type == "only Treatment"),
            fill = deep_red, color = "white") +
  geom_tile(data = subset(ratio_df_cc1690, case_type == "only Input CAS"),
            fill = deep_blue, color = "white") + 
  geom_tile(data = subset(ratio_df_cc1690, case_type == "not detected"),
            fill = "white", color = "white") +
  geom_text(aes(label = Ratio_label), size = 2) +
  
  # continuous scale for ratios
  scale_fill_gradientn(
    name = "RA in treatment / RA in Input CAS",
    colors = cb_palette,
    limits = c(1/squish_limit, squish_limit),
    trans = "log10",
    breaks = c(1/squish_limit, 1, squish_limit),
    labels = c(paste(1/squish_limit), "1", paste0( squish_limit)),
    guide = guide_colorbar(order = 1)
  ) +
  
  ggnewscale::new_scale_fill() +
  
  # special cases legend
  geom_tile(data = subset(ratio_df_cc1690, case_type != "normal"),
            aes(fill = case_type), color = "white") +
  scale_fill_manual(
    name = "Special cases",
    values = c("only Treatment" = deep_red,
               "only Input CAS" = deep_blue,
               "not detected" = "white"),
    labels = c("only Treatment" = "Present only in CC-1690 phycosphere",
               "only Input CAS" = "Present only in Input CAS",
               "not detected" = "Not detected in either"),
    guide = guide_legend(order = 2)
  ) +
  ylab("Family") +
  xlab("")+
  main_theme_paper +
  scale_y_discrete(limits = levels(ratio_df_cc1690$Family)) +
  scale_x_discrete(labels = treatment_layer_labels_clean) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.box = "vertical",
        legend.title.position = "top")

ratio_tiles

ggsave(filename = paste0(figures_supplemental.dir, "soil_CC1690/S_soil_fungi_ratio2input_CC1690.pdf"),
       plot = ratio_tiles,
       width = half_page_width, height = 180, units = "mm", dpi = 600)

