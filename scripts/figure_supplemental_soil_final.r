######################
# Supplemental figures related to figure 3:
# soil experiment
######################
######################

######################
# ratios
######################
asv_table_long_plus_16S <- read.table( file = paste0(output_soil_16S.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")
asv_table_long_plus_16S <- asv_table_long_plus_16S %>%
  mutate(Group = paste(Algae_number, Soil_layer, seP = "_")) %>%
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
  levels = rev(names(bact_tax_family_pal)[names(bact_tax_family_pal) %in% unique(ratio_df$Family)])
)

ratio_df$Treatment_layer <- factor(ratio_df$Treatment_layer, 
                                                  levels = treatment_layer_legend_order)




ratio_tiles <- ggplot(ratio_df, aes(x = Treatment_layer, y = Family)) +
  # normal ratios
  geom_tile(data = subset(ratio_df, case_type == "normal"),
            aes(fill = Ratio_squish), color = "white") +
  # special cases
  geom_tile(data = subset(ratio_df, case_type == "only Treatment"),
            fill = deep_red, color = "white") +
  geom_tile(data = subset(ratio_df, case_type == "only Input CAS"),
            fill = deep_blue, color = "white") +
  geom_tile(data = subset(ratio_df, case_type == "not detected"),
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
  geom_tile(data = subset(ratio_df, case_type != "normal"),
            aes(fill = case_type), color = "white") +
  scale_fill_manual(
    name = "Special cases",
    values = c("only Treatment" = deep_red,
               "only Input CAS" = deep_blue,
               "not detected" = "white"
               ),
    labels = c("only Treatment" = "Present only in the phycospheres",
               "only Input CAS" = "Present only in Input CAS",
               "not detected" = "Not detected in either"),
    guide = guide_legend(order = 2)
  ) +
  ylab("Family") +
  xlab("")+
  main_theme_paper +
  scale_y_discrete(limits = levels(ratio_df$Family)) +
  scale_x_discrete(labels = treatment_layer_labels_clean) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.box = "vertical",
        legend.title.position = "top")


ggsave(filename = paste0(figures_supplemental.dir, "soil/S_soil_bacteria_ratio2input.pdf"),
       plot = ratio_tiles,
       width = twothirds_page_width, height = 180, units = "mm", dpi = 600)

# ################################
# # ratio of Comamonadaceae RA to Pseudomonadaceae RA
# ################################

# # Aggregate data at the chosen taxonomic level and normalize RA per site
# pre_ratio_df <- asv_table_long_plus_16S %>%     
#   ungroup()

# comamo_df <- pre_ratio_df %>%
#   filter(Family == "Comamonadaceae") %>% 
#   dplyr::rename("Comamonadaceae_RA" = "RA") %>%
#   dplyr::select(-Family)

# pseudo_df <- pre_ratio_df %>%
#   filter(Family == "Pseudomonadaceae")%>% 
#   dplyr::rename("Pseudomonadaceae_RA" = "RA") %>%
#   dplyr::select(-Family)

# ratio_df <- comamo_df %>%
#   left_join(pseudo_df) %>%
#   mutate(Ratio_C2P = case_when(
#     Pseudomonadaceae_RA == 0 & Comamonadaceae_RA > 0 ~ Inf,
#     Pseudomonadaceae_RA == 0 & Comamonadaceae_RA == 0 ~ NA_real_,
#     TRUE ~ Comamonadaceae_RA / Pseudomonadaceae_RA
#   ))

# # Prepare the ratio_df summary if not already done
# ratio_df_summary <- ratio_df %>%
#   group_by(Treatment_layer) %>%
#   dplyr::summarise(mean_ratio = mean(Ratio_C2P, na.rm = TRUE),
#             se = sd(Ratio_C2P, na.rm = TRUE)/sqrt(n()), .groups = "drop") %>%
#   mutate(Ratio_label = round(mean_ratio, 2))

# # Factor for Treatment_layer
# ratio_df_summary$Treatment_layer <- factor(ratio_df_summary$Treatment_layer, 
#                                                   levels = rev(treatment_layer_legend_order))

# # Squish the ratio to limit extremes
# squish_limit <- 50
# ratio_df_summary$Ratio_squish <- scales::squish(ratio_df_summary$mean_ratio, range = c(1/squish_limit, squish_limit))

# # Color palette
# cb_palette <- diverging_hcl(100, h = c(240, 0), c = 100, l = c(35, 95), power = 1)
# deep_red <- cb_palette[length(cb_palette)]

# # Tile plot
# ratio_tile_treatment <- ggplot(ratio_df_summary, aes(x = 1, y = Treatment_layer, fill = Ratio_squish)) +
#   geom_tile(color = "white") +
#   geom_text(aes(label = Ratio_label), size = 3) +
#   scale_fill_gradientn(
#     name = "Comamonadaceae / Pseudomonadaceae",
#     colors = cb_palette,
#     limits = c(1/squish_limit, squish_limit),
#     trans = "log10",
#     breaks = c(1/squish_limit, 1, squish_limit),
#     labels = c(paste0( 1/squish_limit), "1", paste0(squish_limit))
#   ) +
#   ylab("") +
#   scale_y_discrete(labels = treatment_layer_labels_clean) +
#   xlab("") +
#   main_theme_paper +
#   theme(
#     axis.text.x = element_blank(),
#     axis.ticks.x = element_blank(),
#     axis.text.y = element_text(size = 8),
#     legend.position = "top",
#     legend.direction = "horizontal",
#     legend.title.position = "top"
#   )


# ggsave(filename = paste0(figures_supplemental.dir, "soil/S_soil_Comamonadaceae2Pseudomonadaceae_treatment_tiles.pdf"),
#        plot = ratio_tile_treatment,
#        width = half_page_width, height = twothirds_page_width, units = "mm", dpi = 600)


######################
# fungi
######################

# Load necessary data (preprocessed before)

######################
asv_table_long_plus_ITS <- read.table( file = paste0(output_soil_ITS.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

asv_table_long_plus_ITS <- asv_table_long_plus_ITS %>%
  mutate(Group = paste(Algae_number, Soil_layer, seP = "_")) %>%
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
  levels = rev(names(fungi_tax_family_pal)[names(fungi_tax_family_pal) %in% unique(ratio_df$Family)])
)


ratio_df$Treatment_layer <- factor(ratio_df$Treatment_layer, 
                                   levels = treatment_layer_legend_order)



ratio_tiles <- ggplot(ratio_df, aes(x = Treatment_layer, y = Family)) +
  # normal ratios
  geom_tile(data = subset(ratio_df, case_type == "normal"),
            aes(fill = Ratio_squish), color = "white") +
  # special cases
  geom_tile(data = subset(ratio_df, case_type == "only Treatment"),
            fill = deep_red, color = "white") +
  geom_tile(data = subset(ratio_df, case_type == "only Input CAS"),
            fill = deep_blue, color = "white") + 
  geom_tile(data = subset(ratio_df, case_type == "not detected"),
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
  geom_tile(data = subset(ratio_df, case_type != "normal"),
            aes(fill = case_type), color = "white") +
  scale_fill_manual(
    name = "Special cases",
    values = c("only Treatment" = deep_red,
               "only Input CAS" = deep_blue,
               "not detected" = "white"),
    labels = c("only Treatment" = "Present only in the phycospheres",
               "only Input CAS" = "Present only in Input CAS",
               "not detected" = "Not detected in either"),
    guide = guide_legend(order = 2)
  ) +
  ylab("Family") +
  xlab("")+
  main_theme_paper +
  scale_y_discrete(limits = levels(ratio_df$Family)) +
  scale_x_discrete(labels = treatment_layer_labels_clean) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.box = "vertical",
        legend.title.position = "top")

ratio_tiles

ggsave(filename = paste0(figures_supplemental.dir, "soil/S_soil_fungi_ratio2input.pdf"),
       plot = ratio_tiles,
       width = twothirds_page_width, height = 180, units = "mm", dpi = 600)

# ################################
# # Ratio of families vs No alga control, day/night, surface
# ################################

# # Aggregate at Family level
# avg_df <- asv_table_long_plus_16S %>%               # normalize
#   group_by(Treatment_layer, Family) %>%
#   dplyr::summarise(RA = sum(RA), .groups = "drop") %>%     # sum across ASVs in each family
#   ungroup()

# families_keep <- avg_df %>%
#   filter(!is.na(Family), !Family %in% c("unknown", "Unknown", "unclassified")) %>%
#   group_by(Family) %>%
#   dplyr::summarise(max_RA = max(RA, na.rm = TRUE), .groups = "drop") %>%
#   filter(max_RA >= 0.01) %>%
#   pull(Family)

# # Get the reference abundances (No alga control, day/night, surface)
# ref_df <- avg_df %>%
#   ungroup() %>%
#   filter(Treatment_layer == "No alga control, day/night, surface") %>%
#   dplyr::select(Family, ref_RA = RA)

# # Join reference back and compute ratios
# ratio_df <- avg_df %>%
#   filter(Treatment_layer != "No alga control, day/night, surface") %>%
#   ungroup() %>%
#   group_by(Treatment_layer) %>%
#   # Ensure all Family × Treatment combinations exist
#   complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
#   left_join(ref_df, by = c("Family")) %>%
#   mutate(Ratio = RA / ref_RA,
#          case_type = case_when(
#            !is.na(RA) & is.na(ref_RA) ~ "only Treatment",
#            RA != 0 & ref_RA == 0 ~ "only Treatment",
#            is.na(RA) & !is.na(ref_RA) ~ "only No alga control, day/night, surface",
#            RA == 0 & ref_RA != 0 ~ "only No alga control, day/night, surface",
#            RA == 0 & ref_RA == 0 ~ "not detected",
#            TRUE ~ "normal"
#          )) %>%
#   filter(Family %in% families_keep & Family %in% ref_df$Family) 

# # Squish ratios to avoid extreme range
# squish_limit <- 50
# ratio_df <- ratio_df %>%
#   mutate(Ratio_squish = scales::squish(Ratio, c(1/squish_limit, squish_limit)),
#          Ratio_label = case_when(
#            case_type == "only Treatment" ~ "",
#            case_type == "only No alga control, day/night, surface" ~ "",
#            case_type == "not detected" ~ "",
#            TRUE ~ sprintf("%.1f", Ratio)
#          ))

# # Color palette (colorblind safe, diverging through white)

# cb_palette <- diverging_hcl(7, palette = "Blue-Red 3")

# deep_red <- cb_palette[length(cb_palette)]  # deep red for "only trt"
# deep_blue <- cb_palette[1]                  # deep blue for "only CAS"

# # Preserve Family order from your palette
# ratio_df$Family <- factor(
#   ratio_df$Family,
#   levels = rev(names(bact_tax_family_pal)[names(bact_tax_family_pal) %in% unique(ratio_df$Family)])
# )

# ratio_df$Treatment_layer <- factor(ratio_df$Treatment_layer, 
#                                                   levels = treatment_layer_legend_order)




# ratio_tiles <- ggplot(ratio_df, aes(x = Treatment_layer, y = Family)) +
#   # normal ratios
#   geom_tile(data = subset(ratio_df, case_type == "normal"),
#             aes(fill = Ratio_squish), color = "white") +
#   # special cases
#   geom_tile(data = subset(ratio_df, case_type == "only Treatment"),
#             fill = deep_red, color = "white") +
#   geom_tile(data = subset(ratio_df, case_type == "only No alga control, day/night, surface"),
#             fill = deep_blue, color = "white") +
#   geom_tile(data = subset(ratio_df, case_type == "not detected"),
#             fill = "white", color = "white") +
#   geom_text(aes(label = Ratio_label), size = 2) +
  
#   # continuous scale for ratios
#   scale_fill_gradientn(
#     name = "RA in treatment / RA in No alga control, day/night, surface",
#     colors = cb_palette,
#     limits = c(1/squish_limit, squish_limit),
#     trans = "log10",
#     breaks = c(1/squish_limit, 1, squish_limit),
#     labels = c(paste(1/squish_limit), "1", paste0( squish_limit)),
#     guide = guide_colorbar(order = 1)
#   ) +
  
#   ggnewscale::new_scale_fill() +
  
#   # special cases legend
#   geom_tile(data = subset(ratio_df, case_type != "normal"),
#             aes(fill = case_type), color = "white") +
#   scale_fill_manual(
#     name = "Special cases",
#     values = c("only Treatment" = deep_red,
#                "only control" = deep_blue,
#                "not detected" = "white"
#                ),
#     labels = c("only Treatment" = "Present only in the phycospheres",
#                "only control" = "Present only in No alga control, day/night, surface",
#                "not detected" = "Not detected in either"),
#     guide = guide_legend(order = 2)
#   ) +
#   ylab("Family") +
#   xlab("")+
#   main_theme_paper +
#   scale_y_discrete(limits = levels(ratio_df$Family)) +
#   scale_x_discrete(labels = treatment_layer_labels_clean) +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1),
#         legend.position = "top",
#         legend.direction = "horizontal",
#         legend.box = "vertical",
#         legend.title.position = "top")


# ggsave(filename = paste0(figures_supplemental.dir, "soil/S_soil_bacteria_ratio2daynightsurface.pdf"),
#        plot = ratio_tiles,
#        width = twothirds_page_width, height = 180, units = "mm", dpi = 600)

# ################################
# # Fungi
# # Ratio of families vs No alga control, day/night, surface
# ################################

# # Aggregate at Family level
# avg_df <- asv_table_long_plus_ITS %>%                # normalize
#   group_by(Treatment_layer, Family) %>%
#   dplyr::summarise(RA = sum(RA), .groups = "drop") %>%     # sum across ASVs in each family
#   ungroup()

# families_keep <- avg_df %>%
#   filter(!is.na(Family), !Family %in% c("unknown", "Unknown", "unclassified")) %>%
#   group_by(Family) %>%
#   dplyr::summarise(max_RA = max(RA, na.rm = TRUE), .groups = "drop") %>%
#   filter(max_RA >= 0.01) %>%
#   pull(Family)

# # Get the reference abundances (No alga control, day/night, surface)
# ref_df <- avg_df %>%
#   ungroup() %>%
#   filter(Treatment_layer == "No alga control, day/night, surface") %>%
#   dplyr::select(Family, ref_RA = RA)

# # Join reference back and compute ratios
# ratio_df <- avg_df %>%
#   filter(Treatment_layer != "No alga control, day/night, surface") %>%
#   group_by(Treatment_layer) %>%
#   # Ensure all Family × Treatment combinations exist
#   complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
#   left_join(ref_df, by = c("Family")) %>%
#   mutate(Ratio = RA / ref_RA,
#          case_type = case_when(
#            !is.na(RA) & is.na(ref_RA) ~ "only Treatment",
#            RA != 0 & ref_RA == 0 ~ "only Treatment",
#            is.na(RA) & !is.na(ref_RA) ~ "only No alga control, day/night, surface",
#            RA == 0 & ref_RA != 0 ~ "only No alga control, day/night, surface",
#            RA == 0 & ref_RA == 0 ~ "not detected",
#            TRUE ~ "normal"
#          )) %>%
#   filter(Family %in% families_keep & Family %in% ref_df$Family) 

# # Squish ratios to avoid extreme range
# squish_limit <- 50
# ratio_df <- ratio_df %>%
#   mutate(Ratio_squish = scales::squish(Ratio, c(1/squish_limit, squish_limit)),
#          Ratio_label = case_when(
#            case_type == "only Treatment" ~ "",
#            case_type == "only No alga control, day/night, surface" ~ "",
#            case_type == "not detected" ~ "",
#            TRUE ~ sprintf("%.1f", Ratio)
#          ))

# # Color palette (colorblind safe, diverging through white)

# cb_palette <- diverging_hcl(7, palette = "Blue-Red 3")

# deep_red <- cb_palette[length(cb_palette)]  # deep red for "only trt"
# deep_blue <- cb_palette[1]                  # deep blue for "only CAS"

# # Preserve Family order from your palette
# ratio_df$Family <- factor(
#   ratio_df$Family,
#   levels = rev(names(fungi_tax_family_pal)[names(fungi_tax_family_pal) %in% unique(ratio_df$Family)])
# )


# ratio_df$Treatment_layer <- factor(ratio_df$Treatment_layer, 
#                                    levels = treatment_layer_legend_order)



# ratio_tiles <- ggplot(ratio_df, aes(x = Treatment_layer, y = Family)) +
#   # normal ratios
#   geom_tile(data = subset(ratio_df, case_type == "normal"),
#             aes(fill = Ratio_squish), color = "white") +
#   # special cases
#   geom_tile(data = subset(ratio_df, case_type == "only Treatment"),
#             fill = deep_red, color = "white") +
#   geom_tile(data = subset(ratio_df, case_type == "only No alga control, day/night, surface"),
#             fill = deep_blue, color = "white") + 
#   geom_tile(data = subset(ratio_df, case_type == "not detected"),
#             fill = "white", color = "white") +
#   geom_text(aes(label = Ratio_label), size = 2) +
  
#   # continuous scale for ratios
#   scale_fill_gradientn(
#     name = "RA in treatment / RA in No alga control, day/night, surface",
#     colors = cb_palette,
#     limits = c(1/squish_limit, squish_limit),
#     trans = "log10",
#     breaks = c(1/squish_limit, 1, squish_limit),
#     labels = c(paste(1/squish_limit), "1", paste0( squish_limit)),
#     guide = guide_colorbar(order = 1)
#   ) +
  
#   ggnewscale::new_scale_fill() +
  
#   # special cases legend
#   geom_tile(data = subset(ratio_df, case_type != "normal"),
#             aes(fill = case_type), color = "white") +
#   scale_fill_manual(
#     name = "Special cases",
#     values = c("only Treatment" = deep_red,
#                "only No alga control, day/night, surface" = deep_blue,
#                "not detected" = "white"),
#     labels = c("only Treatment" = "Present only in the phycospheres",
#                "only No alga control, day/night, surface" = "Present only in No alga control, day/night, surface",
#                "not detected" = "Not detected in either"),
#     guide = guide_legend(order = 2, ncol = 1)
#   ) +
#   ylab("Family") +
#   xlab("")+
#   main_theme_paper +
#   scale_y_discrete(limits = levels(ratio_df$Family)) +
#   scale_x_discrete(labels = treatment_layer_labels_clean) +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1),
#         legend.position = "top",
#         legend.direction = "horizontal",
#         legend.box = "vertical",
#         legend.title.position = "top")

# ratio_tiles

# ggsave(filename = paste0(figures_supplemental.dir, "soil/S_soil_fungi_ratio2daynightsurface.pdf"),
#        plot = ratio_tiles,
#        width = twothirds_page_width, height = 180, units = "mm", dpi = 600)


################################
################################
################################

# heatmaps with families RA

######################
# bacteria

asv_table_long_plus <- read.table( file = paste0(output_soil_16S.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  mutate(Soil_layer =  ifelse(Treatment == "Input CAS", "bulk soil", Soil_layer), 
  Group = paste(Algae_number, Soil_layer, sep = "_")) %>%
         replace_incertae_sedis_NAs() %>%
      group_by(SampleID, Treatment, Treatment_layer, Soil_layer, Family) %>%
      dplyr::summarize(RA = sum(RA), .groups = "drop") %>%
      ungroup() %>%
      group_by(SampleID) %>%
      complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
      fill(Treatment, Treatment_layer, Soil_layer, .direction = "downup")



# --- 1. Filter families with >=1% mean RA in at least one site ---
fam_filter <- asv_table_long_plus %>%
  group_by(Treatment, Treatment_layer, Soil_layer, Family) %>%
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
  select(SampleID, Family, RA) %>%
  pivot_wider(names_from = SampleID, values_from = RA, values_fill = 0) %>%
  as.data.frame(check.names = FALSE)

rownames(lfc_mat) <- lfc_mat$Family
lfc_mat <- lfc_mat %>%
  dplyr::select(-Family) %>%
  as.matrix()


## ---- 3. Column annotations ----
# collect metadata for samples
sample_meta <- asv_table_long_plus %>%
  distinct(SampleID, Treatment, Soil_layer) %>%
  filter(SampleID %in% colnames(lfc_mat)) %>%
  arrange(match(SampleID, colnames(lfc_mat)))  # same order as columns



pal_soil <- c(
  "bulk soil"    = "#404040",
  "deep"    = "#808080",
  "surface" = "#BEBEBE"
)

col_palettes <- list(
  Soil_layer = pal_soil,
  Treatment  = pal_treatments
)
# Factor Treatment according to palette order
sample_meta$Treatment <- factor(sample_meta$Treatment, 
                                levels = names(pal_treatments))

# Optional: also order by Soil_layer within Treatment 
sample_meta$Soil_layer <- factor(sample_meta$Soil_layer, 
                                 levels = c("bulk soil", "deep", "surface"))

# Arrange sample metadata
sample_meta <- sample_meta %>%
  arrange(Treatment, Soil_layer)

# Reorder columns in the matrix
lfc_mat <- lfc_mat[, sample_meta$SampleID]

col_anno_df <- data.frame(
  Soil_layer = sample_meta$Soil_layer,
  Treatment  = sample_meta$Treatment
)
rownames(col_anno_df) <- sample_meta$SampleID

## ---- 4. Build heatmap ----
ht <- generate_heatmap_with_annotations(
  lfc_mat             = lfc_mat,
  color_type_diverging = FALSE,
  col_annotations     = col_anno_df,
  col_palettes        = col_palettes,
  heatmap_title       = "Family Relative Abundance",
  fontsize            = 10,
  width               = 8,
  height              = 16,
  show_row_names      = TRUE,
  show_col_names      = FALSE,
  separate_zero       = TRUE
)


## ---- 5. Legends ----
lgd_treatment <- Legend(
  title = "Treatment",
  at = names(pal_treatments),
  legend_gp = gpar(fill = unname(pal_treatments)),
  ncol = 1
)

lgd_soil <- Legend(
  title = "Soil layer",
  at = names(pal_soil),
  legend_gp = gpar(fill = unname(pal_soil)),
  ncol = 1
)

lgd_heat <- Legend(
  title = "Relative abundance",
  col_fun = generate_col_fun_RA(lfc_mat, separate_zero = TRUE),
  direction = "horizontal"
)

combined_lgd <- list(lgd_treatment, lgd_soil, lgd_heat)


## ---- 6. Save to PDF ----
pdf(paste0(figures_supplemental.dir, "soil/S_bacteria_heatmap_family_RA.pdf"),
    width = 10, height = 14)

draw(
  ht,
  ht_gap = unit(0.5, "inch"),
  annotation_legend_list = combined_lgd,
  annotation_legend_side = "right",
  padding = unit(c(1,1,1,1), "cm")
)

dev.off()

######################
# fungi
asv_table_long_plus <- read.table( file = paste0(output_soil_ITS.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  mutate(Soil_layer =  ifelse(Treatment == "Input CAS", "bulk soil", Soil_layer), 
    Group = paste(Algae_number, Soil_layer, sep = "_")) %>%
         replace_incertae_sedis_NAs() %>%
      group_by(SampleID, Treatment, Treatment_layer, Soil_layer, Family) %>%
      dplyr::summarize(RA = sum(RA), .groups = "drop") %>%
      ungroup() %>%
      group_by(SampleID) %>%
      complete(Family = unique(pull(., Family)), fill = list(RA = 0)) %>%
      fill(Treatment, Treatment_layer, Soil_layer, .direction = "downup")



# --- 1. Filter families with >=1% mean RA in at least one site ---
fam_filter <- asv_table_long_plus %>%
  group_by(Treatment, Treatment_layer, Soil_layer, Family) %>%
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
# collect metadata for samples
sample_meta <- asv_table_long_plus %>%
  distinct(SampleID, Treatment, Soil_layer) %>%
  filter(SampleID %in% colnames(lfc_mat)) %>%
  arrange(match(SampleID, colnames(lfc_mat)))  # same order as columns

# color palettes


pal_soil <- c(
  "bulk soil"    = "#404040",
  "deep"    = "#808080",
  "surface" = "#BEBEBE"
)

col_palettes <- list(
  Soil_layer = pal_soil,
  Treatment  = pal_treatments
)
# Factor Treatment according to palette order
sample_meta$Treatment <- factor(sample_meta$Treatment, 
                                levels = names(pal_treatments))

# Optional: also order by Soil_layer within Treatment 
sample_meta$Soil_layer <- factor(sample_meta$Soil_layer, 
                                 levels = c("bulk soil", "deep", "surface"))

# Arrange sample metadata
sample_meta <- sample_meta %>%
  arrange(Treatment, Soil_layer)

# Reorder columns in the matrix
lfc_mat <- lfc_mat[, sample_meta$SampleID]

col_anno_df <- data.frame(
  Soil_layer = sample_meta$Soil_layer,
  Treatment  = sample_meta$Treatment
)
rownames(col_anno_df) <- sample_meta$SampleID

## ---- 4. Build heatmap ----
ht <- generate_heatmap_with_annotations(
  lfc_mat             = lfc_mat,
  color_type_diverging = FALSE,
  col_annotations     = col_anno_df,
  col_palettes        = col_palettes,
  heatmap_title       = "Family Relative Abundance",
  fontsize            = 10,
  width               = 8,
  height              = 16,
  show_row_names      = TRUE,
  show_col_names      = FALSE,
  separate_zero       = TRUE
)


## ---- 5. Legends ----
lgd_treatment <- Legend(
  title = "Treatment",
  at = names(pal_treatments),
  legend_gp = gpar(fill = unname(pal_treatments)),
  ncol = 1
)

lgd_soil <- Legend(
  title = "Soil layer",
  at = names(pal_soil),
  legend_gp = gpar(fill = unname(pal_soil)),
  ncol = 1
)

lgd_heat <- Legend(
  title = "Relative abundance",
  col_fun = generate_col_fun_RA(lfc_mat, separate_zero = TRUE),
  direction = "horizontal"
)

combined_lgd <- list(lgd_treatment, lgd_soil, lgd_heat)


## ---- 6. Save to PDF ----
pdf(paste0(figures_supplemental.dir, "soil/S_fungi_heatmap_family_RA.pdf"),
    width = 10, height = 14)

draw(
  ht,
  ht_gap = unit(0.5, "inch"),
  annotation_legend_list = combined_lgd,
  annotation_legend_side = "right",
  padding = unit(c(1,1,1,1), "cm")
)

dev.off()

######################
# figure with:
# soil chlorophyll content
# BC-dissimilarities from No alga control, day/night, surface control
######################

# Load data
# have a look at common samples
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

chlorophyll_pot_plot_se <- observations_perpot %>%
  filter(Treatment != "No alga control, dark") %>%
  ggplot(., aes(x = Treatment, y = Chl_mean)) +
  geom_col(aes(fill = Treatment, 
               color = Treatment
  ),
  alpha = 0.75) +
  geom_errorbar(aes(ymin = Chl_mean - Chl_se, ymax = Chl_mean + Chl_se), 
                width=0.25, colour="black", alpha=1, size=0.25) +  
  scale_y_continuous(breaks = seq(0, 20, 2), minor_breaks = seq(0,20,1), limits = c(0, 20), expand = c(0,0)) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) + 
  scale_color_manual(values = pal_treatments, limits = force, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  guides(color = guide_legend(nrow = 6, title = "Treatment"), fill = guide_legend(nrow = 6, title = "Treatment")) +
  labs(
    x = "Treatment",
    y = "Total chlorophyll (µg/g soil)") +
  main_theme_paper +
  theme(
    # aspect.ratio = 15/1,
    panel.grid.major.y = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_blank(),
    axis.title.x = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.7, 0.9),
    panel.spacing = unit(0, "pt")
  ) +
  facet_grid2(.~Treatment, scales = "free")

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
  "No alga control, dark", "No alga control, day/night"), "No alga", "alga"),
  
  Algae_group = ifelse(Treatment %in% c("No alga control, day/night", "No alga control, dark"), "No alga control", Algae_group)) %>%

filter(!(Treatment_layer %in% c("Input CAS, bulk soil","No alga control, dark, deep", 
  "No alga control, dark, surface", "No alga control, day/night, deep")))
average_raref_matrix_main <- average_raref_matrix_main[,colnames(average_raref_matrix_main) %in% extended_sample_data$SampleID]


######################
# Create an average day/night surface soil sample for comparisons
######################
# get samples with reference soil (dark, deep soil) 
ref_soil_samples <- extended_sample_data %>%
  filter(Treatment_layer == "No alga control, day/night, surface")

# subset the average_raref_matrix to the day/night surface soil samples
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
# 1. One-sample Wilcoxon tests, compare to day/night surface soil
#    with adjustment for multiple comparisons (using the BH method)


reference_group <- distance_results %>%
  filter(Treatment_layer == "No alga control, day/night, surface")

# Initialize a list to store results
wilcox_results <- list()

# Get unique treatments excluding the reference
treatments <- unique(distance_results$Treatment_layer)
treatments <- treatments[treatments != "No alga control, day/night, surface"]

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
#    - Order:  reference ("No alga control, dark, deep") first,
#              then treatments not significantly different (ordered by mean distance),
#              then treatments that are significantly different (ordered by mean distance).
#    - Add a vertical dashed line between non-significant and significant groups.
#    - Add a horizontal line at the mean distance of the reference.
######################

# Define your reference treatment label
ref <- "No alga control, day/night, surface"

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
  scale_y_continuous(expand = c(0,0), breaks = seq(0.25,0.875,0.125), limits = c(0.25,0.875)) +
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
  Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"),
  
  Algae_group = ifelse(Treatment %in% c("No alga control, day/night", "No alga control, dark"), "No alga control", Algae_group)) %>%
  filter(!(Treatment_layer %in% c("Input CAS, bulk soil","No alga control, dark, deep", 
  "No alga control, dark, surface", "No alga control, day/night, deep")))


average_raref_matrix_main <- average_raref_matrix_main[,colnames(average_raref_matrix_main) %in% extended_sample_data$SampleID]


######################
# Create an average day/night surface soil sample for comparisons
######################
# get samples with reference soil (dark, deep soil) 
ref_soil_samples <- extended_sample_data %>%
  filter(Treatment_layer == "No alga control, day/night, surface")

# subset the average_raref_matrix to the day/night surface soil samples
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
# 1. One-sample Wilcoxon tests, compare to day/night surface soil
#    with adjustment for multiple comparisons (using the BH method)


reference_group <- distance_results %>%
  filter(Treatment_layer == "No alga control, day/night, surface")

# Initialize a list to store results
wilcox_results <- list()

# Get unique treatments excluding the reference
treatments <- unique(distance_results$Treatment_layer)
treatments <- treatments[treatments != "No alga control, day/night, surface"]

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
#    - Order:  reference ("No alga control, dark, deep") first,
#              then treatments not significantly different (ordered by mean distance),
#              then treatments that are significantly different (ordered by mean distance).
#    - Add a vertical dashed line between non-significant and significant groups.
#    - Add a horizontal line at the mean distance of the reference.
######################

# Define your reference treatment label
ref <- "No alga control, day/night, surface"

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

# assemble together
p_figure <- plot_grid(
  chlorophyll_pot_plot_se+ 
    guides(fill = guide_legend(ncol = 2, title = "Treatment"), color = guide_legend(ncol = 2, title = "Treatment")) +
    theme(legend.position = "bottom", 
          legend.title.position = "top",
          plot.margin = margin(5,0,0,0)),
  BC_boxplot_16S + theme(legend.position = "none",plot.margin = margin(5,0,0,0),
  axis.ticks.x = element_blank(),
  axis.title.x = element_blank()),
  BC_boxplot_ITS + theme(legend.position = "none",plot.margin = margin(5,5,0,0),
  axis.ticks.x = element_blank(),
  axis.title.x = element_blank()),
  rel_heights = c(1,1,1),
  rel_widths = c(1.25,1,1),
  labels = c("a", "b", "c"),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1),
  label_x = 0,
  align = "hv", axis = "tblr",
  nrow = 1
  
)


ggsave(
  filename = paste0(figures_supplemental.dir, "soil/S_chlorophyll_BCdissimilarities.pdf"),
  plot = p_figure,
  width = full_page_width, height = twothirds_page_width, units = "mm", dpi = 600
)
 

######################
# figure with single cpcoas for Chlorophyta and Streptophyta
######################

# bacteria

# Load necessary data (preprocessed before)

# rarefied matrix
average_raref_matrix <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)


# mapping
mapping4phyloseq_16S <- read.table(file = paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping4phyloseq_16S$SampleID <- as.character(mapping4phyloseq_16S$SampleID)

extended_sample_data <- mapping4phyloseq_16S %>%
  mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS", 
  "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"),
  
  Algae_group = ifelse(Treatment %in% c("No alga control, day/night", "No alga control, dark"), "No alga control", Algae_group))

extended_sample_data <- extended_sample_data %>%
  filter(Treatment != "Input CAS")

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]

# PCoA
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

#####################
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Soil_layer, Algae_group, Alga_presence,
           Treatment_layer, Soil_layer, PotID) 
sqrt_transform <- T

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
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("surface" = 21, "deep" = 23)) +
  main_theme_paper_beta +
  # scale_x_continuous(limits = c(-0.35, 0.35), breaks = seq(-0.3, 0.3, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.35, 0.35), breaks = seq(-0.3, 0.3, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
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
                      " \n P = ",format(p.val, digits = 2)))

cPCoA_plot_16S

######################
# CPCoA, chlorophytes only
######################
extended_sample_data_chl_16S <- extended_sample_data %>%
  filter(Algae_group %in% c("Chlorophyceae", "Ulvophyceae","Trebouxiophyceae", "No alga control"))

average_raref_matrix_chl_16S <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data_chl_16S$SampleID]


# PCoA 
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix_chl_16S)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix_chl_16S)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data_chl_16S)
# CPCoA
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Algae_group, Alga_presence,
           Treatment_layer, Soil_layer) 
sqrt_transform <- T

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


cpcoa_bc_frame_average_subset_chl_16S <- data.frame(capscale.gen$CCA$wa,
                                                SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data_chl_16S) 

# calculate centroids per condition and joining segments
centroids_chl_16S <- aggregate(cbind(cpcoa_bc_frame_average_subset_chl_16S$CAP1, cpcoa_bc_frame_average_subset_chl_16S$CAP2) ~ Treatment_layer, data=cpcoa_bc_frame_average_subset_chl_16S, FUN=mean)
segments_chl_16S <- merge(cpcoa_bc_frame_average_subset_chl_16S, setNames(centroids_chl_16S, c('Treatment_layer','seg_x','seg_y')), by='Treatment_layer', sort=FALSE)


cPCoA_plot_chl_16S <- ggplot(cpcoa_bc_frame_average_subset_chl_16S, aes(x = CAP1, y = CAP2, 
                                                                fill = Treatment, color = Treatment, shape = Soil_layer)) +
  # section for centroids and segments
  geom_segment(data=segments_chl_16S, mapping=aes(xend=seg_x, yend=seg_y, 
                                              color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(size = pcoa_size,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("surface" = 21, "deep" = 23)) +
  main_theme_paper_beta +
  # scale_x_continuous(limits = c(-0.4, 0.4), breaks = seq(-0.4, 0.4, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.4, 0.4), breaks = seq(-0.4, 0.4, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
  theme(aspect.ratio=1/1, 
        legend.position = "bottom", 
        legend.title.position = "top",
        legend.box = "horizontal",
        legend.text = element_text(margin = margin(b = 0, t = 0))) +        # reduces height of individual legend keys) +
  guides(color = guide_legend(nrow = 6, title = "Treatment"), 
         fill = guide_legend(nrow = 6, title = "Treatment"),
         shape = guide_legend(title = "Soil layer", nrow =2)) +
  labs(fill = "Treatment", color = "Treatment", shape = "Soil layer",
       title = paste0("Chlorophyta, \n ~ Treatment, soil layer; \n explained variance = ", format(100 * variance, digits = 3), " %; ",
                      " \n P = ",format(p.val, digits = 2)))
cPCoA_plot_chl_16S

######################
# CPCoA, streptophytes only
######################
extended_sample_data_strep_16S <- extended_sample_data %>%
  filter(Algae_group %in% c("Klebsormidiophyceae","Zygnematophyceae", "No alga control"))

average_raref_matrix_strep_16S <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data_strep_16S$SampleID]


# PCoA 
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix_strep_16S)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix_strep_16S)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data_strep_16S)
# CPCoA
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Algae_group, Alga_presence,
           Treatment_layer, Soil_layer) 
sqrt_transform <- T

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

cpcoa_bc_frame_average_subset_strep_16S <- data.frame(capscale.gen$CCA$wa,
                                                  SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data_strep_16S) 

# calculate centroids per condition and joining segments
centroids_strep_16S <- aggregate(cbind(cpcoa_bc_frame_average_subset_strep_16S$CAP1, cpcoa_bc_frame_average_subset_strep_16S$CAP2) ~ Treatment_layer, data=cpcoa_bc_frame_average_subset_strep_16S, FUN=mean)
segments_strep_16S <- merge(cpcoa_bc_frame_average_subset_strep_16S, setNames(centroids_strep_16S, c('Treatment_layer','seg_x','seg_y')), by='Treatment_layer', sort=FALSE)


cPCoA_plot_strep_16S <- ggplot(cpcoa_bc_frame_average_subset_strep_16S, aes(x = CAP1, y = CAP2, 
                                                                            fill = Treatment, color = Treatment, shape = Soil_layer)) +
  # section for centroids and segments
  geom_segment(data=segments_strep_16S, mapping=aes(xend=seg_x, yend=seg_y, 
                                                    color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(size = pcoa_size,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("surface" = 21, "deep" = 23)) +
  main_theme_paper_beta +
  # scale_x_continuous(limits = c(-0.4, 0.3), breaks = seq(-0.4, 0.3, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.4, 0.3), breaks = seq(-0.4, 0.3, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
  theme(aspect.ratio=1/1, 
        legend.position = "bottom", 
        legend.title.position = "top",
        legend.box = "horizontal",
        legend.text = element_text(margin = margin(b = 0, t = 0))) +        # reduces height of individual legend keys) +
  guides(color = guide_legend(nrow = 6, title = "Treatment"), 
         fill = guide_legend(nrow = 6, title = "Treatment"),
         shape = guide_legend(title = "Soil layer", nrow =2)) +
  labs(fill = "Treatment", color = "Treatment", shape = "Soil layer",
       title = paste0("Streptophyta, \n ~ Treatment, soil layer; \n explained variance = ", format(100 * variance, digits = 3), " %; ",
                      " \n P = ",format(p.val, digits = 2)))
cPCoA_plot_strep_16S



######################
######################
# ITS
# cPCoA and variance barplot
# with input
######################
######################

# Load necessary data (preprocessed before)

# rarefied matrix
average_raref_matrix <- read.table(paste0(output_soil_ITS.dir, "average_raref_matrix_soil_1500_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)


# mapping
mapping4phyloseq_ITS <- read.table(file = paste0(output_soil_ITS.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping4phyloseq_ITS$SampleID <- as.character(mapping4phyloseq_ITS$SampleID)

extended_sample_data <- mapping4phyloseq_ITS %>%
  mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"),
  
  Algae_group = ifelse(Treatment %in% c("No alga control, day/night", "No alga control, dark"), "No alga control", Algae_group))

extended_sample_data <- extended_sample_data %>%
  filter(Treatment != "Input CAS")

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]


######################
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

#####################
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
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("surface" = 21, "deep" = 23)) +
  main_theme_paper_beta +
  # scale_x_continuous(limits = c(-0.3, 0.3), breaks = seq(-0.3, 0.3, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.3, 0.3), breaks = seq(-0.3, 0.3, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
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
                      " \n P = ",format(p.val, digits = 2)))

cPCoA_plot_ITS

######################
# CPCoA, chlorophytes only
######################
extended_sample_data_chl_ITS <- extended_sample_data %>%
  filter(Algae_group %in% c("Chlorophyceae", "Ulvophyceae","Trebouxiophyceae", "No alga control"))

average_raref_matrix_chl_ITS <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data_chl_ITS$SampleID]


# PCoA 
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix_chl_ITS)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix_chl_ITS)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data_chl_ITS)
# CPCoA
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Algae_group, Alga_presence, Treatment_layer, Soil_layer, PotID) 
sqrt_transform <- T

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


cpcoa_bc_frame_average_subset_chl_ITS <- data.frame(capscale.gen$CCA$wa,
                                                    SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data_chl_ITS) 

# calculate centroids per condition and joining segments
centroids_chl_ITS <- aggregate(cbind(cpcoa_bc_frame_average_subset_chl_ITS$CAP1, cpcoa_bc_frame_average_subset_chl_ITS$CAP2) ~ Treatment_layer, data=cpcoa_bc_frame_average_subset_chl_ITS, FUN=mean)
segments_chl_ITS <- merge(cpcoa_bc_frame_average_subset_chl_ITS, setNames(centroids_chl_ITS, c('Treatment_layer','seg_x','seg_y')), by='Treatment_layer', sort=FALSE)


cPCoA_plot_chl_ITS <- ggplot(cpcoa_bc_frame_average_subset_chl_ITS, aes(x = CAP1, y = CAP2, 
                                                                        fill = Treatment, color = Treatment, shape = Soil_layer)) +
  # section for centroids and segments
  geom_segment(data=segments_chl_ITS, mapping=aes(xend=seg_x, yend=seg_y, 
                                                  color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(size = pcoa_size,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("surface" = 21, "deep" = 23)) +
  main_theme_paper_beta +
  # scale_x_continuous(limits = c(-0.5, 0.4), breaks = seq(-0.5, 0.4, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.5, 0.4), breaks = seq(-0.5, 0.4, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
  theme(aspect.ratio=1/1, 
        legend.position = "bottom", 
        legend.title.position = "top",
        legend.box = "horizontal",
        legend.text = element_text(margin = margin(b = 0, t = 0))) +        # reduces height of individual legend keys) +
  guides(color = guide_legend(nrow = 6, title = "Treatment"), 
         fill = guide_legend(nrow = 6, title = "Treatment"),
         shape = guide_legend(title = "Soil layer", nrow =2)) +
  labs(fill = "Treatment", color = "Treatment", shape = "Soil layer",
       title = paste0("Chlorophyta, \n ~ Treatment, soil layer; \n explained variance = ", format(100 * variance, digits = 3), " %; ",
                      " \n P = ",format(p.val, digits = 2)))
cPCoA_plot_chl_ITS

######################
# CPCoA, streptophytes only
######################
extended_sample_data_strep_ITS <- extended_sample_data %>%
  filter(Algae_group %in% c("Klebsormidiophyceae","Zygnematophyceae", "No alga control"))

average_raref_matrix_strep_ITS <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data_strep_ITS$SampleID]


# PCoA 
# Run the vegdist on the raref_matrix
bc_dmat_average <- vegdist(as.matrix(t(average_raref_matrix_strep_ITS)), method="bray")

pcoa_bc_average <- ape::pcoa(bc_dmat_average) #perform PCoA

# screenplot
samp_no <- dim(average_raref_matrix_strep_ITS)[2]
bc_variances <- pcoa_bc_average$values$Relative_eig

pcoa_bc_average_frame <- data.frame(pcoa_bc_average$vectors, SampleID = rownames(pcoa_bc_average$vectors)) %>% 
  #transforming the PCoA results into a data frame which has SampleID column that can be used for left_join later
  left_join(extended_sample_data_strep_ITS)
# CPCoA
design_subset_cpcoa <- pcoa_bc_average_frame %>%
  distinct(SampleID, Treatment, Algae_group, Alga_presence,
           Treatment_layer, Soil_layer, PotID) 
sqrt_transform <- T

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

cpcoa_bc_frame_average_subset_strep_ITS <- data.frame(capscale.gen$CCA$wa,
                                                      SampleID=rownames(capscale.gen$CCA$wa)) %>%
  left_join(extended_sample_data_strep_ITS) 

# calculate centroids per condition and joining segments
centroids_strep_ITS <- aggregate(cbind(cpcoa_bc_frame_average_subset_strep_ITS$CAP1, cpcoa_bc_frame_average_subset_strep_ITS$CAP2) ~ Treatment_layer, data=cpcoa_bc_frame_average_subset_strep_ITS, FUN=mean)
segments_strep_ITS <- merge(cpcoa_bc_frame_average_subset_strep_ITS, setNames(centroids_strep_ITS, c('Treatment_layer','seg_x','seg_y')), by='Treatment_layer', sort=FALSE)


cPCoA_plot_strep_ITS <- ggplot(cpcoa_bc_frame_average_subset_strep_ITS, aes(x = CAP1, y = CAP2, 
                                                                            fill = Treatment, color = Treatment, shape = Soil_layer)) +
  # section for centroids and segments
  geom_segment(data=segments_strep_ITS, mapping=aes(xend=seg_x, yend=seg_y, 
                                                    color = Treatment), alpha=1, linewidth=0.25) +
  geom_point(size = pcoa_size,
             alpha = 0.75, stroke = 0.75) +  
  coord_fixed(1) +
  ylab(paste0('CPCoA2 ', eigenvalues.cpcoa[2], '%')) +
  xlab(paste0('CPCoA1 ', eigenvalues.cpcoa[1], '%')) +
  scale_fill_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_color_manual(values = pal_treatments, breaks = str_wrap(legend_order), labels = legend_labels_clean) +
  scale_shape_manual(values = c("surface" = 21, "deep" = 23)) +
  main_theme_paper_beta +
  # scale_x_continuous(limits = c(-0.3, 0.4), breaks = seq(-0.3, 0.4, 0.1), expand = c(0,0), labels = function(x) round(x, 2)) +
  # scale_y_continuous(limits = c(-0.3, 0.4), breaks = seq(-0.3, 0.4, 0.1), expand = c(0,0), labels = function(y) round(y, 2)) +
  theme(aspect.ratio=1/1, 
        legend.position = "bottom", 
        legend.title.position = "top",
        legend.box = "horizontal",
        legend.text = element_text(margin = margin(b = 0, t = 0))) +        # reduces height of individual legend keys) +
  guides(color = guide_legend(nrow = 6, title = "Treatment"), 
         fill = guide_legend(nrow = 6, title = "Treatment"),
         shape = guide_legend(title = "Soil layer", nrow =2)) +
  labs(fill = "Treatment", color = "Treatment", shape = "Soil layer",
       title = paste0("Streptophyta, \n ~ Treatment, soil layer; \n explained variance = ", format(100 * variance, digits = 3), " %; ",
                      " \n P = ",format(p.val, digits = 2)))
cPCoA_plot_strep_ITS

######################
# Combine the plots
######################

panel_cpcoa_16S <- plot_grid(
 cPCoA_plot_16S + 
    theme(
      # legend.box = "horizontal",
      legend.position = "none",
      # legend.position.inside = c(0.8, 0.9),
      plot.margin = margin(0,0,0,7.5),
      aspect.ratio = 1
    ),
  cPCoA_plot_chl_16S + theme(
    legend.position = "none",
    plot.margin = margin(0,0,0,0),
    aspect.ratio = 1),
  cPCoA_plot_strep_16S + theme(
    legend.position = "none",
    plot.margin = margin(0,7.5,0,0),
    aspect.ratio = 1),
  rel_heights = c(1,1,1),
  rel_widths = c(1,1,1),
  labels = c("", "", ""),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1,1),
  label_x = 0,
  align = "hv", axis = "tblr",
  ncol = 3
)
panel_cpcoa_16S

panel_cpcoa_16S_labeled <- plot_grid(
  ggdraw() + 
    draw_label("Bacteria", fontface = "plain", size = figlabel_size, x = 0, hjust = 0) +
    theme(plot.margin = margin(0, 0, 5, 10)),  # adjust bottom margin if needed
  panel_cpcoa_16S,
  ncol = 1,
  rel_heights = c(0.1, 1),
  labels = c("a"),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1,1),
  label_x = 0,
  align = "hv", axis = "tblr"
)

panel_cpcoa_ITS <- plot_grid(
  cPCoA_plot_ITS + 
    theme(
      # legend.box = "horizontal",
      legend.position = "none",
      # legend.position.inside = c(0.8, 0.9),
      plot.margin = margin(0,0,0,7.5),
      aspect.ratio = 1
    ),
  cPCoA_plot_chl_ITS + theme(
    legend.position = "none",
    plot.margin = margin(0,0,0,0),
    aspect.ratio = 1),
  cPCoA_plot_strep_ITS + theme(
    legend.position = "none",
    plot.margin = margin(0,7.5,0,0),
    aspect.ratio = 1),
  rel_heights = c(1,1,1),
  rel_widths = c(1,1,1),
  labels = c("", "", ""),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1,1),
  label_x = 0,
  align = "hv", axis = "tblr",
  ncol = 3
)
panel_cpcoa_ITS

panel_cpcoa_ITS_labeled <- plot_grid(
  ggdraw() + 
    draw_label("Fungi", fontface = "plain", size = figlabel_size, x = 0, hjust = 0) +
    theme(plot.margin = margin(0, 0, 5, 10)),  # adjust bottom margin if needed
  panel_cpcoa_ITS,
  ncol = 1,
  rel_heights = c(0.1, 1),
  labels = c("b"),
  label_size = figlabel_size,
  label_fontface = "bold",
  label_y = c(1, 1,1),
  label_x = 0,
  align = "hv", axis = "tblr"
)

cPCoA_plot_16S_leg <- cPCoA_plot_16S + 
  guides(color = guide_legend(nrow = 3, title = "Treatment"), 
         fill = guide_legend(nrow = 3, title = "Treatment"),
         shape = guide_legend(title = "Soil layer", nrow =2)) +
  theme(plot.margin = margin(0,0,0,0),
                                             legend.position = "top")
legend_pcoa  <- ggpubr::get_legend(
  cPCoA_plot_16S_leg
)

p <- plot_grid(
  legend_pcoa,
  panel_cpcoa_16S_labeled,
  panel_cpcoa_ITS_labeled,
  nrow = 3,
  rel_heights = c(0.25,1,1),
  align = "hv", axis = "tblr"
               )

ggsave(filename = paste0(figures_supplemental.dir, "soil/S_singlecpcoas.pdf"),plot = p,
       width = full_page_width, height = full_page_width, units = "mm", dpi = 600)


######################
# Soil Wilcoxon enrichment analysis

######################

######################
# comparison with flask (reference: No alga control, dark, deep)

# v2 flask
# flask_enriched <-  read.csv(paste0(output_flask_16S_v2.dir, "wilcoxon_ref_noalgacontrol_filtering005sample1_significant_ASVs_enrichment_extended.tsv"), sep='\t')  

flask_enriched <-  read.csv(paste0(output_flask_16S.dir, "wilcoxon_ref_noalgacontrol_filtering005sample1_significant_ASVs_enrichment_extended.tsv"), sep='\t')  

soil_enriched <-  read.csv(paste0(output_soil_16S.dir, "wilcoxon_ref_Dd_filtering005sample1_significant_ASVs_enrichment_new.tsv"), sep='\t')  

flask_enriched <- flask_enriched %>%
dplyr::select(Enriched_compartment_description, ASV) %>%
dplyr::rename("ID" = "ASV") %>%
filter(Enriched_compartment_description %in% legend_order | Enriched_compartment_description == "enriched in no alga control in comparison with phycosphere samples")

phycosphere_compartments <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                                   c("Input CAS, bulk soil",
                                                                     "No alga control, dark, deep",
                                                                     "No alga control, day/night, deep",
                                                                     "No alga control, dark, surface",
                                                                     "No alga control, day/night, surface"))]

soil_enriched <- soil_enriched %>%
dplyr::select(Enriched_compartment_description, ASV) %>%
dplyr::rename("ID" = "ASV") %>% 
filter(Enriched_compartment_description %in% phycosphere_compartments | Enriched_compartment_description == "enriched in No alga control, dark, deep in comparison with phycosphere samples") %>%
mutate(Enriched_compartment_description = gsub(", surface", "", Enriched_compartment_description),
Enriched_compartment_description = ifelse(Enriched_compartment_description == "enriched in No alga control, dark, deep in comparison with phycosphere samples",
"enriched in no alga control in comparison with phycosphere samples", Enriched_compartment_description)
)

shared_asvs_per_compartment <- flask_enriched %>%
  inner_join(soil_enriched, 
             by = c("Enriched_compartment_description", "ID")) %>%
  arrange(Enriched_compartment_description)


write.table(shared_asvs_per_compartment,
            paste0(output_soil_16S.dir, "shared_enriched_asvs_soilrefDd_flask.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)


shared_counts <- shared_asvs_per_compartment %>%
  group_by(Enriched_compartment_description) %>%
  dplyr::summarise(shared_n = n())

shared_counts

unique_to_soil <- anti_join(soil_enriched, flask_enriched, 
                            by = c("Enriched_compartment_description", "ID"))

unique_to_flask <- anti_join(flask_enriched, soil_enriched, 
                             by = c("Enriched_compartment_description", "ID"))

enriched_combined <- bind_rows(
  flask_enriched %>% mutate(Source = "Flask"),
  soil_enriched %>% mutate(Source = "Soil")
)

# Get all compartments (and sources) where each ASV is enriched
asv_enrichment_summary <- enriched_combined %>%
  group_by(ID) %>%
  dplyr:: summarise(
    Compartments = paste(unique(Enriched_compartment_description), collapse = "; "),
    Sources = paste(unique(Source), collapse = "; "),
    .groups = "drop"
  )

asv_enrichment_summary

######################
# enrichment lineplot for soil


mapping <- read.csv(paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep='\t')  
asv_table_long_plus <- read.csv(paste0(output_soil_16S.dir, "asv_table_long_plus_filtered.tsv"), sep='\t')   %>%
  filter(SampleID %in% mapping$SampleID) %>%
  mutate(Treatment_color = Treatment) %>%
  filter(Treatment != "Input CAS")

soil_enriched <-  read.csv(paste0(output_soil_16S.dir, "wilcoxon_ref_Dd_filtering005sample1_significant_ASVs_enrichment_new.tsv"), sep='\t')  

soil_asv_enrichment_summary <- soil_enriched %>%
dplyr::rename("ID" = "ASV") %>%
  group_by(ID) %>%
  dplyr:: summarise(
    Compartments = paste(unique(Enriched_compartment_description), collapse = "; "),
    .groups = "drop"
  )


# add a column to the enriched data frame with the status (enriched)
soil_enriched <- soil_enriched %>%
  mutate(ASV_status = "enriched") %>%
  dplyr::rename("ID" = "ASV") 

# a data frame with inidividual Treatment_layers enriched ASVs
asv_table_long_plus_ind <- asv_table_long_plus %>%
  left_join(dplyr::rename(soil_enriched, "Treatment_layer" = "Enriched_compartment_description"), relationship = "many-to-many") %>%
  mutate(ASV_status = ifelse(is.na(ASV_status), "not enriched", "Treatment enriched"),
         Enrichment_color = Treatment_color) %>%
  group_by(Treatment, Treatment_color, Treatment_layer,Enrichment_color, ASV_status, SampleID, Depth) %>%
  dplyr::summarize(
    Counts = sum(Counts), .groups = "drop")  %>%
  mutate(RA = Counts/Depth) %>%
  filter(ASV_status != "not enriched")

# a data frame with flask-enriched ASVs
control_enriched_ASVs <- soil_enriched %>% 
  filter(Enriched_compartment_description == "enriched in No alga control, dark, deep in comparison with phycosphere samples") 

phycosphere_enriched_ASVs <- soil_enriched %>% 
  filter(Enriched_compartment_description == "enriched in phycosphere samples in comparison with No alga control, dark, deep")

streptophyta_enriched_ASVs <- soil_enriched %>% 
  filter(Enriched_compartment_description == "enriched in Streptophyta in comparison with No alga control, dark, deep")

chlorophyta_enriched_ASVs <- soil_enriched %>% 
  filter(Enriched_compartment_description == "enriched in Chlorophyta in comparison with No alga control, dark, deep")

asv_table_long_plus_phyco<- asv_table_long_plus %>%
  mutate(ASV_status = case_when(ID %in% control_enriched_ASVs$ID ~ "No alga control enriched",
                                ID %in% phycosphere_enriched_ASVs$ID ~ "Phycospheres enriched",
                                ID %in% streptophyta_enriched_ASVs$ID ~ "Streptophyta phycospheres enriched",
                                ID %in% chlorophyta_enriched_ASVs$ID ~ "Chlorophyta phycospheres enriched",
                                TRUE ~ "not enriched"),
         Enrichment_color = ASV_status) %>%
  group_by(Treatment, Treatment_color, Treatment_layer, Enrichment_color, ASV_status, SampleID, Depth) %>%
  dplyr::summarize(
    Counts = sum(Counts), .groups = "drop")  %>%
  mutate(RA = Counts/Depth) %>%
  filter(ASV_status != "not enriched")



# join the 2 data frames
asv_table_long_plus_plot <- rbind(asv_table_long_plus_phyco, asv_table_long_plus_ind)

asv_table_long_plus_plot$Treatment_layer <- factor(asv_table_long_plus_plot$Treatment_layer, 
                                                   levels = treatment_layer_legend_order[treatment_layer_legend_order %in% unique(asv_table_long_plus_plot$Treatment_layer)])
asv_table_long_plus_plot$Treatment <- factor(asv_table_long_plus_plot$Treatment, 
                                                   levels = legend_order[legend_order %in% unique(asv_table_long_plus_plot$Treatment)])

enriched_color_palette <- c(pal_treatments, newpal(c("#522C00",
                                                                      "#928261",
                                                                      "#EC9FA7",
                                                                      "#913857"
                                                                      
), c("No alga control enriched", "Phycospheres enriched",
     "Chlorophyta phycospheres enriched",
     "Streptophyta phycospheres enriched")))

asv_table_long_plus_plot$Enrichment_color <- factor(asv_table_long_plus_plot$Enrichment_color,
                                                          levels = c("No alga control enriched", "Phycospheres enriched",
                                                                     "Chlorophyta phycospheres enriched",
                                                                     "Streptophyta phycospheres enriched", names(pal_treatments)))
asv_table_long_plus_plot$ASV_status <- factor(asv_table_long_plus_plot$ASV_status,
                                                    levels = c("No alga control enriched", "Phycospheres enriched", 
                                                               "Chlorophyta phycospheres enriched",
                                                               "Streptophyta phycospheres enriched", "Treatment enriched"))


legend_order_enriched <- c("No alga control enriched", "Phycospheres enriched",
                                 "Chlorophyta phycospheres enriched",
                                 "Streptophyta phycospheres enriched", treatment_layer_legend_order)
legend_labels_clean_enriched <- c("No alga control enriched", "Phycospheres enriched",
                                  "Chlorophyta phycospheres enriched",
                                  "Streptophyta phycospheres enriched", treatment_layer_labels_clean)


asv_table_long_plus_plot$Treatment_pretty <- factor(
  asv_table_long_plus_plot$Treatment_layer,
  levels = c(treatment_layer_legend_order[treatment_layer_legend_order %in% unique(asv_table_long_plus_plot$Treatment_layer)]),
  labels = c(
    "No alga control, dark, deep", "No alga control, day/night, deep",
    "No alga control, dark, surface", "No alga control, day/night, surface",
    "1", "2", "3", "4", "5", "6", "7", "8", "9"
  )
)



# the enrichment plot as a line plot
enrichment_summary <- asv_table_long_plus_plot %>%
  group_by(Treatment_pretty, Treatment_layer, Treatment, ASV_status, Enrichment_color) %>%
  dplyr::summarise(
    mean_RA = mean(RA),
    sd_RA = sd(RA),
    n = n(),
    se_RA = sd(RA)/sqrt(n),
    .groups = "drop"
  )

soil_enrichment_barplot <- ggplot(enrichment_summary, 
                                  aes(x = ASV_status, 
                                      y = mean_RA, 
                                      color = Enrichment_color,
                                      fill = Enrichment_color)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.8, linewidth = barplot_linewidth) +
  geom_errorbar(aes(ymin = mean_RA - se_RA, ymax = mean_RA + se_RA),
                width = 0.25, position = position_dodge(width = 0.8), size=0.25) +
  guides(fill = guide_legend(nrow = 2, title = "Enrichment compartment"), 
         color = guide_legend(nrow = 2, title = "Enrichment compartment")) +
  labs(y = "Mean aggregated relative abundance",
       x = "Enrichment category") +
  main_theme_paper +
  theme(
    legend.title.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position  = "bottom",
    plot.margin = margin(0,10,0,40)
    
  ) +
  scale_fill_manual(values = enriched_color_palette,
                    breaks = str_wrap(legend_order_enriched), labels = legend_labels_clean_enriched) +
  scale_color_manual(values = enriched_color_palette,
                     breaks = str_wrap(legend_order_enriched), labels = legend_labels_clean_enriched) +
  facet_wrap2(.~Treatment_pretty,
              scales = "free_x",
              # space = "free_x",
              nrow = 1) 


ggsave(
  filename = paste0(figures_supplemental.dir, "soil/S_soil_enrichment_barplot.pdf"),
  plot = soil_enrichment_barplot,
  width = full_page_width, height = twothirds_page_width, units = "mm", dpi = 600
)
# # Take your ASV-level table with RA + enrichment status
# summary_table <- asv_table_long_plus_plot %>%
#   group_by(Treatment, Treatment_layer, ASV_status, SampleID) %>%
#   dplyr::summarise(RA_sum = sum(RA), .groups = "drop") %>%
#   group_by(Treatment,Treatment_layer, ASV_status) %>%
#   dplyr::summarise(mean_RA = mean(RA_sum), .groups = "drop") %>%
#   tidyr::pivot_wider(
#     names_from = ASV_status,
#     values_from = mean_RA,
#     values_fill = 0
#   ) 


# # save 
# write.table(summary_table,
#             paste0(output_soil_16S.dir, "enrichment_summary_per_compartment_refDd.tsv"),
#             sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)



asv_overlap_counts <- soil_enriched %>%
  group_by(ID) %>%
  dplyr::summarise(
    n_enriched_groups = n_distinct(Enriched_compartment_description),
    groups = paste(unique(Enriched_compartment_description), collapse = "; ")
  ) %>%
  arrange(-(n_enriched_groups))


######################
# Heatmap
# RA of an ASV for each Sample 
# annotation columns: Sample (Treatment, soil layer)
# annotation rows: Which compartment the ASV was enriched in?

######################

# --- 1. Load and prep ASV table ---
asv_table_long_plus <- read.table(
  file = paste0(output_soil_16S.dir, "asv_table_long_plus_filtered.tsv"),
  sep = "\t", quote = "", header = TRUE, check.names = FALSE, fill = TRUE, comment.char = "?"
) %>%
  filter(Treatment != "Input CAS") %>%
  group_by(SampleID, Treatment, Treatment_layer, Soil_layer, ID) %>%
  dplyr::summarise(RA = sum(RA), .groups = "drop") %>%
  ungroup() %>%
  group_by(SampleID) %>%
  complete(ID = unique(pull(., ID)), fill = list(RA = 0)) %>%
  fill(Treatment, Treatment_layer, Soil_layer, .direction = "downup")

soil_enriched <-  read.csv(paste0(output_soil_16S.dir, "wilcoxon_ref_Dd_filtering005sample1_significant_ASVs_enrichment_new.tsv"), sep='\t')  

soil_enriched <- soil_enriched %>%
  mutate(ASV_status = "enriched") %>%
  dplyr::rename("ID" = "ASV")  %>%
filter(!(Enriched_compartment_description %in% c("enriched in No alga control, dark, deep in comparison with output samples" ,
"enriched in output samples in comparison with No alga control, dark, deep",
"enriched in surface samples in comparison with No alga control, dark, deep")))

# --- 2. Keep only ASVs enriched somewhere ---
asv_to_keep <- unique(soil_enriched$ID)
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

# --- 4. Build sample annotations (Treatment, Soil_layer) ---
sample_meta <- asv_filtered %>%
  distinct(SampleID, Treatment,Treatment_layer, Soil_layer) %>%
  filter(SampleID %in% colnames(asv_mat)) %>%
  arrange(match(SampleID, colnames(asv_mat)))

# Ensure factor order for Treatment_layer
sample_meta$Treatment_layer <- factor(
  sample_meta$Treatment_layer,
  levels = treatment_layer_legend_order[treatment_layer_legend_order %in% unique(sample_meta$Treatment_layer)]  # or set manually for a specific order
)

# Order samples by Treatment_layer (and within, by Treatment or Soil_layer if needed)
sample_meta <- sample_meta %>%
  arrange(Treatment_layer, Treatment, Soil_layer)

# Reorder columns in the abundance matrix
asv_mat <- asv_mat[, sample_meta$SampleID]

pal_soil <- c(
  "deep"    = "#808080",
  "surface" = "#BEBEBE"
)

col_palettes <- list(
  Soil_layer = pal_soil,
  Treatment = pal_treatments
)
# Reorder column annotations
col_anno_df <- data.frame(
  Soil_layer = sample_meta$Soil_layer,
  Treatment  = sample_meta$Treatment
)
rownames(col_anno_df) <- sample_meta$SampleID




# --- 5. Build binary enrichment matrix ---
enrich_categories <- unique(soil_enriched$Enriched_compartment_description)
enrichment_matrix <- expand.grid(
  ID = unique(soil_enriched$ID),
  Enriched_compartment_description = enrich_categories
) %>%
  left_join(
    soil_enriched %>% mutate(Enriched = TRUE) %>%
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

enrich_colors <- c(setNames(
  c("#8F4C00", "#522C00", "#8F4C00"),
  c("No alga control, day/night, deep", "No alga control, dark, surface", "No alga control, day/night, surface")
),
setNames(pal_treatments[!(names(pal_treatments) %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"))],
paste0(names(pal_treatments)[!(names(pal_treatments) %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"))], ", surface")
),
setNames(c("#522C00", "#928261", "#EC9FA7", "#913857"),
c("enriched in No alga control, dark, deep in comparison with phycosphere samples", 
"enriched in phycosphere samples in comparison with No alga control, dark, deep",
      "enriched in Chlorophyta in comparison with No alga control, dark, deep", 
      "enriched in Streptophyta in comparison with No alga control, dark, deep" )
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
  file = paste0(base.dir, "output/soil/16S/16S_taxonomy.tsv"),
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

lgd_treatment <- Legend(
  title = "Treatment",
  at = names(pal_treatments)[names(pal_treatments) != "Input CAS"],
  labels = names(pal_treatments)[names(pal_treatments) != "Input CAS"],
  legend_gp = gpar(fill = unname(pal_treatments[names(pal_treatments) != "Input CAS"])),
  ncol = 1,
  labels_gp = gpar(fontsize = 7)
)

lgd_soil <- Legend(
  title = "Soil layer",
  at = names(pal_soil),
  legend_gp = gpar(fill = unname(pal_soil)),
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
combined_lgd <- list(lgd_soil, lgd_treatment, lgd_enrichment, lgd_bact_family)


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
pdf(paste0(figures_supplemental.dir, "soil/S_ASV_RA_heatmap_with_enrichment_dots.pdf"),
    width = 21, height = 14)

draw(
  ht,
  ht_gap = unit(0.5, "inch"),
  annotation_legend_list = combined_lgd,
  annotation_legend_side = "right",
  padding = unit(c(1,1,1,1), "cm")
)

dev.off()

