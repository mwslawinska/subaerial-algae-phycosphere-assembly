######################
# Assess the communities at the beginning of the experiment
# Prepare a list of ASVs to exclude from the soil experiment
# Which bacteria are present in the initial algal cultures? 

######################
# load data
asv_table_long_plus_16S <- read.table(paste0(output_ASC_16S.dir, "pre_asv_table_long_plus.tsv"), header = T, sep = "\t", 
                                      check.names = F, quote = '', comment.char = "")

algae_metadata <- read.table(paste0(metadata.dir, "ASC_algae_metadata.csv"), header = T, sep = ",", 
                             check.names = F, quote = '', comment.char = "") 


######################
# then, check the 16S for algae
# subset to only the individual cultures
asv_table_long_plus_16S_d0 <- asv_table_long_plus_16S %>%
  filter(Algae_ID %in% algae_metadata$Algae_ID & Timepoint == "day 0") %>%
  ungroup() %>%
  group_by(ID) %>%
  dplyr::mutate(ASV_ID = paste0("ASV_", cur_group_id())) %>%
  ungroup()

asv_table_long_plus_16S_d0 <- asv_table_long_plus_16S_d0 %>% 
  mutate(ASV_ID = ifelse(RA < 0.01, "low abundant ASV, RA < 1 %", ASV_ID)) 

col_tax <- generate_palette_hcl(asv_table_long_plus_16S_d0,
tax_level = "ASV_ID",
shuffle = F,
cmax = 10,
palette_list = c("RedOr","Emrld", "Red-Blue", "YlOrRd", "Purp", "Peach", 
  "Blues", "RdPu", "Greens"))

asv_table_long_plus_16S_d0$Treatment <- factor(asv_table_long_plus_16S_d0$Treatment, levels = legend_order,
labels = legend_labels_facet_labels)

barplot <- asv_table_long_plus_16S_d0 %>%
  ggplot(aes(x = SampleID, y = RA, fill = ASV_ID)) +
  geom_col(color = "black", width = 0.8, linewidth = barplot_linewidth) +  
  scale_x_discrete(expand = c(0, 0), guide = guide_axis(angle = 90)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.1)) +
  scale_fill_manual(values = col_tax, limits = force, na.value = "black") +
  labs(y = "Relative abundance", x = element_blank()) +
  main_theme_paper +
  theme(
    # axis.text.x = element_text(angle = 45),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 7, angle = 90),
    legend.justification = "top",
    # legend.key.size = unit(0.5, 'cm'),
    legend.position = "bottom",
    legend.title.position = "top"
  ) + 
  guides(
    fill = guide_legend(nrow = 15, title = "ASV")
  ) +
  facet_grid2(.~Treatment, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 


ggsave(paste0(figures_supplemental.dir, "S_initialASVs_soil.pdf"), barplot, 
width = full_page_width, height = full_page_width, units = "mm")




######################
# compare these ASVs with CAS ASVs
asv_table_long_plus_CAS <- read.table(paste0(output_soil_16S.dir, "pre_asv_table_long_plus.tsv"), header = T, sep = "\t", 
                                      check.names = F, quote = '', comment.char = "")

# select only CAS asvs
asv_table_long_plus_CAS <- asv_table_long_plus_CAS %>%
  filter(Treatment == "Input CAS")

# check which ASVs in the algal cultures are not present in soil
asv_table_long_plus_16S_d0_CAS <- asv_table_long_plus_16S_d0 %>%
  mutate(ASV_type = case_when(
    ID %in% unique(asv_table_long_plus_CAS$ID) ~ "Initial alga culture ASV present also in CAS",
    !(ID %in% unique(asv_table_long_plus_CAS$ID)) ~ "Initial alga culture specific ASV",
    TRUE ~ NA
  ))

barplot <- asv_table_long_plus_16S_d0_CAS %>%
  ggplot(aes(x = SampleID, y = RA, fill = ASV_type)) +
  geom_col(color = "black", width = 0.8, linewidth = barplot_linewidth) +  
  scale_x_discrete(expand = c(0, 0), guide = guide_axis(angle = 90)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.1)) +
  scale_fill_manual(values = qualitative_hcl(n = 2, palette = "Dynamic"), na.value = "black") +
  labs(y = "Relative abundance", x = element_blank()) +
  main_theme_paper +
  theme(
    # axis.text.x = element_text(angle = 45),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 7, angle = 90),
    legend.justification = "top",
    legend.position = "top",
    legend.title.position = "top",
    aspect.ratio = 0.8*length(unique(asv_table_long_plus_16S_d0_CAS$SampleID))
  ) + 
  guides(
    fill = guide_legend(nrow = 1, title = "ASV type")
  ) +
  facet_grid2(.~Treatment, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_CAScomparison_soil.pdf"), barplot, , 
width = full_page_width, height = full_page_width, units = "mm")
 

######################
# save the table with initial alga culture specific ASVs - these ones will be excluded for the analysis
asv_table_long_plus_16S_d0_CAS$Treatment <- factor(asv_table_long_plus_16S_d0_CAS$Treatment, 
labels = legend_order,
levels = legend_labels_facet_labels)

asv_table_long_plus_16S_d0_CAS_B2save <- asv_table_long_plus_16S_d0_CAS %>%
  dplyr::select("ID", "Algae_ID", "Algae_group", 
                "Treatment", "ASV_type") %>%
  unique() %>%
  mutate(Exclude = ifelse(ASV_type == "Initial alga culture ASV present also in CAS",
  "yes", "no"))

write.table(asv_table_long_plus_16S_d0_CAS_B2save, 
paste0(output_soil_16S.dir, "initial_algal_cultures_ASVs_2exclude_from_soil_exp.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)


######################
# later timepoints
# How abundant are ASVs specific to algal cultures at later timepoints?
asv_table_long_plus_16S_d0_CAS_Bf <- read.table(paste0(output_soil_16S.dir, "pre_asv_table_long_plus.tsv"), header = T, sep = "\t", 
                                      check.names = F, quote = '', comment.char = "") %>%
    left_join(asv_table_long_plus_16S_d0_CAS_B2save) %>%
    mutate(ASV_type = ifelse(is.na(ASV_type),
    "CAS-derived ASV", ASV_type))

summary_asv_table_long_plus_16S_d0_CAS_Bf <- asv_table_long_plus_16S_d0_CAS_Bf %>%
group_by(Treatment, Soil_layer, Timepoint, SampleID, ASV_type) %>%
dplyr::summarize(Aggregated_RA = sum(RA))

# check by group and Treatment
temp <- summary_asv_table_long_plus_16S_d0_CAS_Bf %>%
group_by(Treatment, Soil_layer, Timepoint, ASV_type) %>%
dplyr::summarize(Aggregated_RA = mean(Aggregated_RA))



temp2 <- temp %>%
filter(Treatment %in% c("Input CAS",
    "No alga control, dark",
    "No alga control, day/night",
    "C. reinhardtii (CC-1690)"
    )) %>%
    # check if for some, there are some other ASVs than CAS-derived 
    mutate(Aggregated_RA = round(Aggregated_RA, 6)) %>%
    filter(Aggregated_RA != 1) 

dim(temp)
# > dim(temp)
# [1] 49 5


# We can focus on algae only
asv_table_long_plus_16S_d0_CAS_Bf <- asv_table_long_plus_16S_d0_CAS_Bf %>%  
    # only for algae
    filter(!(Treatment %in% c("Input CAS",
    "No alga control, dark",
    "No alga control, day/night",
    "C. reinhardtii (CC-1690)"
)))

temp <- temp %>%  
    # only for algae
    filter(!(Treatment %in% c("Input CAS",
    "No alga control, dark",
    "No alga control, day/night",
    "C. reinhardtii (CC-1690)"
)))

# save
write.table(summary_asv_table_long_plus_16S_d0_CAS_Bf, 
paste0(output_soil_16S.dir, "initial_algal_cultures_ASVs_latertimepoints_soil_exp.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

write.table(temp, 
paste0(output_soil_16S.dir, "initial_algal_cultures_ASVs_latertimepoints_average_soil_exp.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
rm(temp)


asv_table_long_plus_16S_d0_CAS_Bf$ASV_type <- factor(asv_table_long_plus_16S_d0_CAS_Bf$ASV_type,
levels = c("CAS-derived ASV", "Initial alga culture ASV present also in CAS", "Initial alga culture specific ASV" ))

asv_table_long_plus_16S_d0_CAS_Bf$Treatment <- factor(asv_table_long_plus_16S_d0_CAS_Bf$Treatment,
levels = legend_order,
labels = legend_labels_facet_labels)

# only for algae
barplot <- asv_table_long_plus_16S_d0_CAS_Bf %>%
  ggplot(aes(x = SampleID, y = RA, fill = ASV_type)) +
  geom_col(color = "black", width = 0.8, linewidth = 0.1) +  
  scale_x_discrete(expand = c(0, 0), guide = guide_axis(angle = 90)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.1)) +
  scale_fill_manual(values = qualitative_hcl(n = 3, palette = "Dynamic"), na.value = "black") +
  labs(y = "Relative abundance", x = element_blank()) +
  main_theme_paper +
  theme(
    # axis.text.x = element_text(angle = 45),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 7, angle = 90),
    legend.justification = "top",
    legend.position = "top",
    legend.title.position = "top",
    aspect.ratio = 0.8*length(unique(asv_table_long_plus_16S_d0_CAS$SampleID))
  ) + 
  guides(
    fill = guide_legend(nrow = 1, title = "ASV type")
  ) +
  facet_grid2(.~Treatment, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_latertimepoints_soil.pdf"), barplot, , 
width = full_page_width, height = full_page_width, units = "mm")


# an average per Treatment
asv_table_long_plus_16S_d0_CAS_Bf$Treatment <- factor(asv_table_long_plus_16S_d0_CAS_Bf$Treatment,
labels = legend_order,
levels = legend_labels_facet_labels)

barplot <- asv_table_long_plus_16S_d0_CAS_Bf %>%
group_by(Treatment, ASV_type) %>%
dplyr::summarize(Aggregated_RA = sum(RA)) %>%
group_by(Treatment) %>%
dplyr::mutate(Aggregated_RA = Aggregated_RA/sum(Aggregated_RA)) %>%
  ggplot(., aes(x = Treatment, y = Aggregated_RA, fill = ASV_type)) +
  geom_col(color = "black", width = 0.8, linewidth = barplot_linewidth) +  
  scale_x_discrete(expand = c(0, 0),
  labels = legend_labels_clean) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.1)) +
  scale_fill_manual(values = qualitative_hcl(n = 3, palette = "Dynamic"), na.value = "black") +
  labs(y = "Aggregated relative abundance", x = element_blank()) +
  main_theme_paper +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.justification = "top",
    legend.position = "top",
    legend.title.position = "top",
    aspect.ratio = 2
  ) +
  guides(fill = guide_legend(title = "ASV type"))

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_latertimepoints_average_soil.pdf"), barplot, , 
width = full_page_width, height = full_page_width, units = "mm")
  