#####################
# Check which ASVs from the algal cultures sequenced in 2024 are found in the initial algal cultures
# used ot incoculate the flask experiment
# Special focus: Zygnematophyceae algae (no reads in the initial flask sequencing)
#####################

######################
# algae-specific ASVs
# load data - initial alagal cultures before flask experiment
asvs_algae_specific_df_f <- read.table(paste0(output_flask_16S.dir, "asvs_algae_specific.tsv"), header = T, sep = "\t", 
                                     check.names = F, quote = "", comment.char = "") %>%
    mutate(Batch = "Initial flask")
asvs_algae_specific_df_s <- read.table(paste0(output_soil_16S.dir, "initial_algal_cultures_ASVs_2exclude_from_soil_exp.tsv"), header = T, sep = "\t", 
                                     check.names = F, quote = "", comment.char = "") %>%
    mutate(Batch = "Initial soil")

# check which ASVs are found in both datasets a nd are specific to algal cultures
temp1 <- asvs_algae_specific_df_f %>%
filter(ASV_type == "Initial alga culture specific ASV") %>%
dplyr::select(ID) %>%
unique() 

temp2 <- asvs_algae_specific_df_s %>%
filter(ASV_type == "Initial alga culture specific ASV") %>%
dplyr::select(ID) %>%
unique() 

nrow(temp1) # 393
nrow(temp2) # 1920
length(intersect(temp1$ID, temp2$ID)) # 58

######################
# combine the 2 dataframes
asvs_algae_specific_df_s <- asvs_algae_specific_df_s %>%
dplyr::rename("Batch_soil" = "Batch",
"Exclude_soil" = "Exclude",
"ASV_type_soil" = "ASV_type") %>%
dplyr::select(-c("Algae_ID", "Algae_group"))

asvs_algae_specific_df_f <- asvs_algae_specific_df_f %>%
dplyr::rename("Batch_flask" = "Batch",
"Exclude_flask" = "Exclude",
"ASV_type_flask" = "ASV_type")

asvs_algae_specific_df <- asvs_algae_specific_df_s %>%
  # join by both ID and Treatment, preserving per-alga distinctions
  left_join(asvs_algae_specific_df_f, by = c("ID", "Treatment")) %>%
  # add flask entries that don't exist for the same (ID,Treatment) combo in soil
  rbind(
    asvs_algae_specific_df_f %>%
      anti_join(asvs_algae_specific_df_s, by = c("ID", "Treatment")) %>%
      mutate(
        Batch_soil = NA,
        Exclude_soil = NA,
        ASV_type_soil = NA
      )
  )

# combinations
asvs_algae_specific_df %>%
dplyr::select(ASV_type_soil, ASV_type_flask) %>%
unique()

asvs_algae_specific_df <- asvs_algae_specific_df %>%
mutate(ASV_type = case_when(
    ASV_type_flask == ASV_type_soil  ~ "Initial alga culture specific ASV (both batches)",
    is.na(ASV_type_flask) & !is.na(ASV_type_soil) ~ paste0(ASV_type_soil, " (soil batch)"),
    !is.na(ASV_type_flask) & is.na(ASV_type_soil) ~ paste0(ASV_type_flask, " (flask batch)"),
    ASV_type_soil == "Initial alga culture ASV present also in CAS" & ASV_type_flask == "Initial alga culture specific ASV" ~ "Initial alga culture ASV (both batches) present also in CAS",
    ASV_type_soil == "Initial alga culture specific ASV" & ASV_type_flask == "Initial alga culture ASV also present in no alga control"  ~ "Initial alga culture ASV (both batches) also present in no alga control",
    ASV_type_soil == "Initial alga culture ASV present also in CAS" & ASV_type_flask == "Initial alga culture ASV also present in no alga control" ~ "Initial alga culture ASV (both batches) present in CAS and no alga control",
    ASV_type_soil == "Initial alga culture ASV present also in CAS" & ASV_type_flask == "Initial alga culture ASV also present in initial soil wash" ~ "Initial alga culture ASV (both batches) present in CAS and initial soil wash",
    TRUE ~ NA
),
ASV_type_short = case_when(
    Exclude_flask == "yes" ~ paste0(ASV_type, ", excluded"),
    Exclude_flask == "no" & !is.na(ASV_type_flask) ~ "Initial alga culture ASV present in soil wash/no alga control, not excluded",
    Exclude_flask == "no" ~ paste0(ASV_type, ", not excluded"),
    is.na(Exclude_flask) ~ paste0(ASV_type, ", not excluded"),
    TRUE ~ NA

))

######################
# check which ASVs found in the soil experiment in the initial cultures are also present at later timepoints in the flask experiment
asv_table_long_plus <- read.table(file = paste0(output_flask_16S.dir, "pre_asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

asv_table_long_plus_f <- asv_table_long_plus %>%
  filter(experiment == "algae_survey" & Timepoint %in% c("day 14", "day 21", "day 35") & medium == "SFW" & 
  Treatment %in% legend_order_flask) %>%
  left_join(asvs_algae_specific_df) %>%
  dplyr::mutate(ASV_type = ifelse(is.na(ASV_type), "Recruited ASV", ASV_type),
  ASV_type_short = ifelse(is.na(ASV_type_short), "Recruited ASV", ASV_type_short)
         )

# only for algae
asv_table_long_plus_f <- asv_table_long_plus_f %>%
filter(Treatment %in% asvs_algae_specific_df$Treatment & Treatment != "No alga control") 

asv_table_long_plus_f$Treatment <- factor(asv_table_long_plus_f$Treatment,
                                                     levels = legend_order_flask[legend_order_flask %in% unique(asv_table_long_plus_f$Treatment)])

# Append ", day 14", ", day 21", and ", day 35" to each element
legend_order_with_days <- unlist(lapply(legend_order_flask, function(x) {
  paste(x, c(", day 14", ", day 21", ", day 35"), sep = "")
}))


asv_table_long_plus_f$Tax_Time <- factor(asv_table_long_plus_f$Tax_Time,
                                         levels = legend_order_with_days[legend_order_with_days %in% unique(asv_table_long_plus_f$Tax_Time)])

asv_table_long_plus_f$Treatment <- factor(asv_table_long_plus_f$Treatment,
                                         levels = legend_order_flask,
                                         labels = legend_labels_facet_labels_flask)
asv_table_long_plus_f$Timepoint <- factor(asv_table_long_plus_f$Timepoint,
                                         levels = c("day 14", "day 21", "day 35"))

asv_table_long_plus_f$Timepoint <- recode(asv_table_long_plus_f$Timepoint,
  "day 14" = "'day 14'",
  "day 21" = "'day 21'",
  "day 35" = "'day 35'"
)

asv_table_long_plus_f$ASV_type <- factor(asv_table_long_plus_f$ASV_type,
levels = c("Recruited ASV" ,
"Initial alga culture ASV (both batches) present in CAS and no alga control",
"Initial alga culture ASV also present in no alga control (flask batch)" ,
"Initial alga culture ASV also present in initial soil wash (flask batch)",
"Initial alga culture ASV (both batches) also present in no alga control",  
"Initial alga culture ASV (both batches) present in CAS and initial soil wash",
"Initial alga culture ASV present also in CAS (soil batch)", 
"Initial alga culture ASV (both batches) present also in CAS",          
"Initial alga culture specific ASV (both batches)",
"Initial alga culture specific ASV (soil batch)",
"Initial alga culture specific ASV (flask batch)"))

asv_table_long_plus_f$ASV_type_short <- factor(asv_table_long_plus_f$ASV_type_short,
levels = c("Recruited ASV" ,
"Initial alga culture specific ASV (soil batch), not excluded",            
"Initial alga culture ASV present also in CAS (soil batch), not excluded",                 
"Initial alga culture ASV present in soil wash/no alga control, not excluded",
"Initial alga culture specific ASV (both batches), excluded",
"Initial alga culture ASV (both batches) present also in CAS, excluded",      
"Initial alga culture specific ASV (flask batch), excluded"  
))


barplot <- asv_table_long_plus_f %>%
  ggplot(aes(x = SampleID, y = RA, fill = ASV_type)) +
  geom_col(color = "black", width = 0.8, linewidth = 0.1) +  
  scale_x_discrete(expand = c(0, 0), guide = guide_axis(angle = 90)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.1)) +
  scale_fill_manual(values = qualitative_hcl(n = 11, palette = "Dynamic"), na.value = "black") +
  labs(y = "Relative abundance", x = element_blank()) +
  main_theme_paper +
  theme(
    # axis.text.x = element_text(angle = 45),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 7, angle = 90),
    legend.justification = "top",
    legend.position = "top",
    legend.title.position = "top"
  ) + 
  guides(
    fill = guide_legend(ncol = 2, title = "ASV type")
  ) +
  facet_grid2(.~Treatment+Timepoint, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_latertimepoints_flask_comparison_with_soilinitial.pdf"), barplot, 
width = full_page_width, height = full_page_width, units = "mm")

barplot <- asv_table_long_plus_f %>%
  ggplot(aes(x = SampleID, y = RA, fill = ASV_type_short)) +
  geom_col(color = "black", width = 0.8, linewidth = 0.1) +  
  scale_x_discrete(expand = c(0, 0), guide = guide_axis(angle = 90)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.1)) +
  scale_fill_manual(values = qualitative_hcl(n = 7, palette = "Dynamic"), na.value = "black") +
  labs(y = "Relative abundance", x = element_blank()) +
  main_theme_paper +
  theme(
    # axis.text.x = element_text(angle = 45),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 7, angle = 90),
    legend.justification = "top",
    legend.position = "top",
    legend.title.position = "top"
  ) + 
  guides(
    fill = guide_legend(ncol = 2, title = "ASV type")
  ) +
  facet_grid2(.~Treatment+Timepoint, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_latertimepoints_flask_comparison_with_soilinitial_ASVtypeshort.pdf"), barplot, 
width = full_page_width, height = full_page_width, units = "mm")

legend_order_with_days_labels <- unlist(lapply(legend_labels_facet_labels_flask, function(x) {
  paste(x, c(", day 14", ", day 21", ", day 35"), sep = "")
}))

asv_table_long_plus_f$Tax_Time <- factor(asv_table_long_plus_f$Tax_Time,
levels = legend_order_with_days,
labels = legend_order_with_days_labels)

asv_table_long_plus_f$Timepoint <- recode(asv_table_long_plus_f$Timepoint,
   "'day 14'" = "day 14",
  "'day 21'" = "day 21",
  "'day 35'" = "day 35"
)
barplot <- asv_table_long_plus_f %>%
group_by(Tax_Time, Treatment, Timepoint, ASV_type_short) %>%
dplyr::summarize(Aggregated_RA = sum(RA)) %>%
group_by(Tax_Time, Treatment, Timepoint) %>%
dplyr::mutate(Aggregated_RA = Aggregated_RA/sum(Aggregated_RA)) %>%
  ggplot(., aes(x = Timepoint, y = Aggregated_RA, fill = ASV_type_short)) +
  geom_col(color = "black", width = 0.8, linewidth = barplot_linewidth) +  
  scale_x_discrete(expand = c(0, 0),
  labels = legend_labels_clean) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.1)) +
  scale_fill_manual(values = qualitative_hcl(n = 7, palette = "Dynamic"), na.value = "black") +
  labs(y = "Aggregated relative abundance", x = element_blank()) +
  main_theme_paper +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 7, angle = 90),
    legend.justification = "top",
    legend.position = "top",
    legend.title.position = "top",
    aspect.ratio = 10
  ) +
  guides(fill = guide_legend(title = "ASV type", ncol = 2))+
  facet_grid2(.~Treatment, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_latertimepoints_flask_comparison_with_soilinitial_ASVtypeshort_average.pdf"), barplot, 
width = full_page_width, height = full_page_width, units = "mm")

######################
######################
# Exclusion round 2:
# exclude the ASVs which were found in the 2024 initial algae cultures
# There is a significant overlap between ASVs found in the soil and flask experiment for other algae -->
# absence of bacterial reads in S. muscicola, Cosmarium sp., Actinotaenium sp. in the initial algal cultures for the flask experiment 
# indicates sequencing issues/DNA extraction issues, not full culture axenicity
# --> we remove the ASVs which were found in algal cultures sequenced before both experiments 
# and not found in the initial soil wash/no alga controls (initial alga culture specific ASVs)
######################

asv_table_long_plus <- read.table(file = paste0(output_flask_16S.dir, "pre_asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

# soil wash, unplanted, all timepoints
asvs_in_unplanted <- unique(filter(asv_table_long_plus, 
                                   community == "Unplanted" & experiment == "algae_survey")$ID)

# initial input soil wash (6 replicates, depths 2057, 1733, 1961, 2077, 2039, 1896)
asv_table_long_plus_f0_sw <- read.table(file = paste0(output_flask_16S.dir, "pre_asv_table_long_plus_unfiltered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(community == "Input" & timepoint == "d0" & experiment == "algae_survey") 

asvs_in_initialSW <- unique(asv_table_long_plus_f0_sw$ID)

asvs_algae_specific_df <- asvs_algae_specific_df %>%
mutate(ASV_type_new = case_when(
    ASV_type_short %in% c("Initial alga culture specific ASV (soil batch), not excluded",
"Initial alga culture ASV present also in CAS (soil batch), not excluded") & ID %in% asvs_in_initialSW ~ "Initial alga culture specific ASV (soil batch) present also in soil wash, keep",
ASV_type_short %in% c("Initial alga culture specific ASV (soil batch), not excluded",
"Initial alga culture ASV present also in CAS (soil batch), not excluded") & 
ID %in% asvs_in_unplanted ~ "Initial alga culture specific ASV (soil batch) present also in no alga control, keep",
Exclude_flask == "no" ~ paste0(ASV_type_short, ", keep"),
Exclude_flask == "yes" & ASV_type != "Initial alga culture specific ASV (soil batch) present also in no alga control, keep" ~ paste0(ASV_type_short, ", exclude"),
Exclude_flask == "yes" & ASV_type != "Initial alga culture specific ASV (soil batch) present also in no alga control, keep" ~ paste0(ASV_type_short, ", exclude"),
is.na(Exclude_flask) & ASV_type_short %in% c("Initial alga culture specific ASV (soil batch), not excluded",
"Initial alga culture ASV present also in CAS (soil batch), not excluded") ~ paste0(ASV_type_short, ", exclude"),
TRUE ~ ASV_type_short
))

asvs_algae_specific_df <- asvs_algae_specific_df %>%
mutate(Exclude = case_when(grepl(", keep", ASV_type_new) ~ "no",
grepl(", exclude", ASV_type_new) ~ "yes")) %>%
dplyr::select(ID, Treatment, ASV_type_new, Exclude) %>%
dplyr::rename("ASV_type" = "ASV_type_new")


write.table(asvs_algae_specific_df, paste0(output_flask_16S_v2.dir, "asvs_algae_specific_v2.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

# Plot the final assignments, all the samples (without filtering due to depth etc.)
asv_table_long_plus <- read.table(file = paste0(output_flask_16S.dir, "pre_asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

asv_table_long_plus_f <- asv_table_long_plus %>%
  filter(experiment == "algae_survey" & Timepoint %in% c("day 14", "day 21", "day 35") & medium == "SFW" & 
  Treatment %in% legend_order_flask) %>%
  left_join(asvs_algae_specific_df) %>%
  dplyr::mutate(ASV_type = ifelse(is.na(ASV_type), "Recruited ASV", ASV_type)
         )

# only for algae
asv_table_long_plus_f <- asv_table_long_plus_f %>%
filter(Treatment %in% asvs_algae_specific_df$Treatment & Treatment != "No alga control") 

asv_table_long_plus_f$Treatment <- factor(asv_table_long_plus_f$Treatment,
                                                     levels = legend_order_flask[legend_order_flask %in% unique(asv_table_long_plus_f$Treatment)])

# Append ", day 14", ", day 21", and ", day 35" to each element
legend_order_with_days <- unlist(lapply(legend_order_flask, function(x) {
  paste(x, c(", day 14", ", day 21", ", day 35"), sep = "")
}))


asv_table_long_plus_f$Tax_Time <- factor(asv_table_long_plus_f$Tax_Time,
                                         levels = legend_order_with_days[legend_order_with_days %in% unique(asv_table_long_plus_f$Tax_Time)])

asv_table_long_plus_f$Treatment <- factor(asv_table_long_plus_f$Treatment,
                                         levels = legend_order_flask,
                                         labels = legend_labels_facet_labels_flask)
asv_table_long_plus_f$Timepoint <- factor(asv_table_long_plus_f$Timepoint,
                                         levels = c("day 14", "day 21", "day 35"))

asv_table_long_plus_f$Timepoint <- recode(asv_table_long_plus_f$Timepoint,
  "day 14" = "'day 14'",
  "day 21" = "'day 21'",
  "day 35" = "'day 35'"
)

asv_table_long_plus_f$ASV_type <- factor(asv_table_long_plus_f$ASV_type,
levels = c(
  "Recruited ASV",
  "Initial alga culture specific ASV (soil batch) present also in soil wash, keep",
  "Initial alga culture specific ASV (soil batch) present also in no alga control, keep",
  "Initial alga culture ASV present in soil wash/no alga control, not excluded, keep",
  "Initial alga culture ASV present also in CAS (soil batch), not excluded, exclude"    ,
  "Initial alga culture specific ASV (soil batch), not excluded, exclude",             
  "Initial alga culture specific ASV (both batches), excluded, exclude",
  "Initial alga culture specific ASV (flask batch), excluded, exclude",
  "Initial alga culture ASV (both batches) present also in CAS, excluded, exclude" 
)
)
barplot <- asv_table_long_plus_f %>%
  ggplot(aes(x = SampleID, y = RA, fill = ASV_type)) +
  geom_col(color = "black", width = 0.8, linewidth = 0.1) +  
  scale_x_discrete(expand = c(0, 0), guide = guide_axis(angle = 90)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.1)) +
  scale_fill_manual(values = qualitative_hcl(n = 9, palette = "Dynamic"), na.value = "black") +
  labs(y = "Relative abundance", x = element_blank()) +
  main_theme_paper +
  theme(
    # axis.text.x = element_text(angle = 45),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 7, angle = 90),
    legend.justification = "top",
    legend.position = "top",
    legend.title.position = "top"
  ) + 
  guides(
    fill = guide_legend(ncol = 2, title = "ASV type")
  ) +
  facet_grid2(.~Treatment+Timepoint, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_latertimepoints_flask_comparison_with_soilinitial_ASVtypeshort_final.pdf"), barplot, 
width = full_page_width, height = full_page_width, units = "mm")

legend_order_with_days_labels <- unlist(lapply(legend_labels_facet_labels_flask, function(x) {
  paste(x, c(", day 14", ", day 21", ", day 35"), sep = "")
}))

asv_table_long_plus_f$Tax_Time <- factor(asv_table_long_plus_f$Tax_Time,
levels = legend_order_with_days,
labels = legend_order_with_days_labels)

asv_table_long_plus_f$Timepoint <- recode(asv_table_long_plus_f$Timepoint,
   "'day 14'" = "day 14",
  "'day 21'" = "day 21",
  "'day 35'" = "day 35"
)
barplot <- asv_table_long_plus_f %>%
group_by(Tax_Time, Treatment, Timepoint, ASV_type) %>%
dplyr::summarize(Aggregated_RA = sum(RA)) %>%
group_by(Tax_Time, Treatment, Timepoint) %>%
dplyr::mutate(Aggregated_RA = Aggregated_RA/sum(Aggregated_RA)) %>%
  ggplot(., aes(x = Timepoint, y = Aggregated_RA, fill = ASV_type)) +
  geom_col(color = "black", width = 0.8, linewidth = barplot_linewidth) +  
  scale_x_discrete(expand = c(0, 0),
  labels = legend_labels_clean) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.1)) +
  scale_fill_manual(values = qualitative_hcl(n = 9, palette = "Dynamic"), na.value = "black") +
  labs(y = "Aggregated relative abundance", x = element_blank()) +
  main_theme_paper +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 7, angle = 90),
    legend.justification = "top",
    legend.position = "top",
    legend.title.position = "top",
    aspect.ratio = 10
  ) +
  guides(fill = guide_legend(title = "ASV type", ncol = 2))+
  facet_grid2(.~Treatment, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_latertimepoints_flask_comparison_with_soilinitial_ASVtypeshort_average_final.pdf"), barplot, 
width = full_page_width, height = full_page_width, units = "mm")

