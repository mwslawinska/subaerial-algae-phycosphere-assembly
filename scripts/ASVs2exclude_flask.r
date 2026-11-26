#####################
# Check which ASVs are found 
# in day0 algae samples
# out of these, the ones that are also in CAS
# exclude the ones which are specific to the algae

#####################
# Barplots with the abundances of ASVs in the algal day 0 cultures
asv_table_long_plus_d0a <- read.table(file = paste0(output_flask_16S.dir, "pre_asv_table_long_plus_d0a.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

d0a_depths <- asv_table_long_plus_d0a %>%
  dplyr::select(Treatment, Depth, SampleID) %>%
  unique() 
# Spiroglea, Actinotaenium, Cosmarium samples - 1 to 5 reads, discard from the further analysis
# the single reads are assigned to ASVs that aren't found in another samples

asv_table_long_plus_d0a <- asv_table_long_plus_d0a %>%
  ungroup() %>%
  filter(Depth > 3000) %>%
  group_by(ID) %>%
  dplyr::mutate(ASV_ID = paste0("ASV_", cur_group_id())) %>%
  ungroup() 

asv_table_long_plus_d0a_f<- asv_table_long_plus_d0a %>%
  # classify as low abundant if the mean order per site is below 1 % (unless it's one of the core orders)
  mutate(
    newSampleID = paste(Treatment, gsub("MA3_soilwash", "",SampleID), sep = ", "), 
    ASV_ID = ifelse(RA < 0.01, "low abundant ASV, RA < 1 %",
                    ASV_ID)) %>%
  # group again and summarize to avoid the lines between groups
  ungroup() %>%
  group_by(SampleID) %>%
  dplyr::mutate(RA = RA/sum(RA))


asv_list <- unique(asv_table_long_plus_d0a_f$ID)

#####################
# check which ASVs from the list can be found in CAS/unplanted soil wash
asv_table_long_plus <- read.table(file = paste0(output_flask_16S.dir, "pre_asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

# CAS or soil wash, all unplanted timepoints
asvs_in_unplanted_CAS <- unique(filter(asv_table_long_plus, 
                                       community == "Unplanted")$ID)

# soil wash, unplanted, all timepoints
asvs_in_unplanted <- unique(filter(asv_table_long_plus, 
                                   community == "Unplanted" & experiment == "algae_survey")$ID)

# initial input soil wash (6 replicates, depths 2057, 1733, 1961, 2077, 2039, 1896)
asv_table_long_plus_f0_sw <- read.table(file = paste0(output_flask_16S.dir, "pre_asv_table_long_plus_unfiltered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(community == "Input" & timepoint == "d0" & experiment == "algae_survey") 

asvs_in_initialSW <- unique(asv_table_long_plus_f0_sw$ID)

#####################
asvs_algae_specific_df <- asv_table_long_plus_d0a_f %>%
  ungroup() %>%
  dplyr::select(Treatment, ID, RA) %>%
  group_by(Treatment, ID) %>%
  dplyr::summarize(RA = mean(RA)) %>% # to have the RA for level of exclusion calculated from the mean of initial ASV RAs
  filter(RA > 0) %>%
  unique() %>%
  ungroup() %>%
  mutate(Exclude_level = case_when(RA > 0 & RA < 0.01 ~ "RA < 1 %",
                                   RA >= 0.01 ~ "RA >= 1 %",
                                   TRUE ~ NA),
         ASV_type = case_when(
           !(ID %in% asvs_in_unplanted) & !(ID %in% asvs_in_initialSW) ~ "Initial alga culture specific ASV",
           ID %in% asvs_in_initialSW ~ "Initial alga culture ASV also present in initial soil wash",
           ID %in% asvs_in_unplanted & !(ID %in% asvs_in_initialSW) ~ "Initial alga culture ASV also present in no alga control", 
           TRUE ~ "other ASV")) %>%
  dplyr::select(Treatment, ID, Exclude_level, ASV_type) %>%
  unique() 

asv_table_long_plus_d0a_f <- left_join(asv_table_long_plus_d0a_f, asvs_algae_specific_df)

#####################
d0_levels <- paste(legend_order, ", day 0", sep = "")
asv_table_long_plus_d0a_f$Treatment <- factor(asv_table_long_plus_d0a_f$Treatment,
                                                         levels = legend_order_flask[legend_order_flask %in% unique(asv_table_long_plus_d0a_f$Treatment)])


asv_table_long_plus_d0a_f$Tax_Time <- factor(asv_table_long_plus_d0a_f$Tax_Time,
                                             levels = d0_levels[d0_levels %in% unique(asv_table_long_plus_d0a_f$Tax_Time)])

tax_names <- unique(asv_table_long_plus_d0a_f$ASV_ID)

col_tax <- generate_palette_hcl(asv_table_long_plus_d0a_f,
tax_level = "ASV_ID",
shuffle = F,
cmax = 10,
palette_list = c("RedOr","Emrld", "Red-Blue", "YlOrRd", "Purp", "Peach", 
  "Blues", "RdPu", "Greens"))

asv_table_long_plus_d0a_f<- asv_table_long_plus_d0a_f %>%
  ungroup() %>%
  group_by(SampleID) %>%
  dplyr::mutate(RA = RA/sum(RA)) %>%
  # plot only algae
  filter(Treatment != "No alga control")

asv_table_long_plus_d0a_f$Treatment <- factor(asv_table_long_plus_d0a_f$Treatment, 
levels = legend_order,
labels = legend_labels_facet_labels)


barplot <- asv_table_long_plus_d0a_f %>%
  ggplot(aes(x = newSampleID, y = RA, fill = ASV_ID)) +
  geom_col(color = "black", width = 0.8) +  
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
    legend.title.position = "top",
    aspect.ratio = 10
  ) + 
  guides(
    fill = guide_legend(nrow = 8, title = "ASV")
  ) +
  facet_grid2(.~Treatment, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_flask.pdf"), barplot, 
width = full_page_width, height = full_page_width, units = "mm")

######################
# compare the ASVs with unplanted

asv_table_long_plus_d0a_f$ASV_type <- factor(asv_table_long_plus_d0a_f$ASV_type,
levels = c("Initial alga culture specific ASV",                         
"Initial alga culture ASV also present in initial soil wash",
"Initial alga culture ASV also present in no alga control"))

barplot <- asv_table_long_plus_d0a_f %>%
  ggplot(aes(x = SampleID, y = RA, fill = ASV_type)) +
  geom_col(color = "black", width = 0.8, linewidth = barplot_linewidth) +  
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
    aspect.ratio = 0.8*length(unique(asv_table_long_plus_d0a_f$SampleID))
  ) + 
  guides(
    fill = guide_legend(nrow = 1, title = "ASV type")
  ) +
  facet_grid2(.~Treatment, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_unplantedcomparison_flask.pdf"), barplot, , 
width = full_page_width, height = full_page_width, units = "mm")
 

####################
# How abundant are ASVs specific to algal cultures at later timepoints?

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
levels = c("Recruited ASV" ,
"Initial alga culture ASV also present in initial soil wash", 
"Initial alga culture ASV also present in no alga control", 
"Initial alga culture specific ASV"))

barplot <- asv_table_long_plus_f %>%
  ggplot(aes(x = SampleID, y = RA, fill = ASV_type)) +
  geom_col(color = "black", width = 0.8, linewidth = 0.1) +  
  scale_x_discrete(expand = c(0, 0), guide = guide_axis(angle = 90)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 1, 0.1)) +
  scale_fill_manual(values = qualitative_hcl(n = 4, palette = "Dynamic"), na.value = "black") +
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
    # aspect.ratio = 0.8*length(unique(asv_table_long_plus_16S_d0_CAS$SampleID)
  ) + 
  guides(
    fill = guide_legend(nrow = 2, title = "ASV type")
  ) +
  facet_grid2(.~Treatment+Timepoint, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_latertimepoints_flask.pdf"), barplot, , 
width = full_page_width, height = full_page_width, units = "mm")


# an average per Tax_TIme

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
  scale_fill_manual(values = qualitative_hcl(n = 4, palette = "Dynamic"), na.value = "black") +
  labs(y = "Aggregated relative abundance", x = element_blank()) +
  main_theme_paper +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.justification = "top",
    legend.position = "top",
    legend.title.position = "top",
    aspect.ratio = 10
  ) +
  guides(fill = guide_legend(title = "ASV type", nrow = 2))+
  facet_grid2(.~Treatment, scales = "free_x", space = "free_x",
  labeller = label_parsed
  ) 

ggsave(paste0(figures_supplemental.dir, "S_initialASVs_latertimepoints_average_flask.pdf"), barplot, , 
width = full_page_width, height = full_page_width, units = "mm")
    

# save the table for future use
asvs_algae_specific_df <- asvs_algae_specific_df %>%
  dplyr::mutate(Exclude = case_when(
    ASV_type == "Initial alga culture specific ASV" ~ "yes",
    ASV_type %in% c("Initial alga culture ASV also present in initial soil wash", "Initial alga culture ASV also present in no alga control") ~ "no",
    TRUE ~ NA
    
  ))
write.table(asvs_algae_specific_df, paste0(output_flask_16S.dir, "asvs_algae_specific.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

