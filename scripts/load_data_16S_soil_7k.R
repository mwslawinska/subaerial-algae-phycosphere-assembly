#####################
# In-silico ASV depletion - remove the ASVs present in the initial algal cultures
# soil experiment dataset
# prepare files for the final analyses
######################

######################
######################
# Load files
# 
bact_taxonomy <- read.table(paste0(output_soil_16S.dir, "pre_16S_taxonomy_7200.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")
mapping <- read.table(paste0(output_soil_16S.dir, "pre_mapping_7200.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

asv_table_long_plus <- read.table(paste0(output_soil_16S.dir, "pre_asv_table_long_plus_7200.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

# algae-specific ASVs
asvs_algae_specific_df <- read.table(paste0(output_soil_16S.dir, "initial_algal_cultures_ASVs_2exclude_from_soil_exp.tsv"), header = T, sep = "\t", 
                                     check.names = F, quote = "", comment.char = "")

asvs_algae_specific_df <- asvs_algae_specific_df %>%
  dplyr::select(Algae_ID, ID, ASV_type, Exclude) %>%
  unique()

#join the asv, design, depth and bacterial taxonomy tables
asv_table_long_plus <- asv_table_long_plus %>% 
  dplyr::select(-c(Depth, RA)) %>%
  left_join(asvs_algae_specific_df) %>%
  mutate(Exclude = ifelse(is.na(Exclude), "no", Exclude),
  ASV_type = ifelse(is.na(ASV_type), "CAS-derived ASV", ASV_type)) %>%
  filter(Exclude == "no") 

new_depth <- asv_table_long_plus %>%
  group_by(SampleID) %>%
  dplyr::summarize(Depth = sum(Counts))

df_depth_plot <- new_depth %>%
  dplyr::select(c(Depth, SampleID)) %>%
  unique()

######################
# Plot depths

depth_plot <- ggplot(df_depth_plot, aes(x = Depth)) +
  geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
  scale_x_continuous(breaks = seq(0,45000, 7200), limits = c(0,45000), guide = guide_axis(angle = 45), expand = c(0,0))+
  scale_y_continuous(breaks = seq(0,14,2), limits = c(0,14), expand = c(0,0))+
  main_theme_paper  +
  geom_histogram(data = filter(df_depth_plot, Depth < 7200), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")


ggsave(paste0(figures16S.dir, "depth_plot_soil_after_insilicodepletion_7k.pdf"), depth_plot, width = full_page_width, height = half_page_width, unit = "mm")

######################                             
# filter the asv_table and asv_table_long_plus
#
# for the final analysis
asv_table_long_plus_filtered <- asv_table_long_plus %>%
  ungroup() %>%
  left_join(new_depth) %>%
  filter(Depth >= 7200) %>%
  unique() %>%
  mutate(RA = Counts/Depth)

asv_wide <- asv_table_long_plus_filtered %>%
  pivot_wider(id_cols = "SampleID", names_from = "ID", 
              values_from = "RA", values_fill = list(RA = 0)) %>%
  mutate_all(~ ifelse(is.na(.), 0, .)) # to remove NAs from the table

# make a new asv_table without the excluded IDs
asv_table_new <- asv_table_long_plus_filtered %>%
  pivot_wider(id_cols = "ID", names_from = "SampleID", 
              values_from = "Counts", values_fill = list(Counts = 0)) %>%
  mutate_all(~ ifelse(is.na(.), 0, .)) # to remove NAs from the table

asv_table_new <- as.data.frame(asv_table_new)
rownames(asv_table_new) <- asv_table_new$ID
asv_table_new <- asv_table_new[,colnames(asv_table_new) != "ID"]

# make a new asv_table_norm without the excluded IDs
asv_table_norm_new <- asv_table_long_plus_filtered %>%
  pivot_wider(id_cols = "ID", names_from = "SampleID", 
              values_from = "RA", values_fill = list(RA = 0)) %>%
  mutate_all(~ ifelse(is.na(.), 0, .)) # to remove NAs from the table

asv_table_norm_new <- as.data.frame(asv_table_norm_new)
rownames(asv_table_norm_new) <- asv_table_norm_new$ID
asv_table_norm_new <- asv_table_norm_new[,colnames(asv_table_norm_new) != "ID"]

# in the taxonomy, keep only tie ASVs which are in the dataset
bact_taxonomy <- bact_taxonomy %>%
  filter(ID %in% asv_table_long_plus$ID)

# check if the asv_table and asv_table_norm colnames are identically ordered
identical(colnames(asv_table_new), colnames(asv_table_norm_new))

# match the order of samples 
design_table <- asv_table_long_plus_filtered %>%
  dplyr::select(-c("Domain", "Phylum", "Class",
                   "Order", "Family", "Genus", "Species",
                   "ID", "Counts", "RA")) %>%
  unique()

idx <- match(colnames(asv_table_new), design_table$SampleID)

design_table <- design_table[idx,]

identical(colnames(asv_table_new), design_table$SampleID)

mapping <- mapping %>%
  filter(SampleID %in% asv_table_long_plus_filtered$SampleID)

######################
# save the intermediate files
write.table(asv_table_new, paste0(output_soil_16S.dir, "asv_table_7200.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm_new, paste0(output_soil_16S.dir, "asv_table_norm_7200.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_wide, paste0(output_soil_16S.dir, "asv_wide_7200.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus_filtered, paste0(output_soil_16S.dir, "asv_table_long_plus_7200.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(bact_taxonomy, paste0(output_soil_16S.dir, "16S_taxonomy_7200.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_soil_16S.dir, "mapping_7200.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(design_table, paste0(output_soil_16S.dir, "design_table_7200.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

