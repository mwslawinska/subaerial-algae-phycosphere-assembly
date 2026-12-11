#####################
# In-silico ASV depletion - remove the ASVs present in the initial algal cultures
# ASC dataset
# prepare files for the final analyses
######################

######################
######################
# Load files
# 
bact_taxonomy <- read.table(paste0(output_ASC_16S.dir, "pre_16S_taxonomy.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")
mapping <- read.table(paste0(output_ASC_16S.dir, "pre_mapping.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

asv_table_long_plus <- read.table(paste0(output_ASC_16S.dir, "pre_asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

# algae-specific ASVs
asvs_algae_specific_df <- read.table(paste0(output_ASC_16S.dir, "ASC_initial_algal_cultures_ASVs.tsv"), header = T, sep = "\t", 
                                     check.names = F, quote = "", comment.char = "")

asvs_algae_specific_df <- asvs_algae_specific_df %>%
  dplyr::select(ID, ASV_type) %>%
  unique()
#join the asv, design, depth and bacterial taxonomy tables
asv_table_long_plus <- asv_table_long_plus %>% 
  dplyr::select(-c(Depth, RA)) %>%
  left_join(asvs_algae_specific_df) %>%
  dplyr::mutate(Exclude = case_when(
    ASV_type == "initial alga culture specific ASV" ~ "yes", 
    is.na(ASV_type) ~ "no",
    ASV_type != "initial alga culture specific ASV" ~ "no",
    TRUE ~ NA)) %>%
  filter(Exclude != "yes") 

# remove Chloroplast and Mitochondria ASVs
asv_table_long_plus <- asv_table_long_plus %>% 
  filter(!(grepl("Chloroplast", Taxon)) & !(grepl("Mitochondria", Taxon)))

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
  scale_x_continuous(breaks = seq(0,705000, 10000), limits = c(0,705000), guide = guide_axis(angle = 45), expand = c(0,0))+
  scale_y_continuous(breaks = seq(0,40,5), limits = c(0,40), expand = c(0,0))+
  main_theme_paper  +
  geom_histogram(data = filter(df_depth_plot, Depth < 1000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")

depth_plot

ggsave(paste0(figures16S.dir, "depth_plot_ASC.pdf"), depth_plot, width = 24, height = 16)

######################                             
# filter the asv_table and asv_table_long_plus
#
# for the final analysis
asv_table_long_plus_filtered <- asv_table_long_plus %>%
  ungroup() %>%
  left_join(new_depth) %>%
  filter(Depth >= 1000) %>%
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
identical(colnames(asv_table), colnames(asv_table_norm))

# match the order of samples 
idx <- match(colnames(asv_table), design_table$SampleID)

design_table <- design_table[idx,]

identical(colnames(asv_table), design_table$SampleID)

mapping <- mapping %>%
  filter(SampleID %in% asv_table_long_plus_filtered$SampleID)

######################
# save the intermediate files
write.table(asv_table_new, paste0(output_ASC_16S.dir, "asv_table.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm_new, paste0(output_ASC_16S.dir, "asv_table_norm.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_wide, paste0(output_ASC_16S.dir, "asv_wide.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus_filtered, paste0(output_ASC_16S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(bact_taxonomy, paste0(output_ASC_16S.dir, "16S_taxonomy.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_ASC_16S.dir, "mapping.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(design_table, paste0(output_ASC_16S.dir, "design_table.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)




