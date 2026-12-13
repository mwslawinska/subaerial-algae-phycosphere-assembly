######################
# Filter soil and flask data to include only algae for which molecular and morphological observations agreed
# and set paths for all the next scripts
######################

######################
# Set new directories
output_soil_final_16S.dir <- paste0(output.dir, "soil_final/16S/")
output_soil_final_ITS.dir <- paste0(output.dir, "soil_final/ITS/")
output_flask_final_16S.dir <- paste0(output.dir, "flask_final/16S/")
output_flask_final_16S_v2.dir <- paste0(output.dir, "flask_final/16S_v2/")

######################
# Soil experiment
# common sample list
common_soil_samples <- read.table(paste0(output_soil.dir, "common_soil_samples.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

# filter out all 1034 samples
common_soil_samples <- common_soil_samples %>%
filter(!grepl("1034", SampleID))
# prepare filtered:
# mapping
# asv_table_long_plus
# matrices

mapping <- read.table(paste0(output_soil_16S.dir, "mapping.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
filter(SampleID %in% common_soil_samples$SampleID)

asv_table_long_plus <- read.table(paste0(output_soil_16S.dir, "asv_table_long_plus.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")%>%
filter(SampleID %in% common_soil_samples$SampleID)

asv_table <- read.table(paste0(output_soil_16S.dir, "asv_table.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")
asv_table <- asv_table[,colnames(asv_table) %in% common_soil_samples$SampleID]

asv_table_norm <- read.table(paste0(output_soil_16S.dir, "asv_table_norm.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, 
comment.char = "?") 
asv_table_norm <- asv_table_norm[,colnames(asv_table_norm) %in% common_soil_samples$SampleID]


asv_table_wide <- read.table(paste0(output_soil_16S.dir, "asv_wide.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, 
fill = T, comment.char = "?") 
asv_table_wide <- asv_table_wide[rownames(asv_table_wide) %in% common_soil_samples$SampleID,]

average_raref_matrix <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_allsamples_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix <- as.matrix(average_raref_matrix)
average_raref_matrix <- average_raref_matrix[,colnames(average_raref_matrix) %in% common_soil_samples$SampleID]


write.table(asv_table_long_plus, paste0(output_soil_final_16S.dir, "asv_table_long_plus_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_soil_final_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table, paste0(output_soil_final_16S.dir, "asv_table_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm, paste0(output_soil_final_16S.dir, "asv_table_norm_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_wide, paste0(output_soil_final_16S.dir, "asv_wide_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(average_raref_matrix, paste0(output_soil_final_16S.dir, "average_raref_matrix_allsamples_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

average_raref_matrix <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix <- as.matrix(average_raref_matrix)
average_raref_matrix <- average_raref_matrix[,colnames(average_raref_matrix) %in% common_soil_samples$SampleID]

write.table(average_raref_matrix, paste0(output_soil_final_16S.dir, "average_raref_matrix_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

######################


# filter ITS data
mapping <- read.table(paste0(output_soil_ITS.dir, "mapping.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
filter(SampleID %in% common_soil_samples$SampleID)

asv_table_long_plus <- read.table(paste0(output_soil_ITS.dir, "asv_table_long_plus.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")%>%
filter(SampleID %in% common_soil_samples$SampleID)

asv_table <- read.table(paste0(output_soil_ITS.dir, "asv_table.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, 
fill = T, comment.char = "?")
asv_table <- asv_table[,colnames(asv_table) %in% common_soil_samples$SampleID]


asv_table_norm <- read.table(paste0(output_soil_ITS.dir, "asv_table_norm.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, 
comment.char = "?") 
asv_table_norm <- asv_table_norm[,colnames(asv_table_norm) %in% common_soil_samples$SampleID]


asv_table_wide <- read.table(paste0(output_soil_ITS.dir, "asv_wide.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, 
fill = T, comment.char = "?") 
asv_table_wide <- asv_table_wide[rownames(asv_table_wide) %in% common_soil_samples$SampleID,]


average_raref_matrix <- read.table(paste0(output_soil_ITS.dir, "average_raref_matrix_soil_1500.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix <- as.matrix(average_raref_matrix)
average_raref_matrix <- average_raref_matrix[,colnames(average_raref_matrix) %in% common_soil_samples$SampleID]

write.table(asv_table_long_plus, paste0(output_soil_final_ITS.dir, "asv_table_long_plus_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_soil_final_ITS.dir, "mapping_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table, paste0(output_soil_final_ITS.dir, "asv_table_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm, paste0(output_soil_final_ITS.dir, "asv_table_norm_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_wide, paste0(output_soil_final_ITS.dir, "asv_wide_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(average_raref_matrix, paste0(output_soil_final_ITS.dir, "average_raref_matrix_soil_1500_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

######################
# Flask
# Remove the ASVs present in the initial algal cultures
# all the datasets: chlamy10, chlamy11, chlamy17
# using output of the load_data.R and initial_vs_soilwash_asvs.R
######################

######################
######################
# Load files
# 
bact_taxonomy <- read.table(paste0(output_flask_16S.dir, "pre_16S_taxonomy.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")
mapping <- read.table(paste0(output_flask_16S.dir, "pre_mapping.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")
mapping <- mapping %>%
    filter(Algae_ID != "MEL 1034 B")

asv_table_long_plus <- read.table(paste0(output_flask_16S.dir, "pre_asv_table_long_plus_unfiltered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

# algae-specific ASVs
asvs_algae_specific_df <- read.table(paste0(output_flask_16S.dir, "asvs_algae_specific.tsv"), header = T, sep = "\t", 
                                     check.names = F, quote = "", comment.char = "")



#join the asv, design, depth and bacterial taxonomy tables
asv_table_long_plus <- asv_table_long_plus %>% 
  dplyr::select(-Depth) %>%
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(mapping)  %>%
  left_join(bact_taxonomy) %>%
  left_join(asvs_algae_specific_df) %>%
  dplyr::mutate(Exclude = ifelse(is.na(Exclude), "no", Exclude)) %>%
  filter(Exclude != "yes")

new_depth <- asv_table_long_plus %>%
  group_by(SampleID, Dataset) %>%
  dplyr::summarize(Depth = sum(Counts))

df_depth_plot <- new_depth %>%
  dplyr::select(c(Depth, SampleID,Dataset)) %>%
  unique()

depth_plot <- ggplot(df_depth_plot, aes(x = Depth)) +
  geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
  scale_x_continuous(breaks = seq(0,450000, 25000), guide = guide_axis(angle = 45), expand = c(0,0), limits = c(0, 450000))+
  scale_y_continuous(breaks = seq(0,200, 50), limits = c(0,200), expand = c(0,0))+
  main_theme_paper  +
  geom_histogram(data = filter(df_depth_plot, Depth < 2000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")

ggsave(paste0(figures16S.dir, "all_reanalysis_depth_plot_insilicodepletion.pdf"), depth_plot, width = 24, height = 16)


sets_names <- c("chlamy10", "chlamy11", "chlamy17")

for(dir_idx in sets_names){
  
  df_depth_plot_subset <- df_depth_plot %>%
    filter(Dataset == dir_idx)

if(dir_idx == "chlamy10") {
  depth_plot <- ggplot(df_depth_plot_subset, aes(x = Depth)) +
    geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
    scale_x_continuous(breaks = seq(0,200000, 10000), guide = guide_axis(angle = 45), expand = c(0,0))+
    scale_y_continuous(breaks = seq(0,16, 2), limits = c(0,16), expand = c(0,0))+
    main_theme_paper  +
    geom_histogram(data = filter(df_depth_plot_subset, Depth < 2000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")
  
}else if(dir_idx == "chlamy11"){
  depth_plot <- ggplot(df_depth_plot_subset, aes(x = Depth)) +
    geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
    scale_x_continuous(breaks = seq(0,450000, 10000), guide = guide_axis(angle = 45), expand = c(0,0))+
    scale_y_continuous(breaks = seq(0,10, 2), limits = c(0,10), expand = c(0,0))+
    main_theme_paper  +
    geom_histogram(data = filter(df_depth_plot_subset, Depth < 2000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")
  
}else{
  depth_plot <- ggplot(df_depth_plot_subset, aes(x = Depth)) +
    geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
    scale_x_continuous(breaks = seq(0,80000, 10000), guide = guide_axis(angle = 45), expand = c(0,0))+
    scale_y_continuous(breaks = seq(0,200, 25), limits = c(0,200), expand = c(0,0))+
    main_theme_paper  +
    geom_histogram(data = filter(df_depth_plot_subset, Depth < 2000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")
  
  
}

ggsave(paste0(figures16S.dir, dir_idx, "_depth_plot_after_insilicodepletion.pdf"), depth_plot, width = 24, height = 16)

}

asv_table_long_plus <- asv_table_long_plus %>%
  left_join(new_depth) %>%
  dplyr::filter(Dataset %in% c("chlamy10", "chlamy11") | Dataset == "chlamy17" &
                                 Treatment %in% legend_order_flask) %>% # only the selected algae
  dplyr::filter(Counts > 0) %>%
  dplyr::filter(Depth >= 2000) %>%
  mutate(Timepoint = gsub("d", "day ", timepoint), 
         Tax_Time = paste(Taxonomic_assignment, Timepoint, sep = ", ")) %>%
  dplyr::mutate(RA = Counts/Depth)

######################                             
# filter the asv_table and asv_table_long_plus
#
# for the final analysis
asv_table_long_plus_filtered <- asv_table_long_plus %>%
  ungroup() %>%
  unique()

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

asv_table_long_plus_unfiltered <- asv_table_long_plus %>%
  left_join(new_depth) %>%
  filter(Counts > 0) %>%
  dplyr::mutate(Timepoint = gsub("d", "day ", timepoint), 
         Tax_Time = paste(Treatment, Timepoint, sep = ", ")) %>%
  dplyr::mutate(RA = Counts/Depth)

# design
design_table <- asv_table_long_plus %>%
  dplyr::select(-c("Domain", "Phylum", "Class",
                   "Order", "Family", "Genus", "Species", "Taxon", 
                   "ID", "Counts", "RA")) %>%
  unique()

# check if the asv_table and asv_table_norm colnames are identically ordered
identical(colnames(asv_table_new), colnames(asv_table_norm_new))

# match the order of samples 
idx <- match(colnames(asv_table_new), design_table$SampleID)

design_table <- design_table[idx,]

identical(colnames(asv_table_new), design_table$SampleID)

asv_table_long_plus <- asv_table_long_plus %>%
  dplyr::select(-c(Exclude, Exclude_level, ASV_type))

mapping <- mapping %>%
  dplyr::mutate(Timepoint = gsub("d", "day ", timepoint), 
                Tax_Time = paste(Treatment, Timepoint, sep = ", ")) %>%
  filter(SampleID %in% unique(asv_table_long_plus$SampleID))

mapping_flask <- mapping %>%
  filter(experiment == "algae_survey") %>%
  filter(medium == "SFW" & Timepoint %in% c("day 14", "day 21", "day 35") |
           Timepoint == "day 0" & Treatment == "Input CAS-derived bacteria")

mapping_GH<- mapping %>%
  filter(experiment == "GH")
######################
# save the intermediate files
write.table(asv_table_new, paste0(output_flask_final_16S.dir, "asv_table.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm_new, paste0(output_flask_final_16S.dir, "asv_table_norm.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_wide, paste0(output_flask_final_16S.dir, "asv_wide.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus, paste0(output_flask_final_16S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(design_table, paste0(output_flask_final_16S.dir, "design_table.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(bact_taxonomy, paste0(output_flask_final_16S.dir, "16S_taxonomy.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_flask_final_16S.dir, "mapping.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping_flask, paste0(output_flask_final_16S.dir, "mapping_flask.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping_GH, paste0(output_flask_final_16S.dir, "mapping_GH.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus_unfiltered, paste0(output_flask_final_16S.dir, "asv_table_long_plus_unfiltered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

# average rarefied matrix
average_raref_matrix <- read.table(paste0(output_flask_16S.dir, "average_raref_matrix_flask.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix <- as.matrix(average_raref_matrix)
average_raref_matrix <- average_raref_matrix[,colnames(average_raref_matrix) %in% mapping$SampleID]


write.table(average_raref_matrix, paste0(output_flask_final_16S.dir, "average_raref_matrix_flask.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)




