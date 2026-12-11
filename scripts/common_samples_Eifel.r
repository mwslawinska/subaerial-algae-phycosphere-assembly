######################
# Prepare a list of common samples for natural Eifel samples


######################
######################
asv_table_long_plus_16S <- read.table(file = paste0(output_Eifel_16S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "General_site", "Site")) %>%
  unique()

asv_table_long_plus_18S <- read.table(file = paste0(output_Eifel_18S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "General_site", "Site")) %>%
  unique()

asv_table_long_plus_ITS <- read.table(file = paste0(output_Eifel_ITS.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "General_site", "Site")) %>%
  unique()

######################
# Check which samples are in all datasets
length(asv_table_long_plus_16S$SampleID) # 23
length(asv_table_long_plus_18S$SampleID) # 32
length(asv_table_long_plus_ITS$SampleID) # 31
common_samples1 <- intersect(asv_table_long_plus_18S$SampleID, asv_table_long_plus_ITS$SampleID)
common_samples <- intersect(asv_table_long_plus_16S$SampleID, common_samples1)

common_samples_df <- data.frame(SampleID = common_samples)

######################
# Eifel 2025 samples
asv_table_long_plus_16S25 <- read.table(file = paste0(output_Eifel25_16S.dir, "asv_table_long_plus.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Subsite", "Type", "Sourcing_method", "Level")) %>%
  unique()

asv_table_long_plus_18S25 <- read.table(file = paste0(output_Eifel25_18S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Subsite", "Type", "Sourcing_method", "Level")) %>%
  unique()

asv_table_long_plus_ITS25 <- read.table(file = paste0(output_Eifel25_ITS.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Subsite", "Type", "Sourcing_method", "Level")) %>%
  unique()

######################
# Check which samples are in all datasets
length(asv_table_long_plus_16S25$SampleID) # 129
length(asv_table_long_plus_18S25$SampleID) # 50
length(asv_table_long_plus_ITS25$SampleID) # 96

common_samples125 <- intersect(asv_table_long_plus_16S25$SampleID, asv_table_long_plus_ITS25$SampleID)
common_samples25  <- intersect(asv_table_long_plus_18S25$SampleID, common_samples125)

common_samples_df25 <- data.frame(SampleID = common_samples25)

common_samples_df_total <- rbind(common_samples_df, common_samples_df25)
# save the list
write.table(common_samples_df_total, paste0(metadata.dir, "common_samples.tsv"), sep = "\t", quote = F, row.names = F, col.names = T)

# only for ITS and 16S
common_samples_16S_ITS_names <- intersect(asv_table_long_plus_16S$SampleID, asv_table_long_plus_ITS$SampleID)
common_samples_16S_ITS <- data.frame(SampleID = common_samples_16S_ITS_names)
common_samples125df <- data.frame(SampleID = common_samples125)


common_samples_df_total16S_ITS <- rbind(common_samples_16S_ITS, common_samples125df)
write.table(common_samples_df_total16S_ITS, paste0(output.dir, "common_samples_16S_ITS.tsv"), sep = "\t", quote = F, row.names = F, col.names = T)
