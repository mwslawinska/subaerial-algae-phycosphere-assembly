#####################
# Filter the files according to the common samples for plotting
######################

# Soil experiment
# common sample list
common_soil_samples <- read.table(paste0(output_soil.dir, "common_soil_samples.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

# prepare filtered:
# mapping
# asv_table_long_plus
# matrices

# 16S, rarefaction depth 7200 (used)
mapping <- read.table(paste0(output_soil_16S.dir, "mapping_7200.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
filter(SampleID %in% common_soil_samples$SampleID)

asv_table_long_plus <- read.table(paste0(output_soil_16S.dir, "asv_table_long_plus_7200.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")%>%
filter(SampleID %in% common_soil_samples$SampleID)

asv_table <- read.table(paste0(output_soil_16S.dir, "asv_table_7200.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")
asv_table <- asv_table[,colnames(asv_table) %in% common_soil_samples$SampleID]

asv_table_norm <- read.table(paste0(output_soil_16S.dir, "asv_table_norm_7200.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, 
comment.char = "?") 
asv_table_norm <- asv_table_norm[,colnames(asv_table_norm) %in% common_soil_samples$SampleID]


asv_table_wide <- read.table(paste0(output_soil_16S.dir, "asv_wide_7200.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, 
fill = T, comment.char = "?") 
asv_table_wide <- asv_table_wide[rownames(asv_table_wide) %in% common_soil_samples$SampleID,]

average_raref_matrix <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_7200.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix_allsamples <- average_raref_matrix
average_raref_matrix <- as.matrix(average_raref_matrix)
average_raref_matrix <- average_raref_matrix[,colnames(average_raref_matrix) %in% common_soil_samples$SampleID]

write.table(asv_table_long_plus, paste0(output_soil_16S.dir, "asv_table_long_plus_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table, paste0(output_soil_16S.dir, "asv_table_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm, paste0(output_soil_16S.dir, "asv_table_norm_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_wide, paste0(output_soil_16S.dir, "asv_wide_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(average_raref_matrix_allsamples, paste0(output_soil_16S.dir, "average_raref_matrix_allsamples_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(average_raref_matrix, paste0(output_soil_16S.dir, "average_raref_matrix_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

# soil 16S, rarefaction depth 10 000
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

average_raref_matrix <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_allsamples.tsv"), sep = "\t", quote = "", header = T, check.names = F)
average_raref_matrix <- as.matrix(average_raref_matrix)
average_raref_matrix <- average_raref_matrix[,colnames(average_raref_matrix) %in% common_soil_samples$SampleID]

write.table(asv_table_long_plus, paste0(output_soil_16S.dir, "asv_table_long_plus_filtered_10000.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_soil_16S.dir, "mapping_filtered_10000.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table, paste0(output_soil_16S.dir, "asv_table_filtered_10000.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm, paste0(output_soil_16S.dir, "asv_table_norm_filtered_10000.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_wide, paste0(output_soil_16S.dir, "asv_wide_filtered_10000.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(average_raref_matrix, paste0(output_soil_16S.dir, "average_raref_matrix_allsamples_filtered_10000.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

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

write.table(asv_table_long_plus, paste0(output_soil_ITS.dir, "asv_table_long_plus_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_soil_ITS.dir, "mapping_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table, paste0(output_soil_ITS.dir, "asv_table_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm, paste0(output_soil_ITS.dir, "asv_table_norm_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_wide, paste0(output_soil_ITS.dir, "asv_wide_filtered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(average_raref_matrix, paste0(output_soil_ITS.dir, "average_raref_matrix_soil_1500_filtered.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

