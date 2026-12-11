# Load necessary data (preprocessed before)
common_samples <- read.table(paste0(metadata.dir, "common_samples.tsv"),
                             sep = "\t", quote = "", header = T, check.names = F)

asv_table <- read.table(paste0(output_soil_ITS.dir, "asv_table.tsv"), sep = "\t", quote = "", header = T, check.names = F)
ITS_taxonomy <- read.table(paste0(output_soil_ITS.dir, "ITS_taxonomy.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T)
mapping4phyloseq_ITS_df <- read.table(file = paste0(output_soil_ITS.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(-c("Depth", "RA", "Taxon", "Kingdom", "Phylum", "Counts", "ID",
                   "Class","Order","Family", "Genus","Species")) %>%
  unique()

mapping4phyloseq_ITS_df$SampleID <- as.character(mapping4phyloseq_ITS_df$SampleID)

################
# Build phyloseq object
# phyloseq
mapping4phyloseq_ITS_df <- mapping4phyloseq_ITS_df
rownames(mapping4phyloseq_ITS_df) <- mapping4phyloseq_ITS_df$SampleID

ITS_taxonomy4phyloseq_16S <- ITS_taxonomy
rownames(ITS_taxonomy4phyloseq_16S) <- ITS_taxonomy4phyloseq_16S$ID

ITS_taxonomy4phyloseq_16S <- ITS_taxonomy4phyloseq_16S %>%
  filter(ID %in% rownames(asv_table)) %>%
  dplyr::select(c("ID","Kingdom", "Phylum", "Class", "Order", "Family","Genus", "Species"))

# match the ASVs order
identical(rownames(asv_table), rownames(ITS_taxonomy4phyloseq_16S))

idx <- match(rownames(asv_table), rownames(ITS_taxonomy4phyloseq_16S))

ITS_taxonomy4phyloseq_16S <- ITS_taxonomy4phyloseq_16S[idx,]
identical(rownames(asv_table), rownames(ITS_taxonomy4phyloseq_16S))

asv_table4phyloseq_16S <- as.matrix(asv_table)
ITS_taxonomy4phyloseq_16S <- as.matrix(ITS_taxonomy4phyloseq_16S)

# transform to objects suitable for phyloseq
asv_table4phyloseq_16S <- otu_table(asv_table4phyloseq_16S, taxa_are_rows = T)
ITS_taxonomy4phyloseq_16S <- tax_table(ITS_taxonomy4phyloseq_16S)
mapping4phyloseq_ITS_df <- sample_data(mapping4phyloseq_ITS_df)

physeq <- phyloseq(asv_table4phyloseq_16S, ITS_taxonomy4phyloseq_16S, mapping4phyloseq_ITS_df)


# to get an idea how much diversity we capture at each rarefaction depth
# physeq4rarecurve <- rarefy_whole_rep(physeq, rep = 25)
# physeq_rarecurve <- mirlyn::rarecurve(physeq4rarecurve, sample = "SampleID")

# physeq_rarecurve <- physeq_rarecurve +
#   geom_vline(xintercept = 1500, color = "lightblue", linewidth=1.5) +
#   geom_vline(xintercept = 11000, color = "blue", linewidth=1.5) +
#   geom_vline(xintercept = 19000, color = "navy", linewidth=1.5)

# physeq_rarecurve
# ggsave(file = paste0(figuresITS.dir, "rarecurve_plot_ITS_soil.pdf"), width = 24, height = 12)


###############
# for combining with  the Eifel site and the Eifel river rock
physeq_subset <- ps_filter(physeq, Treatment == "Input CAS")


# rarefaction with mirlyn package
physeq_raref <- mirl(physeq_subset, libsize = 11000, # rarefying depth a little bit below the min. sample depth
                     rep = 1000, set.seed = 360)

################
# calculate the mean of the matrices and save
# convert the list of matrices from the phyloseq object (rarefied asv_tables) to a single combined matrix
raref_matrix <- mirlyn:::repotu_df(physeq_raref) 
# Extract the sample names without iteration numbers
sample_names <- colnames(raref_matrix)
sample_base_names <- sub("^[0-9]+-", "", sample_names)

# Calculate the average for each unique sample base name
average_raref_matrix <- sapply(unique(sample_base_names), function(base_name) {
  # Find columns that match the current base name
  matching_columns <- raref_matrix[, sample_base_names == base_name]
  
  # Calculate the row means for these columns
  rowMeans(matching_columns)
})

# Convert the result back to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)

# Assign row and column names
rownames(average_raref_matrix) <- rownames(average_raref_matrix)
colnames(average_raref_matrix) <- unique(sample_base_names)

write.table(average_raref_matrix, paste0(output_soil_ITS.dir, "average_raref_matrix_input_11000.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

rm(physeq_raref)
rm(average_raref_matrix)

################
# for combining CAS input with the Eifel site only
# rarefaction with mirlyn package
physeq_raref <- mirl(physeq_subset, libsize = 19000, # rarefying depth a little bit below the min. sample depth
                     rep = 1000, set.seed = 360) # run 1000 iterations


################
# calculate the mean of the matrices and save
# convert the list of matrices from the phyloseq object (rarefied asv_tables) to a single combined matrix
raref_matrix <- mirlyn:::repotu_df(physeq_raref) 
# Extract the sample names without iteration numbers
sample_names <- colnames(raref_matrix)
sample_base_names <- sub("^[0-9]+-", "", sample_names)

# Calculate the average for each unique sample base name
average_raref_matrix <- sapply(unique(sample_base_names), function(base_name) {
  # Find columns that match the current base name
  matching_columns <- raref_matrix[, sample_base_names == base_name]
  
  # Calculate the row means for these columns
  rowMeans(matching_columns)
})

# Convert the result back to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)

# Assign row and column names
rownames(average_raref_matrix) <- rownames(average_raref_matrix)
colnames(average_raref_matrix) <- unique(sample_base_names)

write.table(average_raref_matrix, paste0(output_soil_ITS.dir, "average_raref_matrix_input_19000.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

rm(physeq_raref)
rm(average_raref_matrix)

################
# for analysing the soil experiment
# rarefaction with mirlyn package
physeq_raref <- mirl(physeq, libsize = 1500, # rarefying depth a little bit below the min. sample depth
                     rep = 1000, set.seed = 360)


################
# calculate the mean of the matrices and save
# convert the list of matrices from the phyloseq object (rarefied asv_tables) to a single combined matrix
raref_matrix <- mirlyn:::repotu_df(physeq_raref) 
# Extract the sample names without iteration numbers
sample_names <- colnames(raref_matrix)
sample_base_names <- sub("^[0-9]+-", "", sample_names)

# Calculate the average for each unique sample base name
average_raref_matrix <- sapply(unique(sample_base_names), function(base_name) {
  # Find columns that match the current base name
  matching_columns <- raref_matrix[, sample_base_names == base_name]
  
  # Calculate the row means for these columns
  rowMeans(matching_columns)
})

# Convert the result back to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)

# Assign row and column names
rownames(average_raref_matrix) <- rownames(average_raref_matrix)
colnames(average_raref_matrix) <- unique(sample_base_names)

write.table(average_raref_matrix, paste0(output_soil_ITS.dir, "average_raref_matrix_soil_1500.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

rm(physeq_raref)
rm(average_raref_matrix)