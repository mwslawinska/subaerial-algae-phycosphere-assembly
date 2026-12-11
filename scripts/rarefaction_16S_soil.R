######################
# Build phyloseq object and rarefy data
# 16S

######################
######################
# Load necessary data (preprocessed before)
asv_table_16S <- read.table(paste0(output_soil_16S.dir, "asv_table.tsv"), sep = "\t", quote = "", header = T, check.names = F)
bact_taxonomy <- read.table(paste0(output_soil_16S.dir, "16S_taxonomy.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T)
mapping4phyloseq_16S_df <- read.table(file = paste0(output_soil_16S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(-c("Depth", "RA", "Taxon", "Domain", "Phylum", "Counts", "ID",
                   "Class","Order","Family", "Genus","Species", "ASV_type", "Exclude")) %>%
  unique()

mapping4phyloseq_16S_df$SampleID <- as.character(mapping4phyloseq_16S_df$SampleID)

# to subset later and decide on the rarefaction depths
minimal_depths <- read.table(paste0(metadata.dir, "minimal_depths.tsv"), sep = "\t", quote = "", header = T, check.names = F)

################
# Build phyloseq object
# phyloseq
mapping4phyloseq_16S <- mapping4phyloseq_16S_df
rownames(mapping4phyloseq_16S) <- mapping4phyloseq_16S$SampleID

bact_taxonomy4phyloseq_16S <- bact_taxonomy
rownames(bact_taxonomy4phyloseq_16S) <- bact_taxonomy4phyloseq_16S$ID

bact_taxonomy4phyloseq_16S <- bact_taxonomy4phyloseq_16S %>%
  filter(ID %in% rownames(asv_table_16S)) %>%
  dplyr::select(c("ID","Domain", "Phylum", "Class", "Order", "Family","Genus", "Species"))

# match the ASVs order
identical(rownames(asv_table_16S), rownames(bact_taxonomy4phyloseq_16S))

idx <- match(rownames(asv_table_16S), rownames(bact_taxonomy4phyloseq_16S))

bact_taxonomy4phyloseq_16S <- bact_taxonomy4phyloseq_16S[idx,]
identical(rownames(asv_table_16S), rownames(bact_taxonomy4phyloseq_16S))

asv_table_16S4phyloseq_16S <- as.matrix(asv_table_16S)
bact_taxonomy4phyloseq_16S <- as.matrix(bact_taxonomy4phyloseq_16S)

# transform to objects suitable for phyloseq
asv_table_16S4phyloseq_16S <- otu_table(asv_table_16S4phyloseq_16S, taxa_are_rows = T)
bact_taxonomy4phyloseq_16S <- tax_table(bact_taxonomy4phyloseq_16S)
mapping4phyloseq_16S <- sample_data(mapping4phyloseq_16S)

physeq <- phyloseq(asv_table_16S4phyloseq_16S, bact_taxonomy4phyloseq_16S, mapping4phyloseq_16S)

###############
# to combine soil and natural Eifel samples for alpha diversity, we'll rarefy to depth of 11000
# rarefaction with mirlyn package
physeq_raref <- mirl(physeq, libsize = 11000, # rarefying depth a little bit below the min. sample depth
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

write.table(average_raref_matrix, paste0(output_soil_16S.dir, "average_raref_matrix_allsamples11000.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

rm(physeq_raref)
rm(average_raref_matrix)
################
# rarefaction with mirlyn package
physeq_raref <- mirl(physeq, libsize = 10000, # rarefying depth a little bit below the min. sample depth
                    rep = 1000, set.seed = 360 # run 1000 iterations
                    ) 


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

write.table(average_raref_matrix, paste0(output_soil_16S.dir, "average_raref_matrix_allsamples.tsv"), sep = "\t", quote = F,
           row.names = T, col.names = T)

rm(physeq_raref)
rm(average_raref_matrix)
