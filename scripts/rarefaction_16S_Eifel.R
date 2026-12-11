######################
# Build phyloseq object and rarefy data
# 16S

# source("paths.R")

######################
######################
# Load necessary data (preprocessed before)
common_samples <- read.table(paste0(metadata.dir, "common_samples.tsv"),
                             sep = "\t", quote = "", header = T, check.names = F)

asv_table_16S <- read.table(paste0(output_Eifel_16S.dir, "asv_table.tsv"), sep = "\t", quote = "", header = T, check.names = F)
bact_taxonomy <- read.table(paste0(output_Eifel_16S.dir, "16S_taxonomy.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T)
mapping4phyloseq_16S_df <- read.table(file = paste0(output_Eifel_16S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(-c("Depth", "RA", "Taxon", "Domain", "Phylum", "Counts", "ID",
                   "Class","Order","Family", "Genus","Species")) %>%
  unique()

mapping4phyloseq_16S_df$SampleID <- as.character(mapping4phyloseq_16S_df$SampleID)

# to decide on the rarefaction depths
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

################
# min. depth - 11578

# all samples
# check to which depth you should rarefy
# physeq4rarecurve <- rarefy_whole_rep(physeq, rep = 25)
# physeq_rarecurve <- mirlyn::rarecurve(physeq4rarecurve, sample = "SampleID")
# 
# physeq_rarecurve <- physeq_rarecurve +
#   geom_vline(xintercept = 11000, color = "blue", linewidth=1.5)
# 
# physeq_rarecurve
# ggsave(file = paste0(figures16S.dir, "rarecurve_plot_11000.pdf"), width = 24, height = 12)

################
# rarefaction with mirlyn package
physeq_raref <- mirl(physeq, libsize = 11000, # rarefying depth a little bit below the min. sample depth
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

write.table(average_raref_matrix, paste0(output_Eifel_16S.dir, "average_raref_matrix_allsamples.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

rm(physeq_raref)
rm(average_raref_matrix)
################
################
# For common samples only
################

idx <- colnames(asv_table_16S) %in% common_samples$SampleID
asv_table_16S <-  asv_table_16S[,idx]

idx <- bact_taxonomy$ID %in% rownames(asv_table_16S)
bact_taxonomy <- bact_taxonomy[idx,]

mapping4phyloseq_16S_df <- mapping4phyloseq_16S_df %>%
  filter(SampleID %in% common_samples$SampleID)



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

################
# min. depth - 11991

# # all samples
# # check to which depth you should rarefy
# physeq4rarecurve <- rarefy_whole_rep(physeq, rep = 25)
# physeq_rarecurve <- mirlyn::rarecurve(physeq4rarecurve, sample = "SampleID")
# 
# physeq_rarecurve <- physeq_rarecurve +
#   geom_vline(xintercept = 11000, color = "blue", linewidth=1.5)
# 
# physeq_rarecurve
# ggsave(file = paste0(figures16S.dir, "rarecurve_plot_commonsamples.pdf"), width = 24, height = 12)

################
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

write.table(average_raref_matrix, paste0(output_Eifel_16S.dir, "average_raref_matrix_commonsamples.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

rm(physeq_raref)
rm(average_raref_matrix)