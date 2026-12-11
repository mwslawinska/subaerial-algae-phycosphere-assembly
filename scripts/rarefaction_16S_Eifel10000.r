library(dplyr)       # For data manipulation using functions like select() and filter()
library(phyloseq)    # For creating and manipulating phyloseq objects
library(mirlyn)      # For rarefaction and related functions
library(ggplot2)  
library(unikn)  
library(microViz)

source("paths.R")
# rarefry Eifel 2022 16S dataset
# Load necessary data (preprocessed before)

asv_table <- read.table(paste0(output_Eifel_16S.dir, "asv_table.tsv"), sep = "\t", quote = "", header = T, check.names = F)
bact_taxonomy <- read.table(paste0(output_Eifel_16S.dir, "16S_taxonomy.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T)
mapping4phyloseq_16S_df <- read.table(file = paste0(output_Eifel_16S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(-c("Depth", "RA", "Taxon",  "Counts", "ID", "Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")) %>%
  unique()

mapping4phyloseq_16S_df$SampleID <- as.character(mapping4phyloseq_16S_df$SampleID)

################
# Build phyloseq object
# phyloseq
mapping4phyloseq_16S_df <- mapping4phyloseq_16S_df
rownames(mapping4phyloseq_16S_df) <- mapping4phyloseq_16S_df$SampleID

bact_taxonomy4phyloseq_16S <- bact_taxonomy
rownames(bact_taxonomy4phyloseq_16S) <- bact_taxonomy4phyloseq_16S$ID

bact_taxonomy4phyloseq_16S <- bact_taxonomy4phyloseq_16S %>%
  filter(ID %in% rownames(asv_table)) %>%
  dplyr::select(c("ID", "Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"))

# match the ASVs order
identical(rownames(asv_table), rownames(bact_taxonomy4phyloseq_16S))

idx <- match(rownames(asv_table), rownames(bact_taxonomy4phyloseq_16S))

bact_taxonomy4phyloseq_16S <- bact_taxonomy4phyloseq_16S[idx,]
identical(rownames(asv_table), rownames(bact_taxonomy4phyloseq_16S))

asv_table4phyloseq_16S <- as.matrix(asv_table)
bact_taxonomy4phyloseq_16S <- as.matrix(bact_taxonomy4phyloseq_16S)

# transform to objects suitable for phyloseq
asv_table4phyloseq_16S <- otu_table(asv_table4phyloseq_16S, taxa_are_rows = T)
bact_taxonomy4phyloseq_16S <- tax_table(bact_taxonomy4phyloseq_16S)
mapping4phyloseq_16S_df <- sample_data(mapping4phyloseq_16S_df)

physeq <- phyloseq(asv_table4phyloseq_16S, bact_taxonomy4phyloseq_16S, mapping4phyloseq_16S_df)

###############
# for comparison with Eifel 2022 16S dataset and CAS rarefy to 11000 reads

# rarefaction with mirlyn package
physeq_raref <- mirl(physeq, libsize = 10000, # rarefying depth a little bit below the min. sample depth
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

write.table(average_raref_matrix, paste0(output_Eifel_16S.dir, "average_raref_matrix_10000.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)

rm(physeq_raref)
rm(average_raref_matrix)
rm(physeq)
###############