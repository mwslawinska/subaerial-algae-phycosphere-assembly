######################
# Mantel tests for phylogenetic distance vs. community distance
# soil 16S, soil ITS, flask 16S
######################

# Build the tree based on taxonomy
# Taxonomy:
# Chlorophyta: Chlorophyceae (CC1690, MEL1030B), Trebouxiophyceae (MEL1108B), Ulvophyceae (MEL1032B, MEL1033B)
# Streptophyta: Klebsormidiophyceae (MEL1122B), Zygnematophyceae (MEL1126B, MEL1127B, MEL1134B)


tree <- read.tree(text = "
(((CC1690,MEL1030B), MEL1108B,
  (MEL1032B,MEL1033B)),
 (MEL1122B,(MEL1126B,(MEL1127B,MEL1134B))));
")

# from NCBI taxonomy
# tree <- read.tree(text = "(((MEL1126B:4,(MEL1127B:4,MEL1134B:4)Desmidiaceae:4)Zygnematophyceae:4,MEL1122B:4)Streptophyta:4,(MEL1108B:4,(MEL1032B:4,MEL1033B:4)Ulotrichales:4,(CC1690:4,MEL1030B:4)Chlamydomonadaceae:4)Chlorophyta:4):4;")

tree$tip.label <- trimws(tree$tip.label)

tree <- compute.brlen(tree, method = "Grafen")

# Optional 
tree <- chronos(tree, lambda = 1)

phylo_dist <- cophenetic(tree)

# Define mantel function
run_mantel <- function(bc_dist, phylo_dist, mapping, permutations = 9999) {
  
  # reorder phylogenetic distance
  phylo_re <- phylo_dist[mapping$tree_name, mapping$tree_name]
  rownames(phylo_re) <- mapping$bc_name
  colnames(phylo_re) <- mapping$bc_name
  
  # subset Bray–Curtis
  bc_re <- as.dist(as.matrix(bc_dist)[mapping$bc_name, mapping$bc_name])
  set.seed(10)
  list(
    pearson = mantel(as.dist(phylo_re), bc_re,
                     method = "pearson",
                     permutations = permutations),
    spearman = mantel(as.dist(phylo_re), bc_re,
                      method = "spearman",
                      permutations = permutations)
  )
}

# Soil sample mapping
mapping_surface <- data.frame(
  tree_name = c("CC1690","MEL1030B","MEL1032B","MEL1033B","MEL1108B",
                "MEL1122B","MEL1126B","MEL1127B","MEL1134B"),
  bc_name = c("1690_surface","1030_surface","1032_surface","1033_surface",
              "1108_surface","1122_surface","1126_surface","1127_surface","1134_surface")
)

# Flask sample mapping
# For consistency, we use the same tree names as in the soil experiment, but the bc_names are different to reflect the flask samples 
# (MEL1121B culture is identical to MEL1122B in the soil experiment, but we used MEL1121B for the flask experiment)
mapping_flask <- data.frame(
  tree_name = c("CC1690","MEL1030B","MEL1032B","MEL1033B","MEL1108B",
                "MEL1122B","MEL1126B","MEL1127B","MEL1134B"),
  bc_name = c("1690","1030","1032","1033",
              "1108","1121","1126","1127","1134")
)

# Load data and run Mantel tests
# Soil 16S


# rarefied matrix
average_raref_matrix <- read.table(paste0(output_soil_16S.dir, "average_raref_matrix_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)


# mapping_filtered
mapping_filtered4phyloseq_16S <- read.table(file = paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping_filtered4phyloseq_16S$SampleID <- as.character(mapping_filtered4phyloseq_16S$SampleID)

extended_sample_data <- mapping_filtered4phyloseq_16S %>%
  mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"),
  Group = paste(Algae_number, Soil_layer, sep = "_"))

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]

######################
# average dendrogram

# --- 1 Group ASV matrix (mean within Group) ---
gp_mat <- create_grouped_matrix(
  asv_matrix = average_raref_matrix,
  metadata   = extended_sample_data,
  sample_col = "SampleID",
  group_col  = "Group",
  group_order = "metadata"  # or "alphabetical" or "custom"
)


# now calculate Bray-Curtis on transposed grouped matrix
bc_dmat_grouped <- vegan::vegdist(t(gp_mat), method = "bray")

# Subset BC distance to only algae samples
bc_algae_samples <- mapping_surface$bc_name
bc_soil_16S <- as.dist(as.matrix(bc_dmat_grouped)[bc_algae_samples, bc_algae_samples])

mantel_soil_16S <- run_mantel(
  bc_dist = bc_soil_16S,
  phylo_dist = phylo_dist,
  mapping = mapping_surface
)

mantel_soil_16S$pearson
mantel_soil_16S$spearman

# Soil ITS
# ITS
# Load necessary data (preprocessed before)

# rarefied matrix
average_raref_matrix <- read.table(paste0(output_soil_ITS.dir, "average_raref_matrix_soil_1500_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)


# mapping_filtered
mapping_filtered4phyloseq_ITS <- read.table(file = paste0(output_soil_ITS.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping_filtered4phyloseq_ITS$SampleID <- as.character(mapping_filtered4phyloseq_ITS$SampleID)

extended_sample_data <- mapping_filtered4phyloseq_ITS %>%
  mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"),
  Group = paste(Algae_number, Soil_layer, sep = "_"))

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]

######################
# average dendrogram

# --- 1 Group ASV matrix (mean within Group) ---
gp_mat <- create_grouped_matrix(
  asv_matrix = average_raref_matrix,
  metadata   = extended_sample_data,
  sample_col = "SampleID",
  group_col  = "Group",
  group_order = "metadata"  # or "alphabetical" or "custom"
)

# now calculate Bray-Curtis on transposed grouped matrix
bc_dmat_grouped <- vegan::vegdist(t(gp_mat), method = "bray")

# Subset BC distance to only algae samples
bc_algae_samples <- mapping_surface$bc_name
bc_soil_ITS <- as.dist(as.matrix(bc_dmat_grouped)[bc_algae_samples, bc_algae_samples])

mantel_soil_ITS <- run_mantel(
  bc_dist = bc_soil_ITS,
  phylo_dist = phylo_dist,
  mapping = mapping_surface
)

mantel_soil_ITS$pearson
mantel_soil_ITS$spearman

# Flask 16S
average_raref_matrix <- read.table(paste0(output_flask_16S.dir, "average_raref_matrix_flask.tsv"), sep = "\t", quote = "", header = T, check.names = F)
# Convert to a matrix
average_raref_matrix <- as.matrix(average_raref_matrix)


# mapping
mapping4phyloseq_16S <- read.table(file = paste0(output_flask_16S.dir, "mapping_flask.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping4phyloseq_16S$SampleID <- as.character(mapping4phyloseq_16S$SampleID)

extended_sample_data <- mapping4phyloseq_16S %>%
  filter(SampleID %in% colnames(average_raref_matrix)) %>%
  mutate(Alga_presence = ifelse(Treatment %in% c("Input CAS-derived bacteria", "No alga control"), "No alga", "Alga"),
  Algae_group = ifelse(Treatment == "No alga control", "No alga control", Algae_group),
  Timepoint = gsub("d", "day ", timepoint)) %>%
  filter(Treatment != "Input CAS-derived bacteria")  %>%
  mutate(Group = paste(Algae_number, sep = "_"))

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]

gp_mat <- create_grouped_matrix(
  asv_matrix = average_raref_matrix,
  metadata   = extended_sample_data,
  sample_col = "SampleID",
  group_col  = "Group",
  group_order = "metadata"  # or "alphabetical" or "custom"
)

# now calculate Bray-Curtis on transposed grouped matrix
bc_dmat_grouped <- vegan::vegdist(t(gp_mat), method = "bray")
# Subset BC distance to only algae samples
bc_algae_samples <- mapping_flask$bc_name
bc_flask_16S <- as.dist(as.matrix(bc_dmat_grouped)[bc_algae_samples, bc_algae_samples])


mantel_flask_16S <- run_mantel(
  bc_dist = bc_flask_16S,
  phylo_dist = phylo_dist,
  mapping = mapping_flask
)

mantel_flask_16S$pearson
mantel_flask_16S$spearman

# Combine results into a data frame
mantel_to_df <- function(mantel_obj,
                         dataset,
                         community,
                         correlation) {
  
  data.frame(
    Dataset      = dataset,
    Community    = community,
    Correlation  = correlation,
    Mantel_r     = unname(mantel_obj$statistic),
    P_value      = mantel_obj$signif,
    Permutations = mantel_obj$permutations,
    stringsAsFactors = FALSE
  )
}

mantel_results <- bind_rows(
  mantel_to_df(mantel_soil_16S$pearson,
               dataset   = "Soil",
               community = "Bacterial (16S)",
               correlation = "Pearson"),
  
  mantel_to_df(mantel_soil_16S$spearman,
               dataset   = "Soil",
               community = "Bacterial (16S)",
               correlation = "Spearman"),
  mantel_to_df(mantel_soil_ITS$pearson,
               dataset   = "Soil",
               community = "Fungal (ITS)",
               correlation = "Pearson"),
  
  mantel_to_df(mantel_soil_ITS$spearman,
               dataset   = "Soil",
               community = "Fungal (ITS)",
               correlation = "Spearman"),
  
  mantel_to_df(mantel_flask_16S$pearson,
               dataset   = "Liquid medium (flask)",
               community = "Bacterial (16S)",
               correlation = "Pearson"),
  
  mantel_to_df(mantel_flask_16S$spearman,
               dataset   = "Liquid medium (flask)",
               community = "Bacterial (16S)",
               correlation = "Spearman")
)

write.table(mantel_results, paste0(output.dir, "mantel_results.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

