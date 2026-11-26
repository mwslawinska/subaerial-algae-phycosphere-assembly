######################
# Load data for 16S analysis and pre-process
# library 1 - most samples
# library 2 - some samples that failed in 1

# source("paths.R")

######################
# Import files and pre-process

mapping1 <- read.table(paste0(metadata.dir, "2024_soil_Eifel_samples_metadata_library1.tsv"), header = T, sep = "\t", 
                       check.names = F, quote = "", comment.char = "") %>%
  dplyr::rename("Algae_ID" = "Treatment") %>%
  dplyr::select(-BoxID) %>%
  mutate(
    Soil_layer = ifelse(Soil_layer == "bulk", "bulk soil", Soil_layer),
    Algae_ID = ifelse(Soil_layer == "bulk soil", "input", Algae_ID))

mapping2 <- read.table(paste0(metadata.dir, "2024_soil_Eifel_samples_metadata_library2.tsv"), header = T, sep = "\t", 
                       check.names = F, quote = "", comment.char = "") %>%
  dplyr::rename("Algae_ID" = "Treatment") %>%
  dplyr::select(-Notes) %>%
  mutate(Algae_ID = ifelse(Soil_layer == "bulk soil", "input", Algae_ID))

idx <- match(colnames(mapping1), colnames(mapping2))
mapping2 <- mapping2[,idx]
mapping <- rbind(mapping1, mapping2)

mapping <- mapping %>%
mutate(
    # Clean Algae_ID to get numeric/algae code
    Algae_number = Algae_ID %>%
      gsub("MEL\\s*", "", .) %>%          # remove 'MEL' prefix and following spaces
      gsub("\\s*B\\s*$", "", .) %>%       # remove trailing 'B' and spaces around it
      gsub("CC-", "", .) %>%       # TRIM CC-
      trimws()) %>%                           # trim remaining whitespace
mutate(
    # Handle special unplanted cases
    Algae_number = case_when(
      Algae_number == "unplanted" & Light == "dark" ~ "D",
      Algae_number == "unplanted" & Light == "day/night" ~ "L",
      TRUE ~ Algae_number
    )
  )
algae_taxonomy <- read.csv(paste0(metadata.dir, "2024_soil_Eifelalgae_algae_metadata.csv"), header = T) 

mapping <- left_join(mapping, algae_taxonomy) %>% 
  dplyr::mutate(Treatment_layer = paste(Treatment, Soil_layer, sep = ", "))

# We exclude input 1-6 samples, because they come from the day with the power outage and couldn't be frozen properly
# "CAS_21025_1h", "CAS_21025_2h", "CAS_21025_6h" were additional samples to check if storage on the bench influences the community structure
mapping <- mapping %>%
  filter(!(SampleID %in% c("input_1_d0_tr1", "input_1_d0_tr2", "input_1_d0_tr3",
                           "input_2_d0_tr1", "input_2_d0_tr2", "input_2_d0_tr3",
                           "input_3_d0_tr1", "input_3_d0_tr2", "input_3_d0_tr3",
                           "input_1_d0", "input_2_d0", "input_3_d0", "input_4_d0", "input_5_d0", "input_6_d0",
                           "CAS_21025_1h", "CAS_21025_2h", "CAS_21025_6h"
  )))
######################
# start with data from library 1
asv_table1 <- read.table(paste0(data_16S_l1.dir, "16S_library1_asv_table.tsv"), header = T, sep = "\t", 
                        check.names = F, quote = "", comment.char = "") %>%
  dplyr::rename("ASV_ID" = "#OTU ID")
rownames(asv_table1) <- asv_table1$ASV_ID
asv_table1 <- asv_table1 %>%
  dplyr::select(-ASV_ID)

# keep only the samples which appear in the mapping
idx <- colnames(asv_table1) %in% mapping$SampleID
asv_table1 <- asv_table1[,idx]


# filter out rows with row sums = 0 (IDs absent in all samples)
asv_table1 <- asv_table1[rowSums(asv_table1) != 0, ] # 10430 rows kept


######################
# data from library 2
asv_table2 <- read.table(paste0(data_16S_l2.dir, "16S_library2_asv_table.tsv"), header = T, sep = "\t", 
                         check.names = F, quote = "", comment.char = "") %>%
  dplyr::rename("ASV_ID" = "#OTU ID")
rownames(asv_table2) <- asv_table2$ASV_ID
asv_table2 <- asv_table2 %>%
  dplyr::select(-ASV_ID)

# keep only the samples which appear in the mapping
idx <- colnames(asv_table2) %in% mapping$SampleID
asv_table2 <- asv_table2[,idx]


# filter out rows with row sums = 0 (IDs absent in all samples)
asv_table2 <- asv_table2[rowSums(asv_table2) != 0, ] # 3489 rows kept


######################
# Combine the 2 matrices
# Convert the matrices to data frames
df1 <- as.data.frame(asv_table1)
df2 <- as.data.frame(asv_table2)

# Add row names as a column for joining
df1$ASV_ID <- rownames(df1)
df2$ASV_ID <- rownames(df2)

# Perform a full join on the ASV_ID column
combined_df <- full_join(df1, df2, by = "ASV_ID")

# Sum the columns with the same name (only if the sample (column) is in both tables)
for (col in names(df1)) {
  if (col != "ASV_ID" && col %in% names(df2)) {
    combined_df[[col]] <- rowSums(combined_df[, c(paste0(col, ".x"), paste0(col, ".y"))], na.rm = TRUE)
  }
}

# Remove the suffix columns
combined_df <- combined_df[, !grepl("\\.x$|\\.y$", names(combined_df))]

# Remove the ASV_ID column and set the row names
asv_table <- combined_df
rownames(asv_table) <- asv_table$ASV_ID
asv_table <- asv_table %>%
  dplyr::select(-ASV_ID)

# replace NAs with 0
asv_table[is.na(asv_table)] <- 0


######################
# load the taxonomies
taxonomy1 <- read.table(paste0(data_16S_l1.dir, "taxonomy.tsv"),
                        sep = "\t", header = T, check.names = F, fill = T) %>%
  dplyr::rename("ID" = "Feature ID")

taxonomy2 <- read.table(paste0(data_16S_l2.dir, "taxonomy.tsv"),
                        sep = "\t", header = T, check.names = F, fill = T) %>%
  dplyr::rename("ID" = "Feature ID")

taxonomy <- full_join(taxonomy1, taxonomy2) %>%
  mutate(Taxon2 = Taxon) %>%
  dplyr::select(-Confidence) %>%
  separate(Taxon2, c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"), ";") %>%
  mutate(Domain = gsub("d__", "", Domain)) %>%
  mutate(Phylum = gsub("p__", "", Phylum)) %>%
  mutate(Class = gsub("c__", "", Class)) %>%
  mutate(Order = gsub("o__", "", Order)) %>%
  mutate(Family = gsub("f__", "", Family)) %>%
  mutate(Genus = gsub("g__", "", Genus)) %>%
  mutate(Species = gsub("s__", "", Species)) %>%
  mutate_all(na_if, " ") %>%
  mutate_all(na_if, "") %>%
  unique()

######################
# Pre-process
# get asv_table in the long format
asv_table_long <- asv_table
asv_table_long$ID <- rownames(asv_table)


asv_table_long <- asv_table_long %>% 
  pivot_longer(!ID, names_to = "SampleID", values_to = "Counts") %>%
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(taxonomy, relationship = "many-to-many")

temp <- asv_table_long %>%
  filter(Domain != "Bacteria" | grepl("Mitochondria", Taxon) | grepl("Chloroplast", Taxon))
temp <- temp %>%
filter(Counts > 0)
# > dim(temp)
# [1] 34 11
# > max(temp$Counts)
# [1] 37
# some Archaea, unassigned and mitochondria and chloroplasts present

# keep only bacterial ASVs
asv_table_long <- asv_table_long %>% 
  filter(Domain == "Bacteria" & !grepl("Mitochondria", Taxon) & !grepl("Chloroplast", Taxon)) 



#calculate depth
depth_table <- asv_table_long %>%
  group_by(SampleID) %>%
  dplyr::summarise(Depth = sum(Counts)) 

dim(depth_table)

# > dim(depth_table)
# [1] 284   2
######################
# Plot depths
df_depth_plot <- depth_table %>%
  dplyr::select(c(Depth, SampleID)) %>%
  unique()

depth_plot <- ggplot(df_depth_plot, aes(x = Depth)) +
  geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
  scale_x_continuous(breaks = seq(0,50000, 5000), limits = c(0,50000), guide = guide_axis(angle = 45), expand = c(0,0))+
  scale_y_continuous(breaks = seq(0,18,2), limits = c(0,18), expand = c(0,0))+
  main_theme_paper  +
  geom_histogram(data = filter(df_depth_plot, Depth < 7200), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")


ggsave(paste0(figures16S.dir, "depth_plot_pre_soil_7k.pdf"), depth_plot, width = full_page_width, height = half_page_width, unit = "mm")


# keep only samples with min. 7200 reads
dim(depth_table) # 284

depth_table <- depth_table %>%
  filter(Depth >= 7200)

dim(depth_table) # 250 

#join the asv, design, depth and bacterial taxonomy tables
asv_table_long_plus <- asv_table_long %>% 
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(mapping) %>%
  left_join(depth_table, relationship = "many-to-many", by = "SampleID") %>% 
  mutate(RA = Counts/Depth) %>% #RA = relative abundance )
  # left_join(taxonomy, relationship = "many-to-many") %>%
  filter(Counts > 0) %>%
  filter(Depth >= 7200) 

######################                             
# filter the asv_table and asv_table_long_plus

#
# for the final analysis
asv_table_long_plus_filtered <- asv_table_long_plus %>%
  unique()

asv_wide <- asv_table_long_plus_filtered %>%
  pivot_wider(id_cols = "SampleID", names_from = "ID", 
              values_from = "RA", values_fill = list(RA = 0)) %>%
  mutate_all(~ ifelse(is.na(.), 0, .)) # to remove NAs from the table


######################
# prepare the data for the heatmap
# only the samples in the asv_table_long_plus_filtered
idx <- which(colnames(asv_table) %in% asv_table_long_plus_filtered$SampleID)
asv_table <- asv_table[,idx]

# exclude ASVs not belonging to bacteria
idx <- which(rownames(asv_table) %in% asv_table_long_plus_filtered$ID)
asv_table <- asv_table[idx,]

# normalize asv_table
asv_table_norm <- apply(asv_table, 2, function(x) x/sum(x))

# design
design_table <- asv_table_long_plus %>%
  dplyr::select(-c("Domain", "Phylum", "Class",
                   "Order", "Family", "Genus", "Species",
                   "ID", "Counts", "RA")) %>%
  unique()

# check if the asv_table and asv_table_norm colnames are identically ordered
identical(colnames(asv_table), colnames(asv_table_norm))

# match the order of samples 
idx <- match(colnames(asv_table), design_table$SampleID)

design_table <- design_table[idx,]

identical(colnames(asv_table), design_table$SampleID)

# in the taxonomy, keep only tie ASVs which are in the dataset
taxonomy <- taxonomy %>%
  filter(ID %in% asv_table_long_plus$ID)

######################
# save the intermediate files
write.table(asv_table, paste0(output_soil_16S.dir, "pre_asv_table_7200.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm, paste0(output_soil_16S.dir, "pre_asv_table_norm_7200.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_wide, paste0(output_soil_16S.dir, "pre_asv_wide_7200.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus, paste0(output_soil_16S.dir, "pre_asv_table_long_plus_7200.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(design_table, paste0(output_soil_16S.dir, "pre_design_table_7200.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(taxonomy, paste0(output_soil_16S.dir, "pre_16S_taxonomy_7200.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_soil_16S.dir, "pre_mapping_7200.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
