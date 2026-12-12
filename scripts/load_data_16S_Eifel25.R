######################
# Load data for 16S analysis, 2025 Eifel samples

# source("paths.R")

######################
# Import files and pre-process
mapping_temp <- read.table(paste0(metadata.dir, "2025_Eifel_metadata.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      mutate(SampleID = as.character(SampleID)) %>%
                      dplyr::rename("Bio_SampleID" = "SampleID")


mapping_16S <- read.table(paste0(metadata.dir, "Eifel2025_mapping_16S.tsv"), header = T, sep = "\t", 
                           check.names = F, quote = "", comment.char = "") %>%
                           left_join(mapping_temp)

######################
asv_table <- read.table(paste0(data16S_Eifel25.dir, "16S_Eifel25_asv_table.tsv"), header = T, sep = "\t", 
                         check.names = F, quote = "", comment.char = "") %>%
  dplyr::rename("ASV_ID" = "#OTU ID")
rownames(asv_table) <- asv_table$ASV_ID
asv_table <- asv_table %>%
  dplyr::select(-ASV_ID)

# keep only the samples which appear in the mapping
idx <- colnames(asv_table) %in% mapping_16S$SampleID_orig
asv_table <- asv_table[,idx]

# rename colnames: SampleID_orig -> SampleID (1_1 etc)
cn <- colnames(asv_table)
map_vec <- mapping_16S$SampleID
names(map_vec) <- mapping_16S$SampleID_orig

new_cn <- unname(map_vec[cn])

# safety checks
stopifnot(!any(is.na(new_cn)))              # every column mapped
stopifnot(!anyDuplicated(new_cn))           # new names unique

colnames(asv_table) <- new_cn


######################
# load the taxonomies
taxonomy <- read.table(paste0(data16S_Eifel25.dir, "taxonomy.tsv"),
                       sep = "\t", header = T, check.names = F, fill = T) %>%
  dplyr::rename("ID" = "Feature ID")%>%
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

# compute the IDs you want to flag using taxonomy (small table)
bad_ids <- taxonomy %>%
  dplyr::filter(
    Domain != "Bacteria" |
      grepl("Mitochondria", Taxon, fixed = TRUE) |
      grepl("Chloroplast",  Taxon, fixed = TRUE)
  ) %>%
  dplyr::pull(ID) %>%
  unique()

# now filter the big long table using only ID (fast)
temp <- asv_table_long %>%
  dplyr::filter(ID %in% bad_ids)

# some Archaea, unassigned and mitochondria and chloroplasts present
# > dim(temp)
# [1] 63960    11
# keep only bacterial ASVs
keep_ids <- taxonomy %>%
  dplyr::filter(
    Domain == "Bacteria" &
      !grepl("Mitochondria", Taxon, fixed = TRUE) &
      !grepl("Chloroplast",  Taxon, fixed = TRUE)
  ) %>%
  dplyr::pull(ID) %>%
  unique()

asv_table_long <- asv_table_long %>%
  dplyr::filter(ID %in% keep_ids)
# > dim(asv_table_long)
# [1] 21078876      11


#calculate depth
depth_table <- asv_table_long %>%
  group_by(SampleID) %>%
  dplyr::summarise(Depth = sum(Counts)) 

dim(depth_table)
# [1] 156   2

######################
# check how the buffer controls are
control_depths <- depth_table %>%
  filter(grepl("H2O", SampleID))

asv_table_H2O_buffer <- asv_table[,(colnames(asv_table) %in% control_depths$SampleID)]

# check how it looks for the OTUs found in water 
temp <- asv_table[(rownames(asv_table) %in% rownames(asv_table_H2O_buffer)),]
tempSums <- rowSums(temp)

H2O_buffferSums <- rowSums(asv_table_H2O_buffer)


# some asvs need to be excluded
t_asv_table <- t(asv_table)
neg <- (rownames(t_asv_table) %in% control_depths$SampleID) # those are teh extraction controls

# run the isContaminant function with default settings
contams <- isContaminant(t_asv_table, 
                         method = "auto", # prevalence will be selected, because only neg is provided (no info about concentration of DNA)
                         neg = neg,
                         threshold= 0.1) # default value

# exclude the ASVs which were classified as contaminations from the further analysis
contams_asvs <- contams %>%
  filter(contaminant == T)

asv_table <- asv_table[!(rownames(asv_table) %in% rownames(contams_asvs)),]
# >  dim(asv_table)
# [1] 135432   154


# get asv_table in the long format
asv_table_long <- asv_table
asv_table_long$ID <- rownames(asv_table)


asv_table_long <- asv_table_long %>% 
  pivot_longer(!ID, names_to = "SampleID", values_to = "Counts") %>%
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(taxonomy, relationship = "many-to-many")

# keep only bacterial ASVs
asv_table_long <- asv_table_long %>% 
  filter(Domain == "Bacteria") 

#calculate depth
depth_table <- asv_table_long %>%
  group_by(SampleID) %>%
  dplyr::summarise(Depth = sum(Counts)) 

# > dim(depth_table)
# [1] 156   2

# exclude water controls 
asv_table_long <- asv_table_long %>% 
  filter(!(SampleID %in% control_depths$SampleID))

asv_table <- asv_table[, !(colnames(asv_table) %in% control_depths$SampleID),]

#calculate depth
depth_table <- asv_table_long %>%
  group_by(SampleID) %>%
  dplyr::summarise(Depth = sum(Counts)) 
######################
# Plot depths
df_depth_plot <- depth_table %>%
  dplyr::select(c(Depth, SampleID)) %>%
  unique()

depth_plot <- ggplot(df_depth_plot, aes(x = Depth)) +
  geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
  scale_x_continuous(breaks = seq(0,200000, 10000), limits = c(0,200000), guide = guide_axis(angle = 45), expand = c(0,0))+
  scale_y_continuous(breaks = seq(0,10,2), limits = c(0,10), expand = c(0,0))+
  main_theme_paper  +
  geom_histogram(data = filter(df_depth_plot, Depth < 10000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")



ggsave(paste0(figures_Eifel25_16S.dir, "depth_plot_Eifel25_16S.pdf"), depth_plot, 
width = full_page_width, height = half_page_width, unit = "mm")


# keep only samples with min.  10000 reads


depth_table <- depth_table %>%
  filter(Depth >= 10000)

dim(depth_table) # 129 

#join the asv, design, depth and bacterial taxonomy tables
asv_table_long_plus <- asv_table_long %>% 
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(mapping) %>%
  left_join(depth_table, relationship = "many-to-many", by = "SampleID") %>% 
  mutate(RA = Counts/Depth) %>% #RA = relative abundance )
  # left_join(taxonomy, relationship = "many-to-many") %>%
  filter(Counts > 0) %>%
  filter(Depth >= 10000) 

######################                             
# filter the asv_table and asv_table_long_plus

#
# for the final analysis
asv_table_long_plus_filtered <- asv_table_long_plus %>%
  unique()

# asv_wide <- asv_table_long_plus_filtered %>%
#   pivot_wider(id_cols = "SampleID", names_from = "ID", 
#               values_from = "RA", values_fill = list(RA = 0)) %>%
#   mutate_all(~ ifelse(is.na(.), 0, .)) # to remove NAs from the table

# ensure only needed cols (saves time/memory)
df <- asv_table_long_plus_filtered[, c("SampleID", "ID", "RA")]

# xtabs builds SampleID x ID with sum for duplicates; 0 for missing
m <- xtabs(RA ~ SampleID + ID, data = df)

# convert to the same "wide table" style as pivot_wider output
asv_wide <- as.data.frame.matrix(m)
asv_wide <- cbind(SampleID = rownames(asv_wide), asv_wide)
rownames(asv_wide) <- NULL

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
write.table(asv_table, paste0(output_Eifel25_16S.dir, "asv_table.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm, paste0(output_Eifel25_16S.dir, "asv_table_norm.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_wide, paste0(output_Eifel25_16S.dir, "asv_wide.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus, paste0(output_Eifel25_16S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(design_table, paste0(output_Eifel25_16S.dir, "design_table.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(taxonomy, paste0(output_Eifel25_16S.dir, "16S_taxonomy.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_Eifel25_16S.dir, "mapping.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)



