######################
# Load data for ITS analysis and pre-process
# Eifel natural samples

# source("paths.R")

######################
# Import files and pre-process

mapping <- read.table(paste0(metadata.dir, "2024_Eifel_natural_metadata.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") 


metadata <- read.csv(paste0(metadata.dir, "18S_ITS_library1_mapping.csv"), check.names = F) %>%
  dplyr::select(c("SampleID", "Novogene_SampleID_ITS")) %>%
  filter(SampleID != "")

mapping <- left_join(mapping, metadata)
######################
# start with data from library 1
asv_table <- read.table(paste0(data_ITS_l1.dir, "ITS_asv_table.tsv"), header = T, sep = "\t", 
                        check.names = F, quote = "", comment.char = "") %>%
  dplyr::rename("ASV_ID" = "#OTU ID")
rownames(asv_table) <- asv_table$ASV_ID
asv_table <- asv_table %>%
  dplyr::select(-ASV_ID)

# keep only the samples which appear in the mapping
idx <- colnames(asv_table) %in% mapping$Novogene_SampleID_ITS
asv_table <- asv_table[,idx]

# change colnames to the SampleIDs from the mapping
colnames_asv_table <- colnames(asv_table)
temp <- mapping %>%
  filter(Novogene_SampleID_ITS %in% colnames_asv_table)

# match the colnames
idx <- match(colnames_asv_table, temp$Novogene_SampleID_ITS)
temp <- temp[idx,]
identical(temp$Novogene_SampleID_ITS, colnames_asv_table)
new_colnames <- temp$SampleID

colnames(asv_table) <- new_colnames
# filter out rows with row sums = 0 (IDs absent in all samples)
asv_table <- asv_table[rowSums(asv_table) != 0, ] 

# replace NAs with 0
asv_table[is.na(asv_table)] <- 0

# > dim(asv_table)
# [1] 3791   32
######################
# load the taxonomies
taxonomy <- read.table(paste0(data_ITS_l1.dir, "taxonomy.tsv"),
                       sep = "\t", header = T, check.names = F, fill = T) %>%
  dplyr::rename("ID" = "Feature ID") %>%
  mutate(Taxon2 = Taxon) %>%
  dplyr::select(-Confidence) %>%
  separate(Taxon2, c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), ";") %>%
  mutate(Kingdom = gsub("k__", "", Kingdom)) %>%
  mutate(Phylum = gsub("p__", "", Phylum)) %>%
  mutate(Class = gsub("c__", "", Class)) %>%
  mutate(Order = gsub("o__", "", Order)) %>%
  mutate(Family = gsub("f__", "", Family)) %>%
  mutate(Genus = gsub("g__", "", Genus)) %>%
  mutate(Species = gsub("s__", "", Species)) %>%
  mutate_all(na_if, " ") %>%
  mutate_all(na_if, "") 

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
  filter(Kingdom != "Fungi") %>%
  dplyr::select(ID, Taxon, Kingdom) %>%
  unique()

# > dim(temp)
# [1] 404   3
# > unique(temp$Kingdom)
# [1] "Unassigned"    "Metazoa"       "Viridiplantae" "Rhizaria"     
# [5] "Ichthyosporia"
# keep only fungal OTUs 
asv_table_long <- asv_table_long %>% 
  filter(Kingdom == "Fungi") 



#calculate depth
depth_table <- asv_table_long %>%
  group_by(SampleID) %>%
  dplyr::summarise(Depth = sum(Counts)) 

# > dim(depth_table)
# [1] 135  2

######################
# Plot depths
df_depth_plot <- depth_table %>%
  dplyr::select(c(Depth, SampleID)) %>%
  unique()

depth_plot <- ggplot(df_depth_plot, aes(x = Depth)) +
  geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
  scale_x_continuous(breaks = seq(0,160000, 10000), limits = c(0,160000), guide = guide_axis(angle = 45), expand = c(0,0))+
  scale_y_continuous(breaks = seq(0,10,1), limits = c(0,10), expand = c(0,0))+
  main_theme_paper  +
  geom_histogram(data = filter(df_depth_plot, Depth < 1000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")



ggsave(paste0(figuresITS.dir, "depth_plot_Eifel.pdf"), depth_plot, width = full_page_width, height = half_page_width, unit = "mm")


# keep only samples with min. 1000 reads
dim(depth_table) # 32

depth_table <- depth_table %>%
  filter(Depth >= 1000)

dim(depth_table) # 31 

#join the asv, design, depth and bacterial taxonomy tables
asv_table_long_plus <- asv_table_long %>% 
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(mapping) %>%
  left_join(depth_table, relationship = "many-to-many", by = "SampleID") %>% 
  mutate(RA = Counts/Depth) %>% #RA = relative abundance )
  # left_join(taxonomy, relationship = "many-to-many") %>%
  filter(Counts > 0) %>%
  filter(Depth >= 1000) 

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
  dplyr::select(-c("Kingdom", "Phylum", "Class",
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
write.table(asv_table, paste0(output_Eifel_ITS.dir, "asv_table.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm, paste0(output_Eifel_ITS.dir, "asv_table_norm.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_wide, paste0(output_Eifel_ITS.dir, "asv_wide.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus, paste0(output_Eifel_ITS.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(design_table, paste0(output_Eifel_ITS.dir, "design_table.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(taxonomy, paste0(output_Eifel_ITS.dir, "ITS_taxonomy.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_Eifel_ITS.dir, "mapping.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)