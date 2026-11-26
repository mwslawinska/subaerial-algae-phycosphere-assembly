######################
# Load data for ITS analysis and pre-process
# 2025 Eifel samples
# source("paths.R")

######################
# Import files and pre-process

mapping <- read.table(paste0(metadata.dir, "2025_Eifel_metadata.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      mutate(SampleID = as.character(SampleID))


metadata <- read.table(paste0(metadata.dir, "18S_ITS_Eifel2025_mapping.tsv"), header = T, sep = "\t", 
                       check.names = F, quote = '', comment.char = "") %>%
                      mutate(SampleID = as.character(SampleID))%>%
  dplyr::select(c("SampleID", "Novogene_Sample_ID", "PlateID")) %>%
  filter(SampleID != "")

mappingITS <- read.table(paste0(metadata.dir, "Eifel2025_mapping_ITS.tsv"), header = T, sep = "\t", 
                           check.names = F, quote = "", comment.char = "") 

# Extract H2O samples from metadata
h2o_samples <- metadata %>% filter(grepl("H2O", SampleID))
# Prepare H2O samples: add missing columns as NA
missing_cols <- setdiff(colnames(mapping), colnames(h2o_samples))
for(col in missing_cols) {
  h2o_samples[[col]] <- NA
}

mapping <- mapping %>%
left_join(metadata)  %>%
rbind(h2o_samples) %>%
dplyr::rename("Bio_SampleID" = "SampleID") %>%
filter(grepl("ITS", Novogene_Sample_ID)) %>%
left_join(mappingITS %>% dplyr::select(BioID, SampleID, Novogene_Sample_ID))

######################
# start with data from library 1
asv_table <- read.table(paste0(dataITS_Eifel25.dir, "ITS_Eifel25_asv_table.tsv"), header = T, sep = "\t", 
                        check.names = F, quote = "", comment.char = "") %>%
  dplyr::rename("ASV_ID" = "#OTU ID")
rownames(asv_table) <- asv_table$ASV_ID
asv_table <- asv_table %>%
  dplyr::select(-ASV_ID)

colnames(asv_table) <- sub("\\..*", "", colnames(asv_table))

# keep only the samples which appear in the mapping
idx <- colnames(asv_table) %in% mapping$Novogene_Sample_ID
asv_table <- asv_table[,idx]

# change colnames to the SampleIDs from the mapping
colnames_asv_table <- colnames(asv_table)
temp <- mapping %>%
  filter(Novogene_Sample_ID %in% colnames_asv_table)

# match the colnames
idx <- match(colnames_asv_table, temp$Novogene_Sample_ID)
temp <- temp[idx,]
identical(temp$Novogene_Sample_ID, colnames_asv_table)
new_colnames <- temp$SampleID

colnames(asv_table) <- new_colnames



# filter out rows with row sums = 0 (IDs absent in all samples)
asv_table <- asv_table[rowSums(asv_table) != 0, ] 

# replace NAs with 0
asv_table[is.na(asv_table)] <- 0

dim(asv_table)
# [1] 8307  108
######################
# load the taxonomies
taxonomy <- read.table(paste0(dataITS_Eifel25.dir, "taxonomy.tsv"),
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


depth_table <- asv_table_long %>%
  group_by(SampleID) %>%
  dplyr::summarise(Depth = sum(Counts)) 

temp <- depth_table %>%
  left_join(mapping)
dim(depth_table)
# [1] 108   2
######################
# check how the buffer controls are
controls <- mapping %>%
filter(grepl("H2O", SampleID))
control_depths <- depth_table %>%
  filter(grepl("H2O", SampleID))

asv_table_H2O_buffer <- asv_table[,(colnames(asv_table) %in% control_depths$SampleID)]
asv_table_H2O_buffer <- asv_table_H2O_buffer[rowSums(asv_table_H2O_buffer) > 0, ] # keep only those ASVs which are present in at least one of the H2O samples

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
dim(asv_table)
# [1] 8303  108
# get asv_table in the long format
asv_table_long <- asv_table
asv_table_long$ID <- rownames(asv_table)


asv_table_long <- asv_table_long %>% 
  pivot_longer(!ID, names_to = "SampleID", values_to = "Counts") %>%
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(taxonomy, relationship = "many-to-many")


depth_table <- asv_table_long %>%
  group_by(SampleID) %>%
  dplyr::summarise(Depth = sum(Counts)) 

temp <- depth_table %>%
  left_join(mapping)
dim(depth_table)
# [1] 108   2
# filter to keep only Fungi
unique(asv_table_long$Kingdom)
# [1] "Viridiplantae" "Fungi"         "Unassigned"    "Rhizaria"     
# [5] "Ichthyosporia" "Alveolata"     "Heterolobosa"

# filter to keep only Archaeplastida
taxonomy <- taxonomy %>%
  filter(Kingdom == "Fungi")

asv_table <- asv_table[rownames(asv_table) %in% taxonomy$ID,]

asv_table_long <- asv_table_long %>%
  filter(ID %in% taxonomy$ID)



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
  scale_x_continuous(breaks = seq(0,220000, 5000), limits = c(0,220000), guide = guide_axis(angle = 45), expand = c(0,0))+
  scale_y_continuous(breaks = seq(0,15,1), limits = c(0,15), expand = c(0,0))+
  main_theme_paper  +
  geom_histogram(data = filter(df_depth_plot, Depth < 10000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")

ggsave(
  filename = paste0(figures_Eifel25_ITS.dir, "depth_plot_Eifel25_ITS.pdf"),
  plot = depth_plot,
  width = full_page_width, height = half_page_width, unit = "mm"
)

depth_table <- depth_table %>%
  filter(Depth >= 10000)

dim(depth_table) 

######################                             
# filter the asv_table and asv_table_long_plus
#
# for the final analysis
asv_table_long_plus_filtered <- asv_table_long %>%
  ungroup() %>%
  left_join(depth_table) %>%
  left_join(mapping) %>%
  filter(Depth >= 10000) %>%
  unique() %>%
  mutate(RA = Counts/Depth)

asv_wide <- asv_table_long_plus_filtered %>%
  pivot_wider(id_cols = "SampleID", names_from = "ID", 
              values_from = "RA", values_fill = list(RA = 0)) %>%
  mutate_all(~ ifelse(is.na(.), 0, .)) # to remove NAs from the table

# make a new asv_table without the excluded IDs
asv_table_new <- asv_table_long_plus_filtered %>%
  pivot_wider(id_cols = "ID", names_from = "SampleID", 
              values_from = "Counts", values_fill = list(Counts = 0)) %>%
  mutate_all(~ ifelse(is.na(.), 0, .)) # to remove NAs from the table

asv_table_new <- as.data.frame(asv_table_new)
rownames(asv_table_new) <- asv_table_new$ID
asv_table_new <- asv_table_new[,colnames(asv_table_new) != "ID"]

# make a new asv_table_norm without the excluded IDs
asv_table_norm_new <- asv_table_long_plus_filtered %>%
  pivot_wider(id_cols = "ID", names_from = "SampleID", 
              values_from = "RA", values_fill = list(RA = 0)) %>%
  mutate_all(~ ifelse(is.na(.), 0, .)) # to remove NAs from the table

asv_table_norm_new <- as.data.frame(asv_table_norm_new)
rownames(asv_table_norm_new) <- asv_table_norm_new$ID
asv_table_norm_new <- asv_table_norm_new[,colnames(asv_table_norm_new) != "ID"]

# in the taxonomy, keep only tie ASVs which are in the dataset
taxonomy <- taxonomy %>%
  filter(ID %in% asv_table_long_plus_filtered$ID)

# check if the asv_table and asv_table_norm colnames are identically ordered
identical(colnames(asv_table_new), colnames(asv_table_norm_new))

design_table <- asv_table_long_plus_filtered %>%
  dplyr::select(-c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species",
    "ID", "Counts", "RA")) %>%
  unique()

# match the order of samples 
idx <- match(colnames(asv_table), design_table$SampleID)

design_table <- design_table[idx,]

identical(colnames(asv_table), design_table$SampleID)

mapping <- mapping %>%
  filter(SampleID %in% asv_table_long_plus_filtered$SampleID)

asv_table_long_plus_filtered <- asv_table_long_plus_filtered %>%
  filter(Counts > 0)
######################
# save the intermediate files
write.table(asv_table_new, paste0(output_Eifel25_ITS.dir, "asv_table.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm_new, paste0(output_Eifel25_ITS.dir, "asv_table_norm.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_wide, paste0(output_Eifel25_ITS.dir, "asv_wide.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus_filtered, paste0(output_Eifel25_ITS.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(taxonomy, paste0(output_Eifel25_ITS.dir, "ITS_taxonomy.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_Eifel25_ITS.dir, "mapping.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(design_table, paste0(output_Eifel25_ITS.dir, "design_table.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)




