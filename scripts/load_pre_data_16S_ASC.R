######################
# Load data for 16S analysis and pre-process
# algal mix samples

# source("paths.R")

######################
# Import files and pre-process

mapping <- read.table(paste0(metadata.dir, "ASC_metadata.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") 

algae_metadata <- read.table(paste0(metadata.dir, "ASC_algae_metadata.csv"), header = T, sep = ",", 
                             check.names = F, quote = '', comment.char = "") 

mapping <- left_join(mapping, algae_metadata) %>%
  dplyr::rename("Novogene_SampleID" = "SampleID",
                "SampleID" = "Old_SampleID")
######################
# data from ASC library
asv_table <- read.table(paste0(data_16S_ASC.dir, "ASC_16S_asv_table.tsv"), header = T, sep = "\t", 
                        check.names = F, quote = "", comment.char = "") %>%
  dplyr::rename("ASV_ID" = "#OTU ID")
rownames(asv_table) <- asv_table$ASV_ID
asv_table <- asv_table %>%
  dplyr::select(-ASV_ID)

# keep only the samples which appear in the mapping
idx <- colnames(asv_table) %in% mapping$Novogene_SampleID
asv_table <- asv_table[,idx]

# change colnames to the SampleIDs from the mapping
colnames_asv_table <- colnames(asv_table)
temp <- mapping %>%
  filter(Novogene_SampleID %in% colnames_asv_table)

# match the colnames
idx <- match(colnames_asv_table, temp$Novogene_SampleID)
temp <- temp[idx,]
identical(temp$Novogene_SampleID, colnames_asv_table)
new_colnames <- temp$SampleID

colnames(asv_table) <- new_colnames

# filter out rows with row sums = 0 (IDs absent in all samples)
asv_table <- asv_table[rowSums(asv_table) != 0, ] 

# replace NAs with 0
asv_table[is.na(asv_table)] <- 0

# > dim(asv_table)
# [1] 22010   639
######################
# load the taxonomies
taxonomy <- read.table(paste0(data_16S_ASC.dir, "taxonomy.tsv"),
                       sep = "\t", header = T, check.names = F, fill = T) %>%
  dplyr::rename("ID" = "Feature ID") %>%
  mutate(Taxon2 = Taxon) %>%
  dplyr::select(-Confidence) %>%
  separate(Taxon2, c("Domain","Phylum", "Class", "Order", "Family", "Genus", "Species"), ";") %>%
  mutate(Domain = gsub("d__", "", Domain)) %>%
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
  filter(Domain != "Bacteria") %>%
  dplyr::select(ID, Taxon, Domain) %>%
  unique()

# > dim(temp)
# [1] 31  3
# > unique(temp$Domain)
# [1] "Unassigned" "Archaea" 


# keep only bacterial ASVs 
asv_table_long <- asv_table_long %>% 
  filter(Domain == "Bacteria") 



#calculate depth
depth_table <- asv_table_long %>%
  group_by(SampleID) %>%
  dplyr::summarise(Depth = sum(Counts)) 

# > dim(depth_table)
# [1] 638   2

######################
# check how the buffer controls are
control_depths <- depth_table %>%
  filter(grepl("Buffer", SampleID) | grepl("H2O", SampleID))

asv_table_H2O_buffer <- asv_table[,(colnames(asv_table) %in% control_depths$SampleID)]
# asv_table_H2O_buffer <- asv_table_H2O_buffer[rowSums(asv_table_H2O_buffer) >= 50, ] # doesn't change if we do >= 50 ot > 0, so we can do > 0, no filtering gives rthe same result, too
asv_table_H2O_buffer <- asv_table_H2O_buffer[rowSums(asv_table_H2O_buffer) > 0, ]

# check how it looks for the OTUs found in water 
temp <- asv_table[(rownames(asv_table) %in% rownames(asv_table_H2O_buffer)),]
tempSums <- rowSums(temp)

H2O_buffferSums <- rowSums(asv_table_H2O_buffer)

# > identical(tempSums, H2O_buffferSums)
# [1] FALSE     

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
# > dim(asv_table)
# [1] 21960   639
# get asv_table in the long format
asv_table_long <- asv_table
asv_table_long$ID <- rownames(asv_table)


asv_table_long <- asv_table_long %>% 
  pivot_longer(!ID, names_to = "SampleID", values_to = "Counts") %>%
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(taxonomy, relationship = "many-to-many")

asv_table_long <- asv_table_long %>% 
  filter(Domain == "Bacteria") 

#calculate depth
depth_table <- asv_table_long %>%
  group_by(SampleID) %>%
  dplyr::summarise(Depth = sum(Counts)) 

# > dim(depth_table)
# [1] 639  2


######################
# Plot depths
df_depth_plot <- depth_table %>%
  dplyr::select(c(Depth, SampleID)) %>%
  unique()

depth_plot <- ggplot(df_depth_plot, aes(x = Depth)) +
  geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
  scale_x_continuous(breaks = seq(0,120000, 10000), limits = c(0,120000), guide = guide_axis(angle = 45), expand = c(0,0))+
  scale_y_continuous(breaks = seq(0,20,2), limits = c(0,14), expand = c(0,0))+
  main_theme_paper  +
  geom_histogram(data = filter(df_depth_plot, Depth < 5000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")


ggsave(paste0(figures16S.dir, "depth_plot_pre_ASC.pdf"), depth_plot, width = full_page_width, height = half_page_width, unit = "mm")


# keep only samples with min. 5000 reads (used to be 1000, but > = 5000 - 604 samples, vs 638 with >= 1000 --> we can take the more conservative threshold)
# (if we took >= 10000 --> 568 samples)
dim(depth_table) # 638

depth_table <- depth_table %>%
  filter(Depth >= 5000)

dim(depth_table) # 638 

#join the asv, design, depth and bacterial taxonomy tables
asv_table_long_plus <- asv_table_long %>% 
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(mapping) %>%
  left_join(depth_table, relationship = "many-to-many", by = "SampleID") %>% 
  mutate(RA = Counts/Depth) %>% #RA = relative abundance )
  # left_join(taxonomy, relationship = "many-to-many") %>%
  filter(Counts > 0) %>%
  filter(Depth >= 5000) 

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
write.table(asv_table, paste0(output_ASC_16S.dir, "pre_asv_table.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm, paste0(output_ASC_16S.dir, "pre_asv_table_norm.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_wide, paste0(output_ASC_16S.dir, "pre_asv_wide.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus, paste0(output_ASC_16S.dir, "pre_asv_table_long_plus.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(design_table, paste0(output_ASC_16S.dir, "pre_design_table.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(taxonomy, paste0(output_ASC_16S.dir, "pre_16S_taxonomy.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_ASC_16S.dir, "pre_mapping.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)