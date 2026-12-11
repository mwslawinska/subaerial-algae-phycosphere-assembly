######################
# Check depths for ITS fungi for Eifel and CAS and 16S
# 18S too if needed

######################
######################
# ITS

# Load necessary data (preprocessed before)
# Eifel
common_samples <- read.table(paste0(metadata.dir, "common_samples.tsv"),
                             sep = "\t", quote = "", header = T, check.names = F)

depth_eifel <- read.table(file = paste0(output_Eifel_ITS.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Type", "General_site")) %>%
  unique() %>%
  filter(SampleID %in% common_samples$SampleID)

depth_eifel$SampleID <- as.character(depth_eifel$SampleID)

# Eifel 2025
depth_eifel25 <- read.table(file = paste0(output_Eifel25_ITS.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Type", "Subsite")) %>%
  unique() 
# we don't filter by common samples, because 18S failed and only 24 are common

depth_eifel25$SampleID <- as.character(depth_eifel25$SampleID)


# soil experiment
depth_soil <- read.table(file = paste0(output_soil_ITS.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Treatment")) %>%
  unique()

depth_soil$SampleID <- as.character(depth_soil$SampleID)

######################
# min. depth for Eifel site 
md_E <- depth_eifel %>%
  filter(General_site == "the Eifel rock") 

md_E <- min(md_E$Depth)

# min. depth for Eifel site and river rock
md_Er <- depth_eifel %>%
  filter(General_site == "the Eifel rock" | General_site == "river rock") 

md_Er <- min(md_Er$Depth)

# min. depth CAS
md_CAS <- depth_soil %>%
  filter(Treatment == "Input CAS")

md_CAS <- min(md_CAS$Depth)

md_soil <- min(depth_soil$Depth)

# min. depth Eifel 2025
md_E25 <- min(depth_eifel25$Depth)


# make a data frame
minimal_depths1 <- data.frame(Depth_ITS = c(md_E, md_Er, md_CAS, md_soil, md_E25),
                             Description = c("the Eifel site only",
                                             "the Eifel site and river rock",
                                             "input CAS only",
                                             "soil experiment with Eifel algae",
                                             "Eifel 2025"))

######################
# Load necessary data (preprocessed before)
# Eifel
common_samples <- read.table(paste0(metadata.dir, "common_samples.tsv"),
                             sep = "\t", quote = "", header = T, check.names = F)

depth_eifel <- read.table(file = paste0(output_Eifel_16S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Type", "General_site")) %>%
  unique() %>%
  filter(SampleID %in% common_samples$SampleID)

depth_eifel$SampleID <- as.character(depth_eifel$SampleID)

# soil experiment
depth_soil <- read.table(file = paste0(output_soil_16S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Treatment")) %>%
  unique()

depth_soil$SampleID <- as.character(depth_soil$SampleID)


# Eifel 2025
depth_eifel25 <- read.table(file = paste0(output_Eifel25_16S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Type", "Subsite")) %>%
  unique() 
# we don't filter by common samples, because 18S failed and only 24 are common

depth_eifel25$SampleID <- as.character(depth_eifel25$SampleID)


######################
# min. depth for Eifel site 
md_E <- depth_eifel %>%
  filter(General_site == "the Eifel rock") 

md_E <- min(md_E$Depth)

# min. depth for Eifel site and river rock
md_Er <- depth_eifel %>%
  filter(General_site == "the Eifel rock" | General_site == "river rock") 

md_Er <- min(md_Er$Depth)

# min. depth CAS
md_CAS <- depth_soil %>%
  filter(Treatment == "Input CAS")

md_CAS <- min(md_CAS$Depth)

md_soil <- min(depth_soil$Depth)

# min. depth Eifel 2025
md_E25 <- min(depth_eifel25$Depth)


# make a data frame
minimal_depths2 <- data.frame(Depth_16S = c(md_E, md_Er, md_CAS, md_soil, md_E25),
                             Description = c("the Eifel site only",
                                             "the Eifel site and river rock",
                                             "input CAS only",
                                             "soil experiment with Eifel algae",
                                             "Eifel 2025"))

# 18S
######################
# Load necessary data (preprocessed before)
# Eifel
common_samples <- read.table(paste0(metadata.dir, "common_samples.tsv"),
                             sep = "\t", quote = "", header = T, check.names = F)

depth_eifel <- read.table(file = paste0(output_Eifel_18S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Type", "General_site")) %>%
  unique() %>%
  filter(SampleID %in% common_samples$SampleID)

depth_eifel$SampleID <- as.character(depth_eifel$SampleID)

# soil experiment
depth_soil <- read.table(file = paste0(output_soil_18S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Treatment")) %>%
  unique()

depth_soil$SampleID <- as.character(depth_soil$SampleID)


# Eifel 2025
depth_eifel25 <- read.table(file = paste0(output_Eifel25_18S.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(c("Depth", "SampleID", "Type", "Subsite")) %>%
  unique() 
# we don't filter by common samples, because 18S failed and only 24 are common

depth_eifel25$SampleID <- as.character(depth_eifel25$SampleID)


######################
# min. depth for Eifel site 
md_E <- depth_eifel %>%
  filter(General_site == "the Eifel rock") 

md_E <- min(md_E$Depth)

# min. depth for Eifel site and river rock
md_Er <- depth_eifel %>%
  filter(General_site == "the Eifel rock" | General_site == "river rock") 

md_Er <- min(md_Er$Depth)

# min. depth CAS
md_CAS <- depth_soil %>%
  filter(Treatment == "Input CAS")

md_CAS <- min(md_CAS$Depth)

md_soil <- min(depth_soil$Depth)

# min. depth Eifel 2025
md_E25 <- min(depth_eifel25$Depth)


# make a data frame
minimal_depths3 <- data.frame(Depth_18S = c(md_E, md_Er, md_CAS, md_soil, md_E25),
                             Description = c("the Eifel site only",
                                             "the Eifel site and river rock",
                                             "input CAS only",
                                             "soil experiment with Eifel algae",
                                             "Eifel 2025"))


minimal_depths <- left_join(minimal_depths1, minimal_depths2) %>%
left_join(minimal_depths3)

write.table(minimal_depths, paste0(metadata.dir, "minimal_depths.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

