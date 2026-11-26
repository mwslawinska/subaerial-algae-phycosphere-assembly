######################
# Load data
# all the datasets: chlamy10, chlamy11, chlamy17

######################
# Import files and pre-process
algae_taxonomy <- read.csv(paste0(metadata.dir, "2024_soil_Eifelalgae_algae_metadata.csv"), header = T) %>%
  filter(Algae_number != "D") %>%
  mutate(Treatment = case_when(
    Treatment == "No alga control, day/night" ~ "No alga control",
    Treatment == "Input CAS" ~ "Input CAS-derived bacteria",
    TRUE ~ Treatment
  ),
  Taxonomic_assignment = case_when(
    Taxonomic_assignment == "No alga control, day/night" ~ "No alga control",
    Taxonomic_assignment == "Input CAS" ~ "Input CAS-derived bacteria",
    TRUE ~ Taxonomic_assignment
  ))

mapping <- read.table(paste0(metadata.dir, "design_MC_algae_survey.txt"), header = T, sep = "\t", 
                      check.names = F, quote = "", comment.char = "") 


# filter the mapping to have only the subset of algae used in the soil expeirment
mapping <- mapping %>%
  mutate(Algae_ID = case_when(ID == "Input" ~ "input", 
                              ID == "Unplanted" ~ "unplanted",
                              ID == "RGOCC1690" ~ "CC-1690",
                              TRUE ~ paste0(ID, " B")),
         timepoint = paste0("d", timepoint)) %>%
  left_join(algae_taxonomy) %>%
  mutate(Taxonomic_assignment = case_when(
    Taxonomic_assignment == "input CAS" ~ "Input CAS-derived bacteria",
    Taxonomic_assignment == "unplanted CAS" ~ "No alga control",
    community == "Arabidopsis thaliana" ~ paste(community, compartment, sep = ", "),
    TRUE ~ Taxonomic_assignment),
    Treatment = case_when(
    Treatment == "input CAS" ~ "Input CAS-derived bacteria",
    Treatment == "unplanted CAS" ~ "No alga control",
    community == "Arabidopsis thaliana" ~ paste(community, compartment, sep = ", "),
    TRUE ~ Treatment)) %>%
  dplyr::select(-c("ID"))

datadirs <- c(data10.dir, data11.dir, data17.dir)
sets_names <- c("chlamy10", "chlamy11", "chlamy17")

for(dir_idx in seq_along(datadirs)){
  dir <- datadirs[dir_idx]
  set_name <- sets_names[dir_idx]
  print(set_name)
  asv_tablet <- read.table(paste0(dir, "asv_merged_all_samples_table.tsv"), header = T, sep = "\t", 
                           check.names = F, quote = "", comment.char = "", row.names = 1)
  bact_taxonomyt <- read.table(paste0(dir, "taxonomy.tsv"),
                               sep = "\t", header = T, check.names = F, fill = T) %>%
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
    unique() %>%
    dplyr::rename("ID" = "Feature ID")
  
  
  # filter out rows with row sums = 0 (IDs absent in all samples)
  asv_tablet <- asv_tablet[rowSums(asv_tablet) != 0, ] # no rows removed
  
  
  # get asv_table in the long format
  asv_table_longt <- asv_tablet
  asv_table_longt$ID <- rownames(asv_tablet)
  
  
  asv_table_longt <- asv_table_longt %>% 
    pivot_longer(!ID, names_to = "SampleID", values_to = "Counts") %>%
    mutate(Dataset = set_name)

  temp <- asv_table_longt %>% 
  filter(Counts > 0) %>%
    left_join(bact_taxonomyt) %>%
    filter(Domain != "Bacteria" | grepl("Mitochondria", Taxon) | grepl("Chloroplast", Taxon)) 
  print(dim(temp))
  print(max(temp$Counts))

  asv_table_longt <- asv_table_longt %>% 
    left_join(bact_taxonomyt) %>%
    filter(Domain == "Bacteria" & !grepl("Mitochondria", Taxon) & !grepl("Chloroplast", Taxon)) 
  
  bact_taxonomyt <- bact_taxonomyt %>% 
    filter(Domain == "Bacteria" & !grepl("Mitochondria", Taxon) & !grepl("Chloroplast", Taxon)) 
  
  idx <- rownames(asv_tablet) %in% bact_taxonomyt$ID
  asv_tablet <- asv_tablet[idx,]
  #calculate depth
  depth_tablet <- asv_table_longt %>%
    group_by(SampleID) %>%
    dplyr::summarise(Depth = sum(Counts)) 
  
  print(dim(depth_tablet))
  
  if(dir_idx == 1) {
    depth_table <- depth_tablet
    asv_table <- asv_tablet
    asv_table_long <- asv_table_longt
    bact_taxonomy <- bact_taxonomyt
  } 
  else{
    depth_table <- rbind(depth_table, depth_tablet)
    asv_table_long <- rbind(asv_table_long, asv_table_longt)
    bact_taxonomy <- rbind(bact_taxonomy, bact_taxonomyt)
    
    # Combine the 2 matrices
    # Convert the matrices to data frames
    df1 <- as.data.frame(asv_table)
    df2 <- as.data.frame(asv_tablet)
    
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
    
    
  }
  
  
  ######################
  # Plot depths
  df_depth_plot <- depth_tablet %>%
    dplyr::select(c(Depth, SampleID)) %>%
    unique()
  
  print(max(df_depth_plot$Depth))
  if(dir_idx == 1) {
    depth_plot <- ggplot(df_depth_plot, aes(x = Depth)) +
      geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
      scale_x_continuous(breaks = seq(0,200000, 10000), guide = guide_axis(angle = 45), expand = c(0,0))+
      scale_y_continuous(breaks = seq(0,16, 2), limits = c(0,16), expand = c(0,0))+
      main_theme_paper  +
      geom_histogram(data = filter(df_depth_plot, Depth < 2000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")
    
  }else if(dir_idx == 2){
    depth_plot <- ggplot(df_depth_plot, aes(x = Depth)) +
      geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
      scale_x_continuous(breaks = seq(0,450000, 10000), guide = guide_axis(angle = 45), expand = c(0,0))+
      scale_y_continuous(breaks = seq(0,10, 2), limits = c(0,10), expand = c(0,0))+
      main_theme_paper  +
      geom_histogram(data = filter(df_depth_plot, Depth < 2000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")
    
  }else{
    depth_plot <- ggplot(df_depth_plot, aes(x = Depth)) +
      geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
      scale_x_continuous(breaks = seq(0,80000, 10000), guide = guide_axis(angle = 45), expand = c(0,0))+
      scale_y_continuous(breaks = seq(0,200, 25), limits = c(0,200), expand = c(0,0))+
      main_theme_paper  +
      geom_histogram(data = filter(df_depth_plot, Depth < 2000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")
    
    
  }
  
  ggsave(paste0(figures16S.dir, set_name, "_depth_plot.pdf"), depth_plot, width = full_page_width, height = half_page_width, unit = "mm")
  
}

df_depth_plot <- depth_table %>%
  dplyr::select(c(Depth, SampleID)) %>%
  unique()

depth_plot <- ggplot(df_depth_plot, aes(x = Depth)) +
  geom_histogram(binwidth = 500, boundary = 0, fill = "lightblue", color = "black", closed = "left") + # sample with Depth 500 is going to be included in the 500 - 1000 bin
  scale_x_continuous(breaks = seq(0,450000, 25000), guide = guide_axis(angle = 45), expand = c(0,0), limits = c(0, 450000))+
  scale_y_continuous(breaks = seq(0,200, 25), limits = c(0,200), expand = c(0,0))+
  main_theme_paper  +
  geom_histogram(data = filter(df_depth_plot, Depth < 2000), binwidth = 500, boundary = 0, fill = "orange", color = "black", closed = "right")

ggsave(paste0(figures16S.dir, "all_chlamysets_depth_plot.pdf"), depth_plot, width = full_page_width, height = half_page_width, unit = "mm")

bact_taxonomy <- unique(bact_taxonomy)


# get the asv table to long format
asv_table$ID <- rownames(asv_table)
asv_long <- asv_table %>%
  pivot_longer(!ID,
               names_to = "SampleID", values_to = "Counts"
  ) 

asv_table <- asv_table[,colnames(asv_table) != "ID"]
#join the asv, design, depth and bacterial taxonomy tables
asv_table_long_plus_temp <- asv_table_long %>% 
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(mapping)  %>%
  left_join(depth_table) %>% 
  mutate(RA = Counts/Depth) %>% #RA = relative abundance 
  left_join(bact_taxonomy) %>%
  filter(Counts > 0) %>%
  filter(Depth >= 2000) %>%
  mutate(Timepoint = gsub("d", "day ", timepoint), 
         Tax_Time = paste(Treatment, Timepoint, sep = ", "))

asvs2rm <- c(
  unique(filter(asv_table_long_plus_temp, Domain != "Bacteria")$ID),
  unique(filter(asv_table_long_plus_temp, Class == "Chloroplast")$ID),
  unique(filter(asv_table_long_plus_temp, Order == "Chloroplast")$ID),
  unique(filter(asv_table_long_plus_temp, Family == "Mitochondria")$ID)
  
)
# there are some mitochondria

# keep only bacterial ASVs
# calculate new depths (after excluding the Chloroplast and Mitochondria)
asv_table_long <- asv_table_long %>%
  ungroup() %>%
  filter(!(ID %in% asvs2rm)) 

depth_table_new <- asv_table_long %>%
  ungroup() %>%
  group_by(Dataset, SampleID) %>%
  dplyr::summarize(Depth = sum(Counts))



#join the asv, design, depth and bacterial taxonomy tables
asv_table_long_plus <- asv_table_long %>% 
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(mapping)  %>%
  left_join(depth_table_new) %>% 
  left_join(bact_taxonomy) %>%
  mutate(RA = Counts/Depth) %>% #RA = relative abundance 
  filter(Counts > 0) %>%
  filter(Depth >= 2000) %>%
  mutate(Timepoint = gsub("d", "day ", timepoint), 
         Tax_Time = paste(Treatment, Timepoint, sep = ", "))

temp <- asv_table_long_plus %>%
  group_by(SampleID) %>%
  dplyr::summarize(RA = sum(RA))

######################                             
# filter the asv_table and asv_table_long_plus

#
# for the final analysis
asv_table_long_plus_filtered <- asv_table_long_plus %>%
  ungroup() %>%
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
bact_taxonomy <- bact_taxonomy %>%
  filter(ID %in% asv_table_long_plus$ID)


asv_table_long_plus_d0a <- asv_table_long %>% 
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(mapping)  %>%
  left_join(depth_table_new) %>% 
  mutate(RA = Counts/Depth) %>% #RA = relative abundance )
  left_join(bact_taxonomy) %>%
  filter(Counts > 0) %>%
  filter(timepoint == "d0" & Treatment != "Unplanted") %>%
  mutate(Timepoint = gsub("d", "day ", timepoint), 
         Tax_Time = paste(Treatment, Timepoint, sep = ", "))

# without filtering by depth
asv_table_long_plus_unfiltered <- asv_table_long %>% 
  filter(SampleID %in% mapping$SampleID) %>%
  left_join(mapping)  %>%
  left_join(depth_table_new) %>% 
  left_join(bact_taxonomy) %>%
  mutate(RA = Counts/Depth) %>% #RA = relative abundance 
  filter(Counts > 0) %>%
  mutate(Timepoint = gsub("d", "day ", timepoint), 
         Tax_Time = paste(Treatment, Timepoint, sep = ", "))


######################
# save the intermediate files
write.table(asv_table, paste0(output_flask_16S.dir, "pre_asv_table.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_table_norm, paste0(output_flask_16S.dir, "pre_asv_table_norm.tsv"), sep = "\t", quote = F,
            row.names = T, col.names = T)
write.table(asv_wide, paste0(output_flask_16S.dir, "pre_asv_wide.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus, paste0(output_flask_16S.dir, "pre_asv_table_long_plus.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(design_table, paste0(output_flask_16S.dir, "pre_design_table.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(bact_taxonomy, paste0(output_flask_16S.dir, "pre_16S_taxonomy.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(mapping, paste0(output_flask_16S.dir, "pre_mapping.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus_d0a, paste0(output_flask_16S.dir, "pre_asv_table_long_plus_d0a.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)
write.table(asv_table_long_plus_unfiltered, paste0(output_flask_16S.dir, "pre_asv_table_long_plus_unfiltered.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

