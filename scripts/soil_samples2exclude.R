# common samples - between 16S and ITS, soil experiment
soil_ITS <- read.table(file = paste0(output_soil_ITS.dir, "asv_table_long_plus.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")
soil_16S <- read.table(file = paste0(output_soil_16S.dir, "asv_table_long_plus_7200.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

common_soil_samples <- data.frame(SampleID = intersect(soil_ITS$SampleID, soil_16S$SampleID))


#####################

# Have a look at the Pezizales abundance

tax_levels <- c("Order", "Family")
group_vars1 <- c(tax_levels, "SampleID", "Treatment_layer","Depth", "PotID")
group_vars2 <- setdiff(group_vars1, c("Depth", tax_levels))

cc1690_ITS <- soil_ITS %>%
  ungroup() %>%
  group_by(across(all_of(group_vars1))) %>%
  dplyr::summarize(Counts = sum(Counts)) %>%
  mutate(RA = Counts / Depth)  %>%
  ungroup() %>%
  filter(Treatment_layer == "C. reinhardtii (CC-1690), surface") %>%
  dplyr::select(SampleID, all_of(tax_levels), RA, Depth, PotID) %>%
  filter(Order == "Pezizales") 

cc1690_ITS_pezizales <- cc1690_ITS %>%
  group_by(SampleID,Depth, PotID, Order) %>%
  dplyr::summarize(RA_Pezizales = sum(RA))

# high Pezizales abundance specific to pots coming from the same tray --> to be excluded 

# by PotID
cc1690_ITS_pezizales_pot <- cc1690_ITS_pezizales %>%
  group_by(PotID, Order) %>%
  dplyr::summarize(mean_RA_Pezizales = mean(RA_Pezizales)) %>%
  mutate(Exclude = ifelse(mean_RA_Pezizales > 0.274, "yes", "no"))

cc1690_ITS_pezizales_pot_short <- cc1690_ITS_pezizales_pot %>%
  dplyr::select(PotID, Exclude)

soil_ITS_exclude <- soil_ITS %>%
  left_join(cc1690_ITS_pezizales_pot_short) %>%
  mutate(Exclude = ifelse(is.na(Exclude), "no", Exclude)) %>%
  dplyr::select(SampleID, Exclude) %>%
  unique()

common_soil_samples <- common_soil_samples %>%
left_join(soil_ITS_exclude) %>%
  filter(Exclude == "no") %>%
  dplyr::select(SampleID)


write.table(common_soil_samples, paste0(output_soil.dir, "common_soil_samples.tsv"), sep = "\t", quote = F, row.names = F, col.names = T)

