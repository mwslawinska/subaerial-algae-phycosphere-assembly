#############################################
# uniform palette for bacteria and fungi
# family level
#############################################
######################

# bacteria
# only for the abundant families (above 1 % relative abundance) in one of the datasets
common_samples <- read.table(paste0(output_Eifel.dir, "common_samples.tsv"),
                             sep = "\t", quote = "", header = T, check.names = F)

eifel_asv_table_long_plus <- read.table(
  file = paste0(output_Eifel_16S.dir, "asv_table_long_plus.tsv"), 
  sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(SampleID %in% common_samples$SampleID) %>%
  dplyr::select(c("SampleID", "ID", "Counts", "Depth", "RA", "General_site",
                  "Taxon", "Domain", "Phylum","Class", "Order", "Family", "Genus"))  %>%
  replace_incertae_sedis_NAs() %>%
  # calculate mean RA per family
  ungroup() %>%
  group_by(SampleID, 
           ID, Taxon, Domain, Phylum,Class, Order, Family) %>%
  dplyr::summarize(RA = mean(RA)) %>%
  group_by(SampleID) %>%
  dplyr::mutate(RA = RA/sum(RA)) %>%
  dplyr::mutate(Family = ifelse(RA < 0.001, "low abundant", Family))

CAS_asv_table_long_plus <- read.table( file = paste0(output_soil_16S.dir, "asv_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  replace_incertae_sedis_NAs() %>%
  # calculate mean RA per family
  group_by(SampleID, 
           ID, Taxon, Domain, Phylum,Class, Order, Family) %>%
  dplyr::summarize(RA = mean(RA)) %>%
  group_by(SampleID) %>%
  dplyr::mutate(RA = RA/sum(RA)) %>%
  dplyr::mutate(Family = ifelse(RA < 0.001, "low abundant", Family))

# flask experiment
average_raref_matrix <- read.table(paste0(output_flask_16S.dir, "average_raref_matrix_flask.tsv"), sep = "\t", quote = "", header = T, check.names = F)
flask_asv_table_long_plus_16S <- read.table( file = paste0(output_flask_16S.dir, "asv_table_long_plus.tsv"), 
                                             sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  
  replace_incertae_sedis_NAs() %>%
  filter(SampleID %in% colnames(average_raref_matrix)) %>%
  group_by(SampleID, 
           ID, Taxon, Domain, Phylum,Class, Order, Family) %>%
  dplyr::summarize(RA = mean(RA)) %>%
  group_by(SampleID) %>%
  dplyr::mutate(RA = RA/sum(RA)) %>%
  dplyr::mutate(Family = ifelse(RA < 0.001, "low abundant", Family))

# ASC experiment
ASC_asv_table_long_plus_16S <- read.table( file = paste0(output_ASC_16S.dir, "asv_table_long_plus.tsv"), 
                                           sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  
  replace_incertae_sedis_NAs() %>%
  group_by(SampleID, 
           ID, Taxon, Domain, Phylum,Class, Order, Family) %>%
  dplyr::summarize(RA = mean(RA)) %>%
  group_by(SampleID) %>%
  dplyr::mutate(RA = RA/sum(RA)) %>%
  dplyr::mutate(Family = ifelse(RA < 0.001, "low abundant", Family))

# take all families from the tables
bact_families <- data.frame(Family = unique(c(eifel_asv_table_long_plus$Family, 
                                              CAS_asv_table_long_plus$Family,
                                              flask_asv_table_long_plus_16S$Family,
                                              ASC_asv_table_long_plus_16S$Family)))

bact_tax_family_pal <- generate_palette_hcl(bact_families, "Family", 
                                            luminance = c(20,90),
                                            cmax = 25,
                                            power = 1.2,
                                            shuffle = F,
                                            palette_list = c(
                                              
                                              "YlOrBr",
                                              "Burg", 
                                              "RedYel",
                                              "Oranges",
                                              "OrRd",
                                              "Peach",
                                              "OrYel",
                                              "Red-Blue", 
                                              "Purp",
                                              "Magenta",
                                              "BuPu",
                                              
                                              "Blues",
                                              "GnBu",
                                              "PuBuGn", 
                                              "Emrld",
                                              "YlGnBu"
                                                             ))


# add colors specific to the alluvial plots
tax_names_unique <- names(bact_tax_family_pal)
sorted_tax_names_unique <- sort(tax_names_unique[!(tax_names_unique %in% c(
  "unknown", "low abundant"))])

bact_tax_family_pal_allu_pre <- bact_tax_family_pal[!(names(bact_tax_family_pal) %in% c(
  "unknown", "low abundant"))]

bact_tax_family_pal_allu <- c(
  newpal(col = c("#A5A5A5", "#000000"), names = c("unique low abundant", "unknown")),
  bact_tax_family_pal_allu_pre,
  newpal(col = c("#E5E5E5"), names = c("shared low abundant"))
)
# fungi
# only for the abundant families (above 1 % relative abundance) in one of the datasets
common_samples <- read.table(paste0(output_Eifel.dir, "common_samples.tsv"),
                             sep = "\t", quote = "", header = T, check.names = F)

eifel_otu_table_long_plus <- read.table(
  file = paste0(output_Eifel_ITS.dir, "otu_table_long_plus.tsv"), 
  sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(SampleID %in% common_samples$SampleID) %>%
  dplyr::select(c("SampleID", "ID", "Counts", "Depth", "RA", "General_site",
                  "Taxon", "Kingdom", "Phylum","Class", "Order", "Family", "Genus"))  %>%
  replace_incertae_sedis_NAs() %>%
  # calculate mean RA per family
  ungroup() %>%
  group_by(SampleID, 
           ID, Taxon, Kingdom, Phylum,Class, Order, Family) %>%
  dplyr::summarize(RA = mean(RA)) %>%
  group_by(SampleID) %>%
  dplyr::mutate(RA = RA/sum(RA)) %>%
  dplyr::mutate(Family = ifelse(RA < 0.0001, "low abundant", Family))

CAS_otu_table_long_plus <- read.table( file = paste0(output_soil_ITS.dir, 
                                                     "otu_table_long_plus_filtered.tsv"), 
                                       sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  replace_incertae_sedis_NAs() %>%
  # calculate mean RA per family
  group_by(SampleID, 
           ID, Taxon, Kingdom, Phylum,Class, Order, Family) %>%
  dplyr::summarize(RA = mean(RA)) %>%
  group_by(SampleID) %>%
  dplyr::mutate(RA = RA/sum(RA)) %>%
  dplyr::mutate(Family = ifelse(RA < 0.0001, "low abundant", Family))

fungi_families <- data.frame(Family = unique(c(eifel_otu_table_long_plus$Family, 
                                               CAS_otu_table_long_plus$Family)))

fungi_tax_family_pal <- generate_palette_hcl(fungi_families, "Family", 
                                             
                                             luminance = c(30,90),
                                             cmax = 10,
                                             power = 1.5,
                                             shuffle = F,
                                             palette_list = c(
  "Heat2",
  "PinkYl",
  "BurgYl",
  "SunsetDark",
  "Sunset",
  "ag_Sunset",
  "Heat",
  "Terrain",
  "ag_GrnYl",
  "YlGnBu", 
  "Mint", 
  "TealGrn"))


tax_names_unique <- names(fungi_tax_family_pal)
sorted_tax_names_unique <- sort(tax_names_unique[!(tax_names_unique %in% c(
  "unknown", "low abundant"))])

fungi_tax_family_pal_allu_pre <- fungi_tax_family_pal[!(names(fungi_tax_family_pal) %in% c(
  "unknown", "low abundant"))]

fungi_tax_family_pal_allu <- c(
  newpal(col = c("#A5A5A5", "#000000"), names = c("unique low abundant", "unknown")),
  fungi_tax_family_pal_allu_pre,
  newpal(col = c("#E5E5E5"), names = c("shared low abundant"))
)
