######################
# Supplemental figures related to figure 1:
# Eifel vs CAS comparison
######################
######################

######################
# Eifel & CAS, bacteria

# Load data fo alpha and beta
eifel25_asv_table_long_plus <- read.table(paste0(output_Eifel25_16S.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Domain",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth") %>%
                      dplyr::group_by(Bio_SampleID, ID, Counts, Taxon, Domain,
                      Phylum, Class, Order, Family, Genus, Species, Depth) %>%
                      dplyr::summarize(RA = mean(RA)) %>%
                      replace_incertae_sedis_NAs() 

eifel22_asv_table_long_plus <- read.table(paste0(output_Eifel_16S.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      mutate(Bio_SampleID = paste0("2022_", SampleID)) %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Domain",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth") %>%
                      replace_incertae_sedis_NAs()

soil_asv_table_long_plus <- read.table(paste0(output_soil_16S.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      filter(Treatment == "Input CAS" & SampleID %in% c("CAS_241025_1", "CAS_241025_2", "CAS_241025_3", "AM1", "AM2")) %>%
                      mutate(Bio_SampleID = SampleID) %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Domain",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth") %>%
                      replace_incertae_sedis_NAs()

eifel25_asv_table_long_plus$Bio_SampleID <- as.character(eifel25_asv_table_long_plus$Bio_SampleID)

extended_sample_data0 <- read.table(paste0(metadata.dir, "eifel_combined_mapping.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
dplyr::select(-SampleID) %>%
unique() %>%
mutate(General_site = "Eifel site")

mapping_df2 <- read.table(file = paste0(output_soil_16S.dir, "mapping.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(Treatment == "Input CAS" & SampleID %in% c("CAS_241025_1", "CAS_241025_2", "CAS_241025_3", "AM1", "AM2")) %>%
  mutate(General_site = "CAS",
         Site = "CAS") %>%
  dplyr::select(SampleID, General_site, Site)  %>%
  mutate(General_site = "CAS",
  Sampling_year = "2024",
         Bio_SampleID = SampleID,
         Bio_SampleID_info = paste0("CAS, ", SampleID),
         Subsite = "CAS",
         Type = "soil",
         Subsite_info = Bio_SampleID_info,
         Level = "CAS",
         Description = "CAS",
         Exposition = "CAS") %>%
dplyr::select("Bio_SampleID", "Sampling_year", "Subsite", "Subsite_info", 
"Level", "Description", "Type", "Exposition", "General_site") %>%
unique()


mapping_df <- rbind(extended_sample_data0, mapping_df2)
mapping_df$Bio_SampleID <- as.character(mapping_df$Bio_SampleID)
mapping_df$Sampling_year <- as.character(mapping_df$Sampling_year)

mapping_df <- mapping_df %>%
mutate(Level = factor(Level, levels = c("lower", "medium", "upper", "CAS")),
Type = factor(Type, levels = c("liverwort", "soil", "moss")),
Sampling_year = factor(Sampling_year, levels = c("2022", "2024", "2025")))  %>%
  arrange(Sampling_year, Type, Level, Description, Subsite) %>%   # hierarchical sorting
  mutate(
    Description = factor(Description, levels = unique(Description)),
    Subsite     = factor(Subsite, levels = unique(Subsite))
  )

# filter to keep soil only
mapping_df <- mapping_df %>%
filter(Type == "soil")

extended_sample_data <- mapping_df

extended_sample_data$Bio_SampleID <- as.character(extended_sample_data$Bio_SampleID)

eifel25_asv_table_long_plus$Bio_SampleID <- as.character(eifel25_asv_table_long_plus$Bio_SampleID)
eifel25_asv_table_long_plus <- eifel25_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID")

eifel22_asv_table_long_plus$Bio_SampleID <- as.character(eifel22_asv_table_long_plus$Bio_SampleID)
eifel22_asv_table_long_plus <- eifel22_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID")

soil_asv_table_long_plus <- soil_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID") 

ref_cols <- intersect(colnames(eifel22_asv_table_long_plus), colnames(eifel25_asv_table_long_plus))

# Select only those columns from each df
eifel25_sel <- eifel25_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols)) %>%
  mutate(SampleID = Bio_SampleID)

eifel22_sel <- eifel22_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols)) %>%
  mutate(SampleID = Bio_SampleID)

soil_sel <- soil_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols))  

eifel25_sel$SampleID <- as.character(eifel25_sel$SampleID)
eifel22_sel$SampleID <- as.character(eifel22_sel$SampleID)
soil_sel$SampleID <- as.character(soil_sel$SampleID)

# Bind
combined_asv_table_long_plus_16S <- bind_rows(
  eifel25_sel,
  eifel22_sel,
  soil_sel
) %>%
filter(Bio_SampleID %in% extended_sample_data$Bio_SampleID)

asv_table_long_plus <- combined_asv_table_long_plus_16S
asv_table_long_plus$SampleID <- asv_table_long_plus$Bio_SampleID
asv_table_long_plus$General_site <- factor(asv_table_long_plus$General_site,
                                           levels = c("Eifel site", "CAS"))


# --- 1. Filter families with >=1% mean RA in at least one site ---
fam_filter <- asv_table_long_plus %>%
  dplyr::group_by(Family, SampleID, General_site) %>%
  dplyr::summarise(RA = sum(RA, na.rm = TRUE), .groups = "drop") %>%
  group_by(General_site, Family) %>%
  dplyr::summarise(mean_RA = mean(RA, na.rm = TRUE), .groups = "drop") %>%
  group_by(Family) %>%
  dplyr::summarise(max_mean_RA = max(mean_RA, na.rm = TRUE)) %>%
  filter(Family != "unknown") %>%
  filter(max_mean_RA >= 0.01) %>%
  pull(Family)

filtered_df <- asv_table_long_plus %>%
  filter(Family %in% fam_filter)

# --- 2. Pivot to matrix: rows = Families, columns = Samples ---

lfc_mat <- filtered_df %>%
  dplyr::group_by(Family, SampleID) %>%
  dplyr::summarise(RA = sum(RA, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(
    names_from = SampleID,
    values_from = RA,
    values_fill = 0
  )
  lfc_mat <- as.data.frame(lfc_mat, check.names = FALSE)

rownames(lfc_mat) <- lfc_mat$Family
lfc_mat <- lfc_mat %>%
 dplyr::select(-Family) %>%
  as.matrix()

# --- 3. Column annotations (General_site) ---
sample_sites <- asv_table_long_plus %>%
  distinct(SampleID, General_site) %>%
  filter(SampleID %in% colnames(lfc_mat)) %>%
  arrange(match(SampleID, colnames(lfc_mat)))  # same order as matrix

col_anno_df <- data.frame(General_site = sample_sites$General_site)
rownames(col_anno_df) <- sample_sites$SampleID

col_palettes <- list(General_site = c("CAS" = "#000000", "Eifel site" = "#AA9486"))

# --- 4. Build heatmap ---
ht <- generate_heatmap_with_annotations(
  lfc_mat           = lfc_mat,
  color_type_diverging = FALSE,
  col_annotations   = col_anno_df,
  col_palettes      = col_palettes,
  heatmap_title     = "Family Relative Abundance",
  fontsize          = 10,
  width             = 8,
  height            = 24,
    show_row_names      = TRUE,
    show_col_names      = FALSE,
    separate_zero = TRUE
)

# --- 5. Legends ---
lgd_site <- Legend(title = "General site", at = names(col_palettes$General_site),
                   legend_gp = gpar(fill = unname(col_palettes$General_site)))

lgd_heat <- Legend(title = "Relative abundance",
                   col_fun = generate_col_fun_RA(lfc_mat, separate_zero = T),
                   direction = "horizontal")

combined_lgd <- list(lgd_site, lgd_heat)

# --- 6. Save to PDF ---


pdf(paste0(figures_supplemental.dir, "eifel22_25/S_soilonly_bacteria_heatmap_family_RA.pdf"),
    width = 6, height = 12)
# --- Force drawing in file device context ---
            draw(ht, 
                ht_gap = unit(0.5, "inch"),
                annotation_legend_list = combined_lgd,
                annotation_legend_side = "top",
                row_sub_title_side = "left",
                padding = unit(c(1,1,1,1), "cm")
                )

dev.off()


######################
# Eifel & CAS, fungi

# Prepare data
eifel25_asv_table_long_plus <- read.table(paste0(output_Eifel25_ITS.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Kingdom",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth") %>%
                      dplyr::group_by(Bio_SampleID, ID, Counts, Taxon, Kingdom, 
                      Phylum, Class, Order, Family, Genus, Species, Depth) %>%
                      dplyr::summarize(RA = mean(RA)) %>%
                      replace_incertae_sedis_NAs() 

eifel22_asv_table_long_plus <- read.table(paste0(output_Eifel_ITS.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      mutate(Bio_SampleID = paste0("2022_", SampleID)) %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Kingdom",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth") %>%
                      replace_incertae_sedis_NAs()

soil_asv_table_long_plus <- read.table(paste0(output_soil_ITS.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      filter(Treatment == "Input CAS" & SampleID %in% c("CAS_241025_1", "CAS_241025_2", "CAS_241025_3", "AM1", "AM2")) %>%
                      mutate(Bio_SampleID = SampleID) %>%
                      dplyr::select("SampleID", "Bio_SampleID", "ID", "Counts", "Taxon", "Kingdom",
                      "Phylum", "Class", "Order","Family", "Genus","Species", "RA", "Depth") %>%
                      replace_incertae_sedis_NAs()

eifel25_asv_table_long_plus$Bio_SampleID <- as.character(eifel25_asv_table_long_plus$Bio_SampleID)

extended_sample_data0 <- read.table(paste0(metadata.dir, "eifel_combined_mapping.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
dplyr::select(-SampleID) %>%
unique() %>%
mutate(General_site = "Eifel site")

mapping_df2 <- read.table(file = paste0(output_soil_ITS.dir, "mapping.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(Treatment == "Input CAS" & SampleID %in% c("CAS_241025_1", "CAS_241025_2", "CAS_241025_3", "AM1", "AM2")) %>%
  mutate(General_site = "CAS",
         Site = "CAS") %>%
  dplyr::select(SampleID, General_site, Site)  %>%
  mutate(General_site = "CAS",
  Sampling_year = "2024",
         Bio_SampleID = SampleID,
         Bio_SampleID_info = paste0("CAS, ", SampleID),
         Subsite = "CAS",
         Type = "soil",
         Subsite_info = Bio_SampleID_info,
         Level = "CAS",
         Description = "CAS",
         Exposition = "CAS") %>%
dplyr::select("Bio_SampleID", "Sampling_year", "Subsite", "Subsite_info",
"Level", "Description", "Type", "Exposition", "General_site") %>%
unique()


mapping_df <- rbind(extended_sample_data0, mapping_df2)
mapping_df$Bio_SampleID <- as.character(mapping_df$Bio_SampleID)
mapping_df$Sampling_year <- as.character(mapping_df$Sampling_year)

mapping_df <- mapping_df %>%
mutate(Level = factor(Level, levels = c("lower", "medium", "upper", "CAS")),
Type = factor(Type, levels = c("liverwort", "soil", "moss")),
Sampling_year = factor(Sampling_year, levels = c("2022", "2024", "2025")))  %>%
  arrange(Sampling_year, Type, Level, Description, Subsite) %>%   # hierarchical sorting
  mutate(
    Description = factor(Description, levels = unique(Description)),
    Subsite     = factor(Subsite, levels = unique(Subsite))
  )
# filter to keep soil only
mapping_df <- mapping_df %>%
filter(Type == "soil")

extended_sample_data <- mapping_df

eifel25_asv_table_long_plus <- eifel25_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID")

eifel22_asv_table_long_plus$Bio_SampleID <- as.character(eifel22_asv_table_long_plus$Bio_SampleID)
eifel22_asv_table_long_plus <- eifel22_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID")

soil_asv_table_long_plus <- soil_asv_table_long_plus %>%
left_join(extended_sample_data, by = "Bio_SampleID") 

ref_cols <- intersect(colnames(eifel22_asv_table_long_plus), colnames(eifel25_asv_table_long_plus))

# Select only those columns from each df
eifel25_sel <- eifel25_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols)) %>%
  mutate(SampleID = Bio_SampleID)

eifel22_sel <- eifel22_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols)) %>%
  mutate(SampleID = Bio_SampleID)

soil_sel <- soil_asv_table_long_plus %>%
  dplyr::select(all_of(ref_cols))  

eifel25_sel$SampleID <- as.character(eifel25_sel$SampleID)
eifel22_sel$SampleID <- as.character(eifel22_sel$SampleID)
soil_sel$SampleID <- as.character(soil_sel$SampleID)
# Bind
combined_asv_table_long_plus_ITS <- bind_rows(
  eifel25_sel,
  eifel22_sel,
  soil_sel
) %>%
filter(Bio_SampleID %in% extended_sample_data$Bio_SampleID)

asv_table_long_plus <- combined_asv_table_long_plus_ITS
asv_table_long_plus$SampleID <- asv_table_long_plus$Bio_SampleID
asv_table_long_plus$General_site <- factor(asv_table_long_plus$General_site,
                                           levels = c("Eifel site", "CAS"))


# --- 1. Filter families with >=1% mean RA in at least one site ---
fam_filter <- asv_table_long_plus %>%
  dplyr::group_by(Family, SampleID, General_site) %>%
  dplyr::summarise(RA = sum(RA, na.rm = TRUE), .groups = "drop") %>%
  group_by(General_site, Family) %>%
  dplyr::summarise(mean_RA = mean(RA), .groups = "drop") %>%
  group_by(Family) %>%
  dplyr::summarise(max_mean_RA = max(mean_RA, na.rm = TRUE)) %>%
  filter(Family != "unknown") %>%
  filter(max_mean_RA >= 0.01) %>%
  pull(Family)

filtered_df <- asv_table_long_plus %>%
  filter(Family %in% fam_filter)

# --- 2. Pivot to matrix: rows = Families, columns = Samples ---

lfc_mat <- filtered_df %>%
  dplyr::group_by(Family, SampleID) %>%
  dplyr::summarise(RA = sum(RA, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(
    names_from = SampleID,
    values_from = RA,
    values_fill = 0
  )
  lfc_mat <- as.data.frame(lfc_mat, check.names = FALSE)

rownames(lfc_mat) <- lfc_mat$Family
lfc_mat <- lfc_mat %>%
 dplyr::select(-Family) %>%
  as.matrix()

# --- 3. Column annotations (General_site) ---
sample_sites <- asv_table_long_plus %>%
  distinct(SampleID, General_site) %>%
  filter(SampleID %in% colnames(lfc_mat)) %>%
  arrange(match(SampleID, colnames(lfc_mat)))  # same order as matrix

sample_sites <- sample_sites %>%
  mutate(
    General_site = factor(
      General_site,
      levels = c("Eifel site", "CAS")
    )
  ) %>%
  arrange(General_site)

sample_order <- sample_sites$SampleID

lfc_mat <- lfc_mat[, sample_order, drop = FALSE]

col_anno_df <- data.frame(General_site = sample_sites$General_site)
rownames(col_anno_df) <- sample_sites$SampleID

col_palettes <- list(General_site = c("CAS" = "#000000", "Eifel site" = "#AA9486"))

# --- 4. Build heatmap ---
ht <- generate_heatmap_with_annotations(
  lfc_mat           = lfc_mat,
  color_type_diverging = FALSE,
  col_annotations   = col_anno_df,
  col_palettes      = col_palettes,
  heatmap_title     = "Family Relative Abundance",
  fontsize          = 10,
  width             = 8,
  height            = 24,
    show_row_names      = TRUE,
    show_col_names      = FALSE,
    separate_zero = TRUE
)

# --- 5. Legends ---
lgd_site <- Legend(title = "General site", at = names(col_palettes$General_site),
                   legend_gp = gpar(fill = unname(col_palettes$General_site)))

lgd_heat <- Legend(title = "Relative abundance",
                   col_fun = generate_col_fun_RA(lfc_mat, separate_zero = TRUE),
                   direction = "horizontal")

combined_lgd <- list(lgd_site, lgd_heat)

# --- 6. Save to PDF ---


pdf(paste0(figures_supplemental.dir, "eifel22_25/S_soilonly_fungi_heatmap_family_RA.pdf"),
    width = 6, height = 12)
# --- Force drawing in file device context ---
            draw(ht, 
                ht_gap = unit(0.5, "inch"),
                annotation_legend_list = combined_lgd,
                annotation_legend_side = "top",
                row_sub_title_side = "left",
                padding = unit(c(1,1,1,1), "cm")
                )

dev.off()

