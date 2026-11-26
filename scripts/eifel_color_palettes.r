######################
# Eifel 2025 and Eifel 2022 color palettes
#####################

mapping <- read.table(paste0(metadata.dir, "eifel_combined_mapping.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      filter(!grepl("H2O", SampleID))

# type

eifel_type_pal <- newpal(col = diverging_hcl(palette = "Lisbon", n = 5)[c(2:4)], names = c("liverwort", "soil", "moss"))

# description, grouped by type
eifel_description_type_pal <- generate_grouped_palette(
  data = mapping,
  group_col = "Type",
  item_col  = "Description",
  palette_map = list(
    # liverwort = "Greens",
    # soil      = "YlOrBr",
    # moss      = "BuPu"
        "liverwort" = "Blues",
    "soil" = "BrwnYl",
    "moss" = "Greens"
  ),
  increase_separation = TRUE,
  hue_span = 25,          
  c_range  = c(20, 80),   
  luminance = c(30, 90),  
  shuffle = FALSE
)

df <- data.frame(
  x = names(eifel_description_type_pal),
  y = 1,
  col = eifel_description_type_pal
)

p <- ggplot(df, aes(x = x, y = y, fill = col)) +
  geom_col(width = 0.9, color = NA) +
  scale_fill_identity() +
  labs(
    x = NULL,
    y = NULL
  ) +
  main_theme_paper +
  scale_y_continuous(expand = c(0,0)) +
  theme(
    axis.text.x = element_text(angle = 90),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    aspect.ratio = 2
  ) 

ggsave(
  filename = paste0(figures.dir, "temp.pdf"),
  plot = p,
  width = half_page_width,
  height = 3*1/2*half_page_width,
  units = "mm",
  dpi = 300
)
 
# Subsite, grouped by Level
eifel_subsite_level_pal <- generate_grouped_palette(
  data = mapping,
  group_col = "Level",
  item_col = "Subsite",
  palette_map = list(
    "lower" = "Emrld",
    "medium" = "Purp",
    "upper" = "Peach"
  ),
  luminance = c(30,90),
  power = 1.5
)

# Subsite, grouped by type
eifel_subsite_type_pal <- generate_grouped_palette(
  data = mapping,
  group_col = "Type",
  item_col = "Subsite",
  palette_map = list(
    "liverwort" = "Blues",
    "soil" = "BrwnYl",
    "moss" = "Greens"
  ),
  luminance = c(30,90),
  power = 1.2,
  increase_separation = TRUE,
  hue_span = 25,          
  c_range  = c(20, 80),   
  shuffle = FALSE
)

df <- data.frame(
  x = names(eifel_subsite_type_pal),
  y = 1,
  col = eifel_subsite_type_pal
)

p <- ggplot(df, aes(x = x, y = y, fill = col)) +
  geom_col(width = 0.9, color = NA) +
  scale_fill_identity() +
  labs(
    x = NULL,
    y = NULL
  ) +
  main_theme_paper +
  scale_y_continuous(expand = c(0,0)) +
  theme(
    axis.text.x = element_text(angle = 90),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    aspect.ratio = 2
  ) 

ggsave(
  filename = paste0(figures.dir, "temp.pdf"),
  plot = p,
  width = half_page_width,
  height = 3*1/2*half_page_width,
  units = "mm",
  dpi = 300
)
 

eifel_subsite_type_pal_CAS <- c(eifel_subsite_type_pal, newpal(col = c("#000000"), names = "CAS"))
eifel_subsite_level_pal_CAS <- c(eifel_subsite_level_pal, newpal(col = c("#000000"), names = "CAS"))
eifel_description_type_pal_CAS <- c(eifel_description_type_pal, newpal(col = c("#000000"), names = "CAS"))



# add colors to the bact_tax_family_pal_allu (it lacks 1)
new_fams <- c("SJA-28 inc. sed.")

# Make sure they don't already exist (avoids accidental overwrite)
new_fams <- setdiff(new_fams, names(bact_tax_family_pal_allu))

# Pick 2 distinguishable colors from a Terrain HCL palette
# (using more than 2 and selecting spread-out positions gives better separation)
terrain_pool <- sequential_hcl(8, palette = "Terrain")
new_cols <- terrain_pool[c(2, 7)][seq_along(new_fams)]  # robust if 1 or 2 are missing

names(new_cols) <- new_fams
# Add them
temp_pal1 <- bact_tax_family_pal_allu[c("unique low abundant", "unknown")]
temp_pal2 <- bact_tax_family_pal_allu[c("shared low abundant")]
temp_pal3 <- bact_tax_family_pal_allu[!(names(bact_tax_family_pal_allu) %in% c("unique low abundant", "unknown","shared low abundant"))]
temp_pal4 <- c(temp_pal3, new_cols)
bact_tax_family_pal_allu_new <-  c(temp_pal1, temp_pal4[sort(names(temp_pal4))], temp_pal2)

fungi_tax_family_pal_allu_new <- fungi_tax_family_pal_allu


# palette for 18S
eifel25_asv_table_long_plus <- read.table(paste0(output_Eifel25_18S.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "") %>%
                      dplyr::select("SampleID", "ID", "Counts", "Taxon", "Domain",
                      "Supergroup","Division", "Subdivision", "Class", "Order","Family", "Genus","Species", "RA", "Depth")
eifel22_asv_table_long_plus <- read.table(paste0(output_Eifel_18S.dir, "asv_table_long_plus.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = '', comment.char = "")      %>%
                      dplyr::select("SampleID", "ID", "Counts", "Taxon", "Domain",
                      "Supergroup","Division", "Subdivision", "Class", "Order","Family", "Genus","Species", "RA", "Depth")             

eifel22_asv_table_long_plus <- eifel22_asv_table_long_plus[, colnames(eifel25_asv_table_long_plus)]
eifel_temp <- rbind(eifel25_asv_table_long_plus, eifel22_asv_table_long_plus)
asv_table_long_plus_allu <-  prepare_alluvial_data(eifel_temp,
tax_level = "Family",
SampleID_col = "SampleID",
group_col = c("SampleID"),
clean_taxonomy = TRUE
)
families18S <- asv_table_long_plus_classified <-  classify_taxa_patterns(
  data = asv_table_long_plus_allu,
  tax_level = "Family",
  group_col = c("SampleID"),
  low_abundance_threshold = 0.001
)

euk_tax_family_pal_allu <- generate_alluvial_palette(families18S,
tax_level = "Family",
  luminance = c(20,90),
  cmax = 25,
  power = 1.2
)

df <- data.frame(
  x = names(euk_tax_family_pal_allu),
  y = 1,
  col = euk_tax_family_pal_allu
)

p <- ggplot(df, aes(x = x, y = y, fill = col)) +
  geom_col(width = 0.9, color = NA) +
  scale_fill_identity() +
  labs(
    x = NULL,
    y = NULL
  ) +
  main_theme_paper +
  scale_y_continuous(expand = c(0,0)) +
  theme(
    axis.text.x = element_text(angle = 90),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    aspect.ratio = 2
  ) 

ggsave(
  filename = paste0(figures.dir, "temp.pdf"),
  plot = p,
  width = half_page_width,
  height = 3*1/2*half_page_width,
  units = "mm",
  dpi = 300
)

