######################
# Supplemental figures related to figure 4:
# flask, CC-1690
######################
######################

######################
################################
# Supplemental flask figure
# - Chlamy with time: RA in CC-1690 phycosphere / RA in no alga control
#   (mean-first approach: collapse replicates first, then ratio)
################################

# Rarefied matrix
average_raref_matrix <- read.table(
  paste0(output_flask_16S.dir, "average_raref_matrix_flask_v2.tsv"),
  sep = "\t", quote = "", header = T, check.names = F
)
average_raref_matrix <- as.matrix(average_raref_matrix)

# Mapping
mapping4phyloseq_16S <- read.table(
  file = paste0(output_flask_16S.dir, "mapping.tsv"),
  sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?"
)
mapping4phyloseq_16S$SampleID <- as.character(mapping4phyloseq_16S$SampleID)

extended_sample_data <- mapping4phyloseq_16S %>%
  filter(SampleID %in% colnames(average_raref_matrix)) %>%
  mutate(
    Alga_presence = ifelse(Treatment %in% c("Input CAS-derived bacteria", "No alga control"), "No alga", "Alga"),
    Timepoint = gsub("d", "day ", timepoint)
  ) %>%
  filter(Treatment %in% c("Input CAS-derived bacteria", "C. reinhardtii (CC-1690)", "No alga control"))

average_raref_matrix <- average_raref_matrix[, colnames(average_raref_matrix) %in% extended_sample_data$SampleID]

#ASV table
asv_table_long_plus_16S <- read.table(
  file = paste0(output_flask_16S.dir, "asv_table_long_plus.tsv"),
  sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  filter(SampleID %in% extended_sample_data$SampleID) %>%
  mutate(
    Alga_presence = ifelse(Treatment %in% c("Input CAS-derived bacteria", "No alga control"), "No alga", "Alga"),
    Timepoint = gsub("d", "day ", timepoint)
  ) %>%
  replace_incertae_sedis_NAs()

asv_table_long_plus_16S <- asv_table_long_plus_16S %>%
  group_by(SampleID, Timepoint, Treatment, Tax_Time, Family) %>%
    dplyr::summarize(RA = sum(RA), .groups = "drop") %>%
    ungroup() %>%
  group_by(SampleID) %>%
  # if a Family is missing in a sample, add it with RA = 0
  complete(Family = unique(pull(asv_table_long_plus_16S, Family)), fill = list(RA = 0)) %>%
  # fill in the other info for the newly added rows (according to the SampleID)
  fill(Timepoint, Treatment, Tax_Time, .direction = "downup") %>%
  group_by(Timepoint, Treatment, Tax_Time, Family) %>%
    dplyr::summarize(RA = mean(RA), .groups = "drop") %>%
    group_by(Timepoint, Treatment, Tax_Time) %>%
    dplyr::mutate(RA = RA / sum(RA))


pre_ratio_df <- asv_table_long_plus_16S %>%     
  ungroup()
# Extract groups
temp_cc1690 <- pre_ratio_df %>%
  filter(Treatment == "C. reinhardtii (CC-1690)") %>%
  dplyr::select(-c("Treatment", "Tax_Time")) %>%
  dplyr::rename(CC1690_RA = RA)

temp_c <- pre_ratio_df %>%
  filter(Treatment == "No alga control") %>%
  dplyr::select(-c("Treatment", "Tax_Time")) %>%
  dplyr::rename(control_RA = RA)

# Ratio calculation
squish_limit <- 20

ratio_df <- left_join(temp_cc1690, temp_c) %>%
  filter(
    (CC1690_RA >= 0.01 & !(is.na(control_RA))) |
      (control_RA >= 0.01 & !(is.na(CC1690_RA))) |
      (CC1690_RA >= 0.01 & is.na(control_RA)) |
      (control_RA >= 0.01 & is.na(CC1690_RA))
  ) %>%
  mutate(
    Ratio_chlamy2control = case_when(
      is.na(control_RA) & CC1690_RA > 0 ~ Inf,       # Chlamy-only
      is.na(CC1690_RA) & control_RA > 0 ~ 0,         # Control-only
      is.na(control_RA) & is.na(CC1690_RA) ~ NA_real_, # absent in both
      TRUE ~ CC1690_RA / control_RA
    )
  ) %>%
  filter(!is.na(Ratio_chlamy2control)) %>%
  mutate(
    case_type = case_when(
      is.infinite(Ratio_chlamy2control) ~ "Only Chlamy",
      TRUE ~ "normal"
    ),
    Ratio_squish = scales::squish(Ratio_chlamy2control, range = c(1/squish_limit, squish_limit)),
    Ratio_label = case_when(
      is.infinite(Ratio_chlamy2control) ~ "",
      Ratio_chlamy2control == 0 ~ "0",
      TRUE ~ sprintf("%.2f", Ratio_chlamy2control)
    )
  ) %>%
  mutate()

# Colors
cb_palette <- colorspace::diverging_hcl(
  100, h = c(240, 0), c = 100, l = c(35, 95), power = 1
)
deep_red <- cb_palette[length(cb_palette)]  # deep red for "only Chlamy"

ratio_df$Family <- factor(
  ratio_df$Family,
  levels = rev(intersect(names(bact_tax_family_pal_allu), ratio_df$Family))
)

# Plot
ratio_tiles <- ggplot(ratio_df, aes(x = Timepoint, y = Family)) +
  geom_tile(data = subset(ratio_df, case_type == "normal"),
            aes(fill = Ratio_squish), color = "white") +
  geom_tile(data = subset(ratio_df, case_type == "Only Chlamy"),
            fill = deep_red, color = "white") +
  geom_text(aes(label = Ratio_label), size = 3) +
  scale_fill_gradientn(
    name = "RA in CC-1690 / RA in no alga control",
    colors = cb_palette,
    limits = c(1/squish_limit, squish_limit),
    trans = "log10",
    breaks = c(1/squish_limit, 1, squish_limit),
    labels = c(paste(1/squish_limit), "1", paste(squish_limit)),
    guide = guide_colorbar(order = 1)
  ) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = subset(ratio_df, case_type == "Only Chlamy"),
            aes(fill = case_type), color = "white") +
  scale_fill_manual(
    name = "Special cases",
    values = c("Only Chlamy" = deep_red),
    labels = c("Only Chlamy" = "Present in CC-1690 phycosphere only"),
    guide = guide_legend(order = 2, override.aes = list(color = deep_red))
  ) +
  ylab("Family") +
  xlab("Timepoint") +
  scale_y_discrete(limits = levels(ratio_df$Family)) +
  main_theme_paper +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.box = "vertical",
    legend.title.position = "top"
  ) +
  scale_y_discrete(limits = levels(ratio_df$Family))


ggsave(
  filename = paste0(figures_supplemental.dir, "flask_CC1690/S_ratioChlamy2control_tiles.pdf"),
  plot = ratio_tiles,
  width = half_page_width, height = twothirds_page_width,
  units = "mm", dpi = 600
)