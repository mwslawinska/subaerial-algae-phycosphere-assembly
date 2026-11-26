######################
# Enrichment
# 16S, Bacteria
# using Wilcoxon test multiple times

# fresh version

######################
# parameters

alpha <- 0.05               # significance threshold
p.adj.method <- "BH"      # FDR p-value adjustment method



######################
# Load necessary data (preprocessed before)
asv_table <- read.table(paste0(output_soil_16S.dir, "asv_table_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
asv_table_norm <- read.table(paste0(output_soil_16S.dir, "asv_table_norm_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)

bact_taxonomy <- read.table(paste0(base.dir, "/output/soil/16S/16S_taxonomy.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T)
mapping4phyloseq_16S <- read.table(file = paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping4phyloseq_16S$SampleID <- as.character(mapping4phyloseq_16S$SampleID)

extended_sample_data <- mapping4phyloseq_16S %>%
  mutate(Treatment_color = Treatment) %>%
  mutate(Algae_group = case_when(
    is.na(Algae_group) & Treatment == "Input CAS" ~ "Input CAS",
    is.na(Algae_group) & Treatment %in% c("No alga control, dark", "No alga control, day/night") ~ "No alga control",
    TRUE ~ Algae_group
  ),
  Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"))

design_subset <- extended_sample_data 

identical(colnames(asv_table), colnames(asv_table_norm))

keep <- design_subset$SampleID
asv_table     <- asv_table[   , keep]
asv_table_norm<- asv_table_norm[, keep]

# Define threshold
treatments_of_interest <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                                 c("Input CAS, bulk soil"))]

# Count number of samples per Treatment_layer
treatment_counts <- table(design_subset$Treatment_layer)

# Total number of samples
samples_of_interest <- design_subset %>%
  filter(Treatment_layer %in% treatments_of_interest) %>%
  dplyr::select(SampleID)
total_samples <- ncol(asv_table_norm[colnames(asv_table_norm) %in% samples_of_interest$SampleID])

# Calculate min prevalence fraction
min_prevalence_fraction <- 1 / total_samples
min_prevalence_count <- 1  # for clarity

# Threshold for abundance
min_abundance <- 0.005

# Filter ASVs: present in at least min_group_size samples with RA ≥ min_abundance
above_thresh <- asv_table_norm >= min_abundance
prevalence_count <- rowSums(above_thresh)
asv_keep <- prevalence_count >= min_prevalence_count

# Apply filter
asv_table_subset <- asv_table[asv_keep, ]
asv_table_norm_subset<- asv_table_norm[asv_keep, ]

# 🔍 Print summary
cat("Filtering summary:\n")
cat(" - Total samples:", total_samples, "\n")
cat(" - Minimum prevalence threshold (samples):", min_prevalence_count, "\n")
cat(" - Minimum abundance threshold:", min_abundance, "\n")
cat(" - ASVs retained after filtering:", sum(asv_keep), "/", length(asv_keep), "\n\n")

# remove empty rows from the ASV table

idx <- rowSums(asv_table_norm_subset)!=0
asv_table_subset <- asv_table_subset[idx, ]
asv_table_norm_subset <- asv_table_norm_subset[idx, ]


# create data frame of RAs
# Melt the data frame
asv_table_subset_norm_temp <- asv_table_norm_subset
asv_table_subset_norm_temp$ASV <- rownames(asv_table_norm_subset)
df <- reshape2::melt(asv_table_subset_norm_temp, id.vars = "ASV", variable.name = "SampleID", value.name = "RA")

# Rename the columns
df <- cbind(df, design_subset[match(df$SampleID, design_subset$SampleID), -1])

# determine ASV enrichment status

asvs <- rownames(asv_table_norm_subset)


# get vectors of relative abundances for each subset of samples
# our reference: Input CAS
# p.vals_ref_output what is enriched in input soil in comparison to output compartments
# p.vals_ref_phycosphere what is enriched in input soil in comparison to phycosphere compartments
# p.vals_output_ref what is enriched in  output compartments in comparison to the reference (input soil)
# p.vals_phycosphere_ref what is enriched in phycosphere compartments in comparison to the reference (input soil)
# p.vals_surface what is enriched in surface samples in comparison to input CAS
# p.vals_deep what is enriched in deep samples in comparison to input CAS
# p.vals_chlorophyta what is enriched in Chlorophyta phycosphere samples in comparison to input CAS
# p.vals_streptophyta what is enriched in Streptophyta phycosphere samples in comparison to input CAS
p.vals_ref_output <- p.vals_ref_phycosphere <- p.vals_output_ref <- p.vals_phycosphere_ref <- p.vals_surface <- p.vals_deep <- p.vals_chlorophyta <- p.vals_streptophyta <- data.frame(ASV=asvs, p=NA, p.adj = NA)

design_subset$Treatment_layer <- factor(design_subset$Treatment_layer, levels = treatment_layer_legend_order)

output_compartments <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                              c("Input CAS, bulk soil"))]

surface_compartments <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                               c("Input CAS, bulk soil",
                                                                 "No alga control, dark, deep",
                                                                 "No alga control, day/night, deep"))]

deep_compartments <- treatment_layer_legend_order[treatment_layer_legend_order %in%  c("No alga control, dark, deep", "No alga control, day/night, deep")]

phycosphere_compartments <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                                   c("Input CAS, bulk soil",
                                                                     "No alga control, dark, deep",
                                                                     "No alga control, day/night, deep",
                                                                     "No alga control, dark, surface",
                                                                     "No alga control, day/night, surface"))]

chlorophyta_compartments <- c("C. reinhardtii (CC-1690), surface", "L. mokradensis, surface", 
                              "Rhexinema sp., surface", "H. basiliensis, surface","Microthamnion sp., surface")

streptophyta_compartments <- c("Klebsormidium sp., surface", "S. muscicola, surface", 
                                "Cosmarium sp., surface", "Actinotaenium sp., surface")

# compute p values for each ASV
for (i in 1:length(asvs)) {
  asv <- asvs[i]
  df_asv <- df[df$ASV == asv, ]
  
  # reference group (e.g., Input CAS, bulk soil)
  a <- df_asv$RA[df_asv$Treatment_layer == "Input CAS, bulk soil"]
  
  # -----------------------
  # output compartments
  # -----------------------
  b <- unlist(lapply(output_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(b) < 2 || length(a) < 2) {
    p.vals_ref_output$p[i] <- NA
    message("Skipping ASV ", asv, " (ref_output) - insufficient data.")
  } else {
    p.vals_ref_output$p[i] <- wilcox.test(a, b, alternative = "greater", exact = FALSE)$p.value
  }

  if (length(b) < 2 || length(a) < 2) {
    p.vals_output_ref$p[i] <- NA
    message("Skipping ASV ", asv, " (output_ref) - insufficient data.")
  } else {
    p.vals_output_ref$p[i] <- wilcox.test(b, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # phycosphere compartments
  # -----------------------
  c <- unlist(lapply(phycosphere_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(c) < 2 || length(a) < 2) {
    p.vals_ref_phycosphere$p[i] <- NA
    message("Skipping ASV ", asv, " (ref_phycosphere) - insufficient data.")
  } else {
    p.vals_ref_phycosphere$p[i] <- wilcox.test(a, c, alternative = "greater", exact = FALSE)$p.value
  }

  if (length(c) < 2 || length(a) < 2) {
    p.vals_phycosphere_ref$p[i] <- NA
    message("Skipping ASV ", asv, " (phycosphere_ref) - insufficient data.")
  } else {
    p.vals_phycosphere_ref$p[i] <- wilcox.test(c, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # surface compartments
  # -----------------------
  d <- unlist(lapply(surface_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(d) < 2 || length(a) < 2) {
    p.vals_surface$p[i] <- NA
    message("Skipping ASV ", asv, " (surface) - insufficient data.")
  } else {
    p.vals_surface$p[i] <- wilcox.test(d, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # deep compartments
  # -----------------------
  f <- unlist(lapply(deep_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(f) < 2 || length(a) < 2) {
    p.vals_deep$p[i] <- NA
    message("Skipping ASV ", asv, " (deep) - insufficient data.")
  } else {
    p.vals_deep$p[i] <- wilcox.test(f, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # chlorophyta compartments
  # -----------------------
  g <- unlist(lapply(chlorophyta_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(g) < 2 || length(a) < 2) {
    p.vals_chlorophyta$p[i] <- NA
    message("Skipping ASV ", asv, " (chlorophyta) - insufficient data.")
  } else {
    p.vals_chlorophyta$p[i] <- wilcox.test(g, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # streptophyta compartments
  # -----------------------
  h <- unlist(lapply(streptophyta_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(h) < 2 || length(a) < 2) {
    p.vals_streptophyta$p[i] <- NA
    message("Skipping ASV ", asv, " (streptophyta) - insufficient data.")
  } else {
    p.vals_streptophyta$p[i] <- wilcox.test(h, a, alternative = "greater", exact = FALSE)$p.value
  }
}


# Initialize a list to store p-values data frames for each output compartment
p.vals_list <- list(
  "p.vals_Dd" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_Ld" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_Ds" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_Ls" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1690" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1030" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1032" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1033" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1108" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1122" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1126" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1127" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1134" = data.frame(ASV=asvs, p=NA, p.adj=NA)
)

names4list <- c(
  "p.vals_Dd",
  "p.vals_Ld",
  "p.vals_Ds",
  "p.vals_Ls",
  "p.vals_1690",
  "p.vals_1030",
  "p.vals_1032",
  "p.vals_1033",
  "p.vals_1108",
  "p.vals_1122",
  "p.vals_1126",
  "p.vals_1127",
  "p.vals_1134"
)

print(paste0("Output compartments are: ", output_compartments))
print(paste0("names4list are: ", names4list))
# Loop over each ASV
for (i in 1:length(asvs)) {
  asv <- asvs[i]
  df_asv <- df[df$ASV == asv, ]
  
  # Reference: deep soil, dark controls
  a <- df_asv$RA[df_asv$Treatment_layer=="Input CAS, bulk soil"]
  
  # Loop over each output compartment
  for (j in seq_along(output_compartments)) {
    compartment <- output_compartments[j]
    name <- names4list[j]
    
    # Get vector of relative abundances for the current output compartment
    b <- df_asv$RA[df_asv$Treatment_layer == compartment]
    
    # Perform the test
    if (length(b) < 2 || length(a) < 2) {
      p_value <- NA  # Too few observations to test
      message("Skipping ASV ", asv, " in compartment ", compartment, " due to insufficient data.")
    } else {
      p_value <- wilcox.test(b, a, alternative="greater", exact=FALSE)$p.value
    }
    
    # Initialize the data frame if it doesn't exist
    if (is.null(p.vals_list[[name]])) {
      p.vals_list[[name]] <- data.frame(ASV=asvs, p=NA, p.adj=NA, stringsAsFactors=FALSE)
    }
    
    # Store the result in the corresponding data frame
    p.vals_list[[name]]$p[i] <- p_value
  }
}


# add the other enrichments
p.vals_list[["p.vals_ref_output"]] <- p.vals_ref_output
p.vals_list[["p.vals_ref_phycosphere"]] <- p.vals_ref_phycosphere
p.vals_list[["p.vals_output_ref"]] <- p.vals_output_ref
p.vals_list[["p.vals_phycosphere_ref"]] <- p.vals_phycosphere_ref
p.vals_list[["p.vals_surface"]] <- p.vals_surface
p.vals_list[["p.vals_deep"]] <- p.vals_deep
p.vals_list[["p.vals_chlorophyta"]] <- p.vals_chlorophyta
p.vals_list[["p.vals_streptophyta"]] <- p.vals_streptophyta


# add per compartment p.adj.compartment
for (name in names(p.vals_list)) {
  df <- p.vals_list[[name]]
  df$p.adj.compartment <- p.adjust(df$p, method = p.adj.method)
  p.vals_list[[name]] <- df
}


# Which ASVs are significantly enriched?
# Stack the results into one long data.frame, adding a column “Enriched_compartment”
long_p <- dplyr::bind_rows(
  lapply(names(p.vals_list), function(comp) {
    df <- p.vals_list[[comp]]
    df$Enriched_compartment <- comp
    df
  })
)

# Perform a single global p.adjust across all rows 
# multiple‐testing correction taking into account every ASV×compartment test
long_p$p.adj.global <- p.adjust(long_p$p, method = p.adj.method)

# Now you can pull out significant ASVs with the global adjustment:
signif_global <- long_p %>%
  filter(p.adj.global < alpha) %>%
  dplyr::select(Enriched_compartment, ASV, p, p.adj.compartment, p.adj.global)


treatment_compartments_df <- data.frame( 
  Enriched_compartment = c(
  "p.vals_Dd",
  "p.vals_Ld",
  "p.vals_Ds",
  "p.vals_Ls",
    "p.vals_1690",
    "p.vals_1030",
    "p.vals_1032",
    "p.vals_1033",
    "p.vals_1108",
    "p.vals_1122",
    "p.vals_1126",
    "p.vals_1127",
    "p.vals_1134",
   "p.vals_ref_output",
"p.vals_ref_phycosphere",
"p.vals_output_ref",
"p.vals_phycosphere_ref",
"p.vals_surface",
"p.vals_deep",
"p.vals_chlorophyta",
"p.vals_streptophyta"
  ), 
  Enriched_compartment_description = c(
    treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                           c("Input CAS, bulk soil"))],
    "enriched in input CAS in comparison with output samples",
    "enriched in input CAS in comparison with phycosphere samples",
    "enriched in output samples in comparison with input CAS",
    "enriched in phycosphere samples in comparison with input CAS",
    "enriched in surface samples in comparison with input CAS",
    "enriched in deep samples in comparison with input CAS",
    "enriched in Chlorophyta in comparison with input CAS",
    "enriched in Streptophyta in comparison with input CAS"
  ))

significant_ASVs_df <- signif_global %>%
  left_join(treatment_compartments_df) %>%
  mutate(Comparison = "reference group: Input CAS, bulk soil",
         method = "Wilcoxon",
         N_ASVs = length(asvs),
         Filtering = paste0("Minimum abundance threshold: ", min_abundance, "; ",
                            "Minimum prevalence threshold (samples): ", min_prevalence_count))


write.table(significant_ASVs_df, paste0(output_soil_16S.dir, "wilcoxon_ref_input_filtering005sample1_significant_ASVs_enrichment_new.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)


######################
# with No alga control, deep, dark as reference
asv_table <- read.table(paste0(output_soil_16S.dir, "asv_table_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
asv_table_norm <- read.table(paste0(output_soil_16S.dir, "asv_table_norm_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)

bact_taxonomy <- read.table(paste0(base.dir, "/output/soil/16S/16S_taxonomy.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T)
mapping4phyloseq_16S <- read.table(file = paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping4phyloseq_16S$SampleID <- as.character(mapping4phyloseq_16S$SampleID)

extended_sample_data <- mapping4phyloseq_16S %>%
  mutate(Treatment_color = Treatment) %>%
  mutate(Algae_group = case_when(
    is.na(Algae_group) & Treatment == "Input CAS" ~ "Input CAS",
    is.na(Algae_group) & Treatment %in% c("No alga control, dark", "No alga control, day/night") ~ "No alga control",
    TRUE ~ Algae_group
  ),
  Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"))

design_subset <- extended_sample_data %>%
filter(Treatment != "Input CAS")

identical(colnames(asv_table), colnames(asv_table_norm))

keep <- design_subset$SampleID
asv_table     <- asv_table[   , keep]
asv_table_norm<- asv_table_norm[, keep]

# Define threshold
treatments_of_interest <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                                 c("No alga control, dark, deep"))]

# Count number of samples per Treatment_layer
treatment_counts <- table(design_subset$Treatment_layer)

# Total number of samples
samples_of_interest <- design_subset %>%
  filter(Treatment_layer %in% treatments_of_interest) %>%
  dplyr::select(SampleID)
total_samples <- ncol(asv_table_norm[colnames(asv_table_norm) %in% samples_of_interest$SampleID])

# Calculate min prevalence fraction
min_prevalence_fraction <- 1 / total_samples
min_prevalence_count <- 1  # for clarity

# Threshold for abundance
min_abundance <- 0.005

# Filter ASVs: present in at least min_group_size samples with RA ≥ min_abundance
above_thresh <- asv_table_norm >= min_abundance
prevalence_count <- rowSums(above_thresh)
asv_keep <- prevalence_count >= min_prevalence_count

# Apply filter
asv_table_subset <- asv_table[asv_keep, ]
asv_table_norm_subset<- asv_table_norm[asv_keep, ]

# 🔍 Print summary
cat("Filtering summary:\n")
cat(" - Total samples:", total_samples, "\n")
cat(" - Minimum prevalence threshold (samples):", min_prevalence_count, "\n")
cat(" - Minimum abundance threshold:", min_abundance, "\n")
cat(" - ASVs retained after filtering:", sum(asv_keep), "/", length(asv_keep), "\n\n")

# remove empty rows from the ASV table

idx <- rowSums(asv_table_norm_subset)!=0
asv_table_subset <- asv_table_subset[idx, ]
asv_table_norm_subset <- asv_table_norm_subset[idx, ]


# create data frame of RAs
# Melt the data frame
asv_table_subset_norm_temp <- asv_table_norm_subset
asv_table_subset_norm_temp$ASV <- rownames(asv_table_norm_subset)
df <- reshape2::melt(asv_table_subset_norm_temp, id.vars = "ASV", variable.name = "SampleID", value.name = "RA")

# Rename the columns
df <- cbind(df, design_subset[match(df$SampleID, design_subset$SampleID), -1])

# determine ASV enrichment status

asvs <- rownames(asv_table_norm_subset)


# get vectors of relative abundances for each subset of samples
# our reference: "No alga control, dark, deep"
# p.vals_ref_output what is enriched in "No alga control, dark, deep" in comparison to output compartments
# p.vals_ref_phycosphere what is enriched in "No alga control, dark, deep" in comparison to phycosphere compartments
# p.vals_output_ref what is enriched in  output compartments in comparison to the reference 
# p.vals_phycosphere_ref what is enriched in phycosphere compartments in comparison to the reference 
# p.vals_surface what is enriched in surface samples in comparison to the reference
# p.vals_chlorophyta what is enriched in Chlorophyta phycosphere samples in comparison to the reference
# p.vals_streptophyta what is enriched in Streptophyta phycosphere samples in comparison to  the reference

p.vals_ref_output <- p.vals_ref_phycosphere <- p.vals_output_ref <- p.vals_phycosphere_ref <- p.vals_surface <- p.vals_deep <- p.vals_chlorophyta <- p.vals_streptophyta <- data.frame(ASV=asvs, p=NA, p.adj = NA)

design_subset$Treatment_layer <- factor(design_subset$Treatment_layer, levels = treatment_layer_legend_order)

output_compartments <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                              c("Input CAS, bulk soil",
                                                                 "No alga control, dark, deep"))]

surface_compartments <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                               c("Input CAS, bulk soil",
                                                                 "No alga control, dark, deep",
                                                                 "No alga control, day/night, deep"))]

phycosphere_compartments <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                                   c("Input CAS, bulk soil",
                                                                     "No alga control, dark, deep",
                                                                     "No alga control, day/night, deep",
                                                                     "No alga control, dark, surface",
                                                                     "No alga control, day/night, surface"))]

chlorophyta_compartments <- c("C. reinhardtii (CC-1690), surface", "L. mokradensis, surface", 
                              "Rhexinema sp., surface", "H. basiliensis, surface","Microthamnion sp., surface")

streptophyta_compartments <- c("Klebsormidium sp., surface", "S. muscicola", 
                                "Cosmarium sp., surface", "Actinotaenium sp., surface")


# compute p values for each ASV
# compute p values for each ASV safely
for (i in 1:length(asvs)) {
  asv <- asvs[i]
  df_asv <- df[df$ASV == asv, ]
  
  # reference: No alga control, dark, deep
  a <- df_asv$RA[df_asv$Treatment_layer == "No alga control, dark, deep"]
  
  # -----------------------
  # output compartments
  # -----------------------
  b <- unlist(lapply(output_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(b) < 2 || length(a) < 2) {
    p.vals_ref_output$p[i] <- NA
    message("Skipping ASV ", asv, " (ref_output) - insufficient data.")
  } else {
    p.vals_ref_output$p[i] <- wilcox.test(a, b, alternative = "greater", exact = FALSE)$p.value
  }

  if (length(b) < 2 || length(a) < 2) {
    p.vals_output_ref$p[i] <- NA
    message("Skipping ASV ", asv, " (output_ref) - insufficient data.")
  } else {
    p.vals_output_ref$p[i] <- wilcox.test(b, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # phycosphere compartments
  # -----------------------
  c <- unlist(lapply(phycosphere_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(c) < 2 || length(a) < 2) {
    p.vals_ref_phycosphere$p[i] <- NA
    message("Skipping ASV ", asv, " (ref_phycosphere) - insufficient data.")
  } else {
    p.vals_ref_phycosphere$p[i] <- wilcox.test(a, c, alternative = "greater", exact = FALSE)$p.value
  }

  if (length(c) < 2 || length(a) < 2) {
    p.vals_phycosphere_ref$p[i] <- NA
    message("Skipping ASV ", asv, " (phycosphere_ref) - insufficient data.")
  } else {
    p.vals_phycosphere_ref$p[i] <- wilcox.test(c, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # surface compartments
  # -----------------------
  d <- unlist(lapply(surface_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(d) < 2 || length(a) < 2) {
    p.vals_surface$p[i] <- NA
    message("Skipping ASV ", asv, " (surface) - insufficient data.")
  } else {
    p.vals_surface$p[i] <- wilcox.test(d, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # chlorophyta compartments
  # -----------------------
  g <- unlist(lapply(chlorophyta_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(g) < 2 || length(a) < 2) {
    p.vals_chlorophyta$p[i] <- NA
    message("Skipping ASV ", asv, " (chlorophyta) - insufficient data.")
  } else {
    p.vals_chlorophyta$p[i] <- wilcox.test(g, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # streptophyta compartments
  # -----------------------
  h <- unlist(lapply(streptophyta_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(h) < 2 || length(a) < 2) {
    p.vals_streptophyta$p[i] <- NA
    message("Skipping ASV ", asv, " (streptophyta) - insufficient data.")
  } else {
    p.vals_streptophyta$p[i] <- wilcox.test(h, a, alternative = "greater", exact = FALSE)$p.value
  }

  # Optional: show progress
  message("Processed ASV ", i, "/", length(asvs), " (", asv, ")")
}


# Initialize a list to store p-values data frames for each output compartment
p.vals_list <- list(
  "p.vals_Ld" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_Ds" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_Ls" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1690" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1030" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1032" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1033" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1108" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1122" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1126" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1127" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1134" = data.frame(ASV=asvs, p=NA, p.adj=NA)
)

names4list <- c(
  "p.vals_Ld",
  "p.vals_Ds",
  "p.vals_Ls",
  "p.vals_1690",
  "p.vals_1030",
  "p.vals_1032",
  "p.vals_1033",
  "p.vals_1108",
  "p.vals_1122",
  "p.vals_1126",
  "p.vals_1127",
  "p.vals_1134"
)

print(paste0("Output compartments are: ", output_compartments))
print(paste0("names4list are: ", names4list))

# Loop over each ASV
for (i in 1:length(asvs)) {
  asv <- asvs[i]
  df_asv <- df[df$ASV == asv, ]
  
  # Reference: deep soil, dark controls
  a <- df_asv$RA[df_asv$Treatment_layer=="No alga control, dark, deep"]
  
  # Loop over each output compartment
  for (j in seq_along(output_compartments)) {
    compartment <- output_compartments[j]
    name <- names4list[j]
    
    # Get vector of relative abundances for the current output compartment
    b <- df_asv$RA[df_asv$Treatment_layer == compartment]
    
    # Perform the test
    if (length(b) < 2 || length(a) < 2) {
      p_value <- NA  # Too few observations to test
      message("Skipping ASV ", asv, " in compartment ", compartment, " due to insufficient data.")
    } else {
      p_value <- wilcox.test(b, a, alternative="greater", exact=FALSE)$p.value
    }
    
    # Initialize the data frame if it doesn't exist
    if (is.null(p.vals_list[[name]])) {
      p.vals_list[[name]] <- data.frame(ASV=asvs, p=NA, p.adj=NA, stringsAsFactors=FALSE)
    }
    
    # Store the result in the corresponding data frame
    p.vals_list[[name]]$p[i] <- p_value
  }
}


# add the other enrichments
p.vals_list[["p.vals_ref_output"]] <- p.vals_ref_output
p.vals_list[["p.vals_ref_phycosphere"]] <- p.vals_ref_phycosphere
p.vals_list[["p.vals_output_ref"]] <- p.vals_output_ref
p.vals_list[["p.vals_phycosphere_ref"]] <- p.vals_phycosphere_ref
p.vals_list[["p.vals_surface"]] <- p.vals_surface
p.vals_list[["p.vals_chlorophyta"]] <- p.vals_chlorophyta
p.vals_list[["p.vals_streptophyta"]] <- p.vals_streptophyta


# add per compartment p.adj.compartment
for (name in names(p.vals_list)) {
  df <- p.vals_list[[name]]
  df$p.adj.compartment <- p.adjust(df$p, method = p.adj.method)
  p.vals_list[[name]] <- df
}


# Which ASVs are significantly enriched?
# Stack the results into one long data.frame, adding a column “Enriched_compartment”
long_p <- dplyr::bind_rows(
  lapply(names(p.vals_list), function(comp) {
    df <- p.vals_list[[comp]]
    df$Enriched_compartment <- comp
    df
  })
)

# Perform a single global p.adjust across all rows 
# multiple‐testing correction taking into account every ASV×compartment test
long_p$p.adj.global <- p.adjust(long_p$p, method = p.adj.method)

# Now you can pull out significant ASVs with the global adjustment:
signif_global <- long_p %>%
  filter(p.adj.global < alpha) %>%
  dplyr::select(Enriched_compartment, ASV, p, p.adj.compartment, p.adj.global)


treatment_compartments_df <- data.frame( 
  Enriched_compartment = c(
  "p.vals_Ld",
  "p.vals_Ds",
  "p.vals_Ls",
    "p.vals_1690",
    "p.vals_1030",
    "p.vals_1032",
    "p.vals_1033",
    "p.vals_1108",
    "p.vals_1122",
    "p.vals_1126",
    "p.vals_1127",
    "p.vals_1134",
   "p.vals_ref_output",
"p.vals_ref_phycosphere",
"p.vals_output_ref",
"p.vals_phycosphere_ref",
"p.vals_surface",
"p.vals_chlorophyta",
"p.vals_streptophyta"
  ), 
  Enriched_compartment_description = c(
    treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                           c("Input CAS, bulk soil", "No alga control, dark, deep"))],
    "enriched in No alga control, dark, deep in comparison with output samples",
    "enriched in No alga control, dark, deep in comparison with phycosphere samples",
    "enriched in output samples in comparison with No alga control, dark, deep",
    "enriched in phycosphere samples in comparison with No alga control, dark, deep",
    "enriched in surface samples in comparison with No alga control, dark, deep",
    "enriched in Chlorophyta in comparison with No alga control, dark, deep",
    "enriched in Streptophyta in comparison with No alga control, dark, deep"
  ))

significant_ASVs_df <- signif_global %>%
  left_join(treatment_compartments_df) %>%
  mutate(Comparison = "reference group: No alga control, dark, deep",
         method = "Wilcoxon",
         N_ASVs = length(asvs),
         Filtering = paste0("Minimum abundance threshold: ", min_abundance, "; ",
                            "Minimum prevalence threshold (samples): ", min_prevalence_count))


write.table(significant_ASVs_df, paste0(output_soil_16S.dir, "wilcoxon_ref_Dd_filtering005sample1_significant_ASVs_enrichment_new.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)


######################
# with No alga control, day/night, surface as reference
asv_table <- read.table(paste0(output_soil_16S.dir, "asv_table_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)
asv_table_norm <- read.table(paste0(output_soil_16S.dir, "asv_table_norm_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F)

bact_taxonomy <- read.table(paste0(base.dir, "/output/soil/16S/16S_taxonomy.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T)
mapping4phyloseq_16S <- read.table(file = paste0(output_soil_16S.dir, "mapping_filtered.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping4phyloseq_16S$SampleID <- as.character(mapping4phyloseq_16S$SampleID)

extended_sample_data <- mapping4phyloseq_16S %>%
  mutate(Treatment_color = Treatment) %>%
  mutate(Algae_group = case_when(
    is.na(Algae_group) & Treatment == "Input CAS" ~ "Input CAS",
    is.na(Algae_group) & Treatment %in% c("No alga control, dark", "No alga control, day/night") ~ "No alga control",
    TRUE ~ Algae_group
  ),
  Alga_presence = ifelse(Treatment %in% c("Input CAS", "No alga control, dark", "No alga control, day/night"), "No alga", "Alga"))

design_subset <- extended_sample_data %>%
filter(Treatment != "Input CAS")

identical(colnames(asv_table), colnames(asv_table_norm))

keep <- design_subset$SampleID
asv_table     <- asv_table[   , keep]
asv_table_norm<- asv_table_norm[, keep]

# Define threshold
treatments_of_interest <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                                 c("No alga control, day/night, surface"))]

# Count number of samples per Treatment_layer
treatment_counts <- table(design_subset$Treatment_layer)

# Total number of samples
samples_of_interest <- design_subset %>%
  filter(Treatment_layer %in% treatments_of_interest) %>%
  dplyr::select(SampleID)
total_samples <- ncol(asv_table_norm[colnames(asv_table_norm) %in% samples_of_interest$SampleID])

# Calculate min prevalence fraction
min_prevalence_fraction <- 1 / total_samples
min_prevalence_count <- 1  # for clarity

# Threshold for abundance
min_abundance <- 0.005

# Filter ASVs: present in at least min_group_size samples with RA ≥ min_abundance
above_thresh <- asv_table_norm >= min_abundance
prevalence_count <- rowSums(above_thresh)
asv_keep <- prevalence_count >= min_prevalence_count

# Apply filter
asv_table_subset <- asv_table[asv_keep, ]
asv_table_norm_subset<- asv_table_norm[asv_keep, ]

# 🔍 Print summary
cat("Filtering summary:\n")
cat(" - Total samples:", total_samples, "\n")
cat(" - Minimum prevalence threshold (samples):", min_prevalence_count, "\n")
cat(" - Minimum abundance threshold:", min_abundance, "\n")
cat(" - ASVs retained after filtering:", sum(asv_keep), "/", length(asv_keep), "\n\n")

# remove empty rows from the ASV table

idx <- rowSums(asv_table_norm_subset)!=0
asv_table_subset <- asv_table_subset[idx, ]
asv_table_norm_subset <- asv_table_norm_subset[idx, ]


# create data frame of RAs
# Melt the data frame
asv_table_subset_norm_temp <- asv_table_norm_subset
asv_table_subset_norm_temp$ASV <- rownames(asv_table_norm_subset)
df <- reshape2::melt(asv_table_subset_norm_temp, id.vars = "ASV", variable.name = "SampleID", value.name = "RA")

# Rename the columns
df <- cbind(df, design_subset[match(df$SampleID, design_subset$SampleID), -1])

# determine ASV enrichment status

asvs <- rownames(asv_table_norm_subset)


# get vectors of relative abundances for each subset of samples
# our reference: "No alga control, dark, deep"
# p.vals_ref_output what is enriched in "No alga control, dark, deep" in comparison to output compartments
# p.vals_ref_phycosphere what is enriched in "No alga control, dark, deep" in comparison to phycosphere compartments
# p.vals_output_ref what is enriched in  output compartments in comparison to the reference 
# p.vals_phycosphere_ref what is enriched in phycosphere compartments in comparison to the reference 
# p.vals_deep what is enriched in deep samples in comparison to the reference
# p.vals_chlorophyta what is enriched in Chlorophyta phycosphere samples in comparison to the reference
# p.vals_streptophyta what is enriched in Streptophyta phycosphere samples in comparison to  the reference

p.vals_ref_output <- p.vals_ref_phycosphere <- p.vals_output_ref <- p.vals_phycosphere_ref <- p.vals_deep <- p.vals_chlorophyta <- p.vals_streptophyta <- data.frame(ASV=asvs, p=NA, p.adj = NA)

design_subset$Treatment_layer <- factor(design_subset$Treatment_layer, levels = treatment_layer_legend_order)

output_compartments <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                              c("Input CAS, bulk soil",
                                                                 "No alga control, day/night, surface"))]

deep_compartments <- treatment_layer_legend_order[treatment_layer_legend_order %in% 
                                                               c("No alga control, dark, deep",
                                                                 "No alga control, day/night, deep")]

phycosphere_compartments <- treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                                                   c("Input CAS, bulk soil",
                                                                     "No alga control, dark, deep",
                                                                     "No alga control, day/night, deep",
                                                                     "No alga control, dark, surface",
                                                                     "No alga control, day/night, surface"))]

chlorophyta_compartments <- c("C. reinhardtii (CC-1690), surface", "L. mokradensis, surface", 
                              "Rhexinema sp., surface", "H. basiliensis, surface","Microthamnion sp., surface")

streptophyta_compartments <- c("Klebsormidium sp., surface", "S. muscicola, surface", 
                                "Cosmarium sp., surface", "Actinotaenium sp., surface")



# compute p values for each ASV safely
for (i in 1:length(asvs)) {
  asv <- asvs[i]
  df_asv <- df[df$ASV == asv, ]
  
  # reference: No alga control, day/night, surface"
  a <- df_asv$RA[df_asv$Treatment_layer == "No alga control, day/night, surface"]
  
  # -----------------------
  # output compartments
  # -----------------------
  b <- unlist(lapply(output_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(b) < 2 || length(a) < 2) {
    p.vals_ref_output$p[i] <- NA
    message("Skipping ASV ", asv, " (ref_output) - insufficient data.")
  } else {
    p.vals_ref_output$p[i] <- wilcox.test(a, b, alternative = "greater", exact = FALSE)$p.value
  }

  if (length(b) < 2 || length(a) < 2) {
    p.vals_output_ref$p[i] <- NA
    message("Skipping ASV ", asv, " (output_ref) - insufficient data.")
  } else {
    p.vals_output_ref$p[i] <- wilcox.test(b, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # phycosphere compartments
  # -----------------------
  c <- unlist(lapply(phycosphere_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(c) < 2 || length(a) < 2) {
    p.vals_ref_phycosphere$p[i] <- NA
    message("Skipping ASV ", asv, " (ref_phycosphere) - insufficient data.")
  } else {
    p.vals_ref_phycosphere$p[i] <- wilcox.test(a, c, alternative = "greater", exact = FALSE)$p.value
  }

  if (length(c) < 2 || length(a) < 2) {
    p.vals_phycosphere_ref$p[i] <- NA
    message("Skipping ASV ", asv, " (phycosphere_ref) - insufficient data.")
  } else {
    p.vals_phycosphere_ref$p[i] <- wilcox.test(c, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # deep compartments
  # -----------------------
  d <- unlist(lapply(deep_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(d) < 2 || length(a) < 2) {
    p.vals_deep("Skipping ASV ", asv, " (surface) - insufficient data.")
  } else {
        p.vals_deep$p[i] <- wilcox.test(d, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # chlorophyta compartments
  # -----------------------
  g <- unlist(lapply(chlorophyta_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(g) < 2 || length(a) < 2) {
    p.vals_chlorophyta$p[i] <- NA
    message("Skipping ASV ", asv, " (chlorophyta) - insufficient data.")
  } else {
    p.vals_chlorophyta$p[i] <- wilcox.test(g, a, alternative = "greater", exact = FALSE)$p.value
  }

  # -----------------------
  # streptophyta compartments
  # -----------------------
  h <- unlist(lapply(streptophyta_compartments, function(comp) df_asv$RA[df_asv$Treatment_layer == comp]))
  if (length(h) < 2 || length(a) < 2) {
    p.vals_streptophyta$p[i] <- NA
    message("Skipping ASV ", asv, " (streptophyta) - insufficient data.")
  } else {
    p.vals_streptophyta$p[i] <- wilcox.test(h, a, alternative = "greater", exact = FALSE)$p.value
  }

  # Optional: show progress
  message("Processed ASV ", i, "/", length(asvs), " (", asv, ")")
}

# Initialize a list to store p-values data frames for each output compartment
p.vals_list <- list(
  "p.vals_Dd" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_Ld" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_Ds" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1690" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1030" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1032" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1033" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1108" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1122" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1126" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1127" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1134" = data.frame(ASV=asvs, p=NA, p.adj=NA)
)

names4list <- c(
  "p.vals_Dd",
  "p.vals_Ld",
  "p.vals_Ds",
  "p.vals_1690",
  "p.vals_1030",
  "p.vals_1032",
  "p.vals_1033",
  "p.vals_1108",
  "p.vals_1122",
  "p.vals_1126",
  "p.vals_1127",
  "p.vals_1134"
)

print(paste0("Output compartments are: ", output_compartments))
print(paste0("names4list are: ", names4list))


# Loop over each ASV
for (i in 1:length(asvs)) {
  asv <- asvs[i]
  df_asv <- df[df$ASV == asv, ]
  
  # Reference: deep soil, dark controls
  a <- df_asv$RA[df_asv$Treatment_layer=="No alga control, day/night, surface"]
  
  # Loop over each output compartment
  for (j in seq_along(output_compartments)) {
    compartment <- output_compartments[j]
    name <- names4list[j]
    
    # Get vector of relative abundances for the current output compartment
    b <- df_asv$RA[df_asv$Treatment_layer == compartment]
    
    # Perform the test
    if (length(b) < 2 || length(a) < 2) {
      p_value <- NA  # Too few observations to test
      message("Skipping ASV ", asv, " in compartment ", compartment, " due to insufficient data.")
    } else {
      p_value <- wilcox.test(b, a, alternative="greater", exact=FALSE)$p.value
    }
    
    # Initialize the data frame if it doesn't exist
    if (is.null(p.vals_list[[name]])) {
      p.vals_list[[name]] <- data.frame(ASV=asvs, p=NA, p.adj=NA, stringsAsFactors=FALSE)
    }
    
    # Store the result in the corresponding data frame
    p.vals_list[[name]]$p[i] <- p_value
  }
}


# add the other enrichments
p.vals_list[["p.vals_ref_output"]] <- p.vals_ref_output
p.vals_list[["p.vals_ref_phycosphere"]] <- p.vals_ref_phycosphere
p.vals_list[["p.vals_output_ref"]] <- p.vals_output_ref
p.vals_list[["p.vals_phycosphere_ref"]] <- p.vals_phycosphere_ref
p.vals_list[["p.vals_deep"]] <- p.vals_deep
p.vals_list[["p.vals_chlorophyta"]] <- p.vals_chlorophyta
p.vals_list[["p.vals_streptophyta"]] <- p.vals_streptophyta


# add per compartment p.adj.compartment
for (name in names(p.vals_list)) {
  df <- p.vals_list[[name]]
  df$p.adj.compartment <- p.adjust(df$p, method = p.adj.method)
  p.vals_list[[name]] <- df
}


# Which ASVs are significantly enriched?
# Stack the results into one long data.frame, adding a column “Enriched_compartment”
long_p <- dplyr::bind_rows(
  lapply(names(p.vals_list), function(comp) {
    df <- p.vals_list[[comp]]
    df$Enriched_compartment <- comp
    df
  })
)

# Perform a single global p.adjust across all rows 
# multiple‐testing correction taking into account every ASV×compartment test
long_p$p.adj.global <- p.adjust(long_p$p, method = p.adj.method)

# Now you can pull out significant ASVs with the global adjustment:
signif_global <- long_p %>%
  filter(p.adj.global < alpha) %>%
  dplyr::select(Enriched_compartment, ASV, p, p.adj.compartment, p.adj.global)


treatment_compartments_df <- data.frame( 
  Enriched_compartment = c(
  "p.vals_Dd",
  "p.vals_Ld",
  "p.vals_Ds",
    "p.vals_1690",
    "p.vals_1030",
    "p.vals_1032",
    "p.vals_1033",
    "p.vals_1108",
    "p.vals_1122",
    "p.vals_1126",
    "p.vals_1127",
    "p.vals_1134",
   "p.vals_ref_output",
"p.vals_ref_phycosphere",
"p.vals_output_ref",
"p.vals_phycosphere_ref",
"p.vals_deep",
"p.vals_chlorophyta",
"p.vals_streptophyta"
  ), 
  Enriched_compartment_description = c(
    treatment_layer_legend_order[!(treatment_layer_legend_order %in% 
                                           c("Input CAS, bulk soil", "No alga control, day/night, surface"))],
    "enriched in No alga control, day/night, surface in comparison with output samples",
    "enriched in No alga control, day/night, surface in comparison with phycosphere samples",
    "enriched in output samples in comparison with No alga control, day/night, surface",
    "enriched in phycosphere samples in comparison with No alga control, day/night, surface",
    "enriched in deep samples in comparison with No alga control, day/night, surface",
    "enriched in Chlorophyta in comparison with No alga control, day/night, surface",
    "enriched in Streptophyta in comparison with No alga control, day/night, surface"
  ))

significant_ASVs_df <- signif_global %>%
  left_join(treatment_compartments_df) %>%
  mutate(Comparison = "reference group: No alga control, day/night, surface",
         method = "Wilcoxon",
         N_ASVs = length(asvs),
         Filtering = paste0("Minimum abundance threshold: ", min_abundance, "; ",
                            "Minimum prevalence threshold (samples): ", min_prevalence_count))


write.table(significant_ASVs_df, paste0(output_soil_16S.dir, "wilcoxon_ref_Ls_filtering005sample1_significant_ASVs_enrichment_new.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)