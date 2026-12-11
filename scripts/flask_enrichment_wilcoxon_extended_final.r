######################
# Enrichment
# 16S, Bacteria
# using Wilcoxon test multiple times
# flask data

# extended analysis with enrichment for each algal host separately and Streptophyta/Chlorophyta
######################

######################
# Load necessary data (preprocessed before)
asv_table <- read.table(paste0(output_flask_16S.dir, "asv_table.tsv"), sep = "\t", quote = "", header = T, check.names = F)
asv_table_norm <- read.table(paste0(output_flask_16S.dir, "asv_table_norm.tsv"), sep = "\t", quote = "", header = T, check.names = F)

bact_taxonomy <- read.table(paste0(output_flask_16S.dir, "16S_taxonomy.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T)
mapping4phyloseq_16S <- read.table(file = paste0(output_flask_16S.dir, "mapping_flask.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") 
mapping4phyloseq_16S$SampleID <- as.character(mapping4phyloseq_16S$SampleID)

extended_sample_data <- mapping4phyloseq_16S %>%
  dplyr::select(c("SampleID", "Treatment", "Timepoint","Tax_Time", "Algae_group")) %>%
  unique() %>%
  mutate(Treatment_color = Treatment) %>%
  mutate(Algae_group = case_when(
    is.na(Algae_group) & Treatment == "No alga control" ~ "No alga control",
    TRUE ~ Algae_group
  ),
  Alga_presence = ifelse(Treatment == "No alga control", "No alga", "Alga")) %>%
  filter(Tax_Time != "Input CAS-derived bacteria, day 0")

design_subset <- extended_sample_data 

identical(colnames(asv_table), colnames(asv_table_norm))

keep <- design_subset$SampleID
asv_table     <- asv_table[   , keep]
asv_table_norm<- asv_table_norm[, keep]

# parameters

alpha <- 0.05               # significance threshold
p.adj.method <- "BH"      # FDR p-value adjustment method


######################
# filtering like in the paper (for better comparison)
# Keep ASVs with 0.005 % RA in at least one sample
# ref: dark deep
######################

# Define threshold
treatments_of_interest <- legend_order_flask[!(legend_order_flask %in% 
                                                       c("Input CAS-derived bacteria", "No alga control"))]
# Count number of samples per Treatment
treatment_counts <- table(design_subset$Treatment)

# Total number of samples
samples_of_interest <- design_subset %>%
  filter(Treatment %in% treatments_of_interest) %>%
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
# our reference: no alga control samples
p.vals_control <- p.vals_phycosphere <- p.vals_streptophyta <- p.vals_chlorophyta<- data.frame(ASV=asvs, p=NA, p.adj = NA)

design_subset$Treatment <- factor(design_subset$Treatment, levels = legend_order_flask[legend_order_flask %in% design_subset$Treatment ])

output_compartments <- legend_order_flask[!(legend_order_flask %in% 
                                                    c("No alga control", "Input CAS-derived bacteria"))]

chlorophyta_compartments <- c("C. reinhardtii (CC-1690)", "L. mokradensis", 
                              "Rhexinema sp.", "H. basiliensis","Microthamnion sp.")

streptophyta_compartments <- c("Klebsormidium sp.", "S. muscicola", 
                                "Cosmarium sp.", "Actinotaenium sp.")

# compute p values for each ASV
for (i in 1:length(asvs)) {
  
  asv <- asvs[i]
  df_asv <- df[df$ASV==asv, ]
  
  # our reference: Treatment
  a <- df_asv$RA[df_asv$Treatment=="No alga control"]
  
  # enrichment in no alga control in comparison to alga Treatments
  b <- unlist(lapply(output_compartments, function(comp) df_asv$RA[df_asv$Treatment == comp]))
  p.vals_control$p[i] <- wilcox.test(a, b, alternative="greater", exact = FALSE)$p.value
  
  # enrichment in phycospheres in comparison to no alga controls
  p.vals_phycosphere$p[i] <- wilcox.test(b,a, alternative="greater", exact = FALSE)$p.value
  
  
  # enrichment for Streptophyta and Chlorophyta
  s <- unlist(lapply(streptophyta_compartments, function(comp) df_asv$RA[df_asv$Treatment == comp]))
  p.vals_streptophyta$p[i] <- wilcox.test(s,a, alternative="greater", exact = FALSE)$p.value
  
  c <- unlist(lapply(chlorophyta_compartments, function(comp) df_asv$RA[df_asv$Treatment == comp]))
  p.vals_chlorophyta$p[i] <- wilcox.test(c,a, alternative="greater", exact = FALSE)$p.value
  
}

# Initialize a list to store p-values data frames for each output compartment
p.vals_list <- list(
  "p.vals_1690" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1030" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1032" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1033" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1108" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1122" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1126" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1034" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1127" = data.frame(ASV=asvs, p=NA, p.adj=NA),
  "p.vals_1134" = data.frame(ASV=asvs, p=NA, p.adj=NA)
)

names4list <- c(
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
# Loop over each ASV
for (i in 1:length(asvs)) {
  asv <- asvs[i]
  df_asv <- df[df$ASV == asv, ]
  
  # Reference: deep soil, dark controls
  a <- df_asv$RA[df_asv$Treatment == "No alga control"]
  
  # Loop over each output compartment
  for (j in seq_along(output_compartments)) {
    compartment <- output_compartments[j]
    name <- names4list[j]
    
    # Get vector of relative abundances for the current output compartment
    b <- df_asv$RA[df_asv$Treatment == compartment]
    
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


# add the no alga control enrichment
p.vals_list[["p.vals_control"]] <- p.vals_control
p.vals_list[["p.vals_phycosphere"]] <- p.vals_phycosphere
p.vals_list[["p.vals_streptophyta"]] <- p.vals_streptophyta
p.vals_list[["p.vals_chlorophyta"]] <- p.vals_chlorophyta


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
    "p.vals_1690",
    "p.vals_1030",
    "p.vals_1032",
    "p.vals_1033",
    "p.vals_1108",
    "p.vals_1122",
    "p.vals_1126",
    "p.vals_1127",
    "p.vals_1134",
    "p.vals_control",
    "p.vals_phycosphere",
    "p.vals_streptophyta",
    "p.vals_chlorophyta"
  ), 
  Enriched_compartment_description = c(
    legend_order_flask[!(legend_order_flask %in% 
                                 c("Input CAS-derived bacteria",
                                   "No alga control"))],
    "enriched in no alga control in comparison with phycosphere samples",
    "enriched in phycosphere samples in comparison with no alga control",
    "enriched for Streptophyta hosts",
    "enriched for Chlorophyta hosts"
  ))

significant_ASVs_df <- signif_global %>%
  left_join(treatment_compartments_df) %>%
  mutate(Comparison = "reference group: no alga control",
         method = "Wilcoxon",
         N_ASVs = length(asvs),
         Filtering = paste0("Minimum abundance threshold: ", min_abundance, "; ",
                            "Minimum prevalence threshold (samples): ", min_prevalence_count))


write.table(significant_ASVs_df, paste0(output_flask_16S.dir, "wilcoxon_ref_noalgacontrol_filtering005sample1_significant_ASVs_enrichment_extended.tsv"), sep = "\t", quote = F,
            row.names = F, col.names = T)

