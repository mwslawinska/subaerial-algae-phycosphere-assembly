###
### Plotting parameters
###
# sizes
# point sizes for the plots
day14_size <- 1
day21_size <- 1.5
day35_size <- 2

stroke_size <- 0.25

figlabel_size <- 8
point_size <- 1.5
boxplot_linewidth <- 0.75
barplot_linewidth <- 0.5
tree_point_size <- 1.5

pcoa_width <- 127.5
pcoa_height <- 85
pcoa_size <- 0.75
pcoa_size <- 1.5

# for final figures
full_page_width <- 183
half_page_width <- 89
twothirds_page_width <- 120

ggplot_size <- function(pt_size) {
  pt_size / 2.845
}

# So, to match theme size = 7 pt:
matching_size7 <- ggplot_size(7)  # ~2.46

#source(paste0(scripts.dir, "libraries.R"))

set.seed(360)

main_theme_paper <- theme(
  panel.background = element_blank(),
  panel.border = element_blank(),
  axis.line = element_line(color = "black", linewidth = 0.4),
  axis.ticks = element_line(color = "black", linewidth = 0.4),
  axis.ticks.length = unit(1.5, "mm"),
  legend.background = element_blank(),
  legend.key = element_blank(),
  legend.text = element_text(size = 7),
  axis.text = element_text(size = 7, color = "black"),
  axis.title = element_text(size = 7, color = "black"),
  text = element_text(size = 7, color = "black"),
  legend.title = element_text(size = 7, color = "black"),
  legend.position = "right",
  legend.box = "vertical",
  legend.key.height = unit(7, "pt"),
  legend.key.width = unit(10, "pt"),
  legend.spacing.y = unit(1, "pt"),
  legend.spacing.x = unit(1, "pt"),
  legend.key.spacing = unit(1, "pt"),
  strip.background = element_rect(fill = NA, linewidth = 0.4, color = "black"),
  strip.text = element_text(size = 7),
  panel.spacing = unit(3.5, "pt"),
  plot.margin = margin(0.1, 0.1, 0.1, 0.1, unit = "cm")
)

main_theme_paper_beta <- main_theme_paper +
  theme(panel.grid.major.x = element_blank())



# Function to get scientific labels for the axes
# https://stackoverflow.com/questions/10762287/how-can-i-format-axis-labels-with-exponents-with-ggplot2-and-scales
scientific <- function(x){
  ifelse(x==0, "0", parse(text=gsub("[+]", "", gsub("e", " %*% 10^", scientific_format()(x)))))
}


################
# Color palettes for algae
# to see: seecol()

# for algae
algae_colors <- read.csv(paste0(metadata.dir, "2024_soil_Eifelalgae_algae_metadata.csv"), header = T, check.names = F)
  

pal_treatments <- newpal(unique(algae_colors$Color), unique(algae_colors$Treatment))
# set order of colors for the legend
legend_order <- names(pal_treatments)
filtered_legend_order <- legend_order[(!legend_order %in% c("Input CAS",
                                                            "No alga control, dark",
                                                            "No alga control, day/night"))]
filtered_legend_order <- filtered_legend_order[filtered_legend_order != "C. reinhardtii (CC-1690)"]
legend_order_CAS <- c("Input CAS",
                      "No alga control, dark",
                      "No alga control, day/night")
legend_order <- c(legend_order_CAS, "C. reinhardtii (CC-1690)", filtered_legend_order)

pal_treatments <- pal_treatments[legend_order] 
# pal_tax_assiggnment <- pal_treatments

# palette for flask experiments
ctrl_flask <- "#7f7f7f"
input_col <- pal_treatments["Input CAS"]

flask_pal_treatments <- pal_treatments[!(names(pal_treatments) %in% c("Input CAS","No alga control, dark",
                                                            "No alga control, day/night"))]
flask_pal_treatments <- c(newpal(c(input_col,ctrl_flask), 
                        c("Input CAS-derived bacteria","No alga control")), flask_pal_treatments)                                                           

legend_order_flask <- names(flask_pal_treatments)

# Italicize legend labels accordingly
legend_labels_clean_flask <- sapply(legend_order_flask, function(label) {
  
  # 1. Special case: "C. reinhardtii (CC-1690)" → C. reinhardtii in italics + (CC-1690)
  if (grepl("^C\\. reinhardtii \\(CC-1690\\)$", label)) {
    return(bquote(italic("C. reinhardtii") ~ "(CC-1690)"))
  }
  
   # 2. "Genus sp." or "Genus cf." with strain
  if (grepl("^[A-Z][a-z]+ (sp\\.|cf\\.)$", label)) {
    parts <- strsplit(label, " ")[[1]]
    genus <- parts[1]
    type <- parts[2]
    return(bquote(italic(.(genus)) ~ .(type)))
  }
  
  # 4. Abbreviated genus (e.g. "S. muscicola")
  if (grepl("^[A-Z]\\.[ ]?[a-z]+$", label)) {
    return(bquote(italic(.(label))))
  }
  
  # 5. Control/other: leave unstyled
  return(label)
}, USE.NAMES = TRUE)

# for facetting
legend_labels_clean_flask_str <- sapply(legend_order_flask, function(label) {
  
  # Special: C. reinhardtii (CC-1690)
  if (grepl("^C\\. reinhardtii \\(CC-1690\\)$", label)) {
    return('italic(C.~reinhardtii)~"(CC-1690)"')
  }

  # Genus sp./cf. with parentheses (e.g., "Genus sp. (STRAIN)")
  if (grepl("^[A-Z][a-z]+ (sp\\.|cf\\.) \\(.*\\)$", label)) {
    parts <- strsplit(label, " ")[[1]]
    genus <- parts[1]
    type  <- parts[2]            # "sp." or "cf."
    strain <- sub(".*\\((.*)\\)", "\\1", label)
    return(paste0('italic(', genus, ')~"', type, '"~"(', strain, ')"'))
  }

  # Genus sp./cf. without parentheses (e.g., "Mesotaenium sp.")
  if (grepl("^[A-Z][a-z]+ (sp\\.|cf\\.)$", label)) {
    parts <- strsplit(label, " ")[[1]]
    genus <- parts[1]
    type  <- parts[2]
    return(paste0('italic(', genus, ')~"', type, '"'))
  }

  # Abbreviated genus + species, e.g. "S. muscicola" or "L. mokradensis"
  if (grepl("^[A-Z]\\.[ ]?[a-z]+$", label)) {
    parts <- strsplit(label, "[ ]+")[[1]]   # e.g. c("L.", "mokradensis")
    genus_abbrev <- parts[1]
    species <- parts[2]
    # remove trailing dot from abbrev for the symbol, but keep visual dot by using . after the symbol in plotmath
    genus_sym <- sub("\\.$", "", genus_abbrev)   # "L"
    return(paste0("italic(", genus_sym, ".~", species, ")"))
  }

  # Full binomial with strain in parentheses: "Genus species (STRAIN)"
  if (grepl("^[A-Z][a-z]+ [a-z]+ \\(.*\\)$", label)) {
    genus_species <- sub(" \\(.*", "", label)            # "Genus species"
    strain <- sub(".*\\((.*)\\)", "\\1", label)          # "STRAIN"
    # split genus + species
    gs_parts <- strsplit(genus_species, " ")[[1]]
    genus <- gs_parts[1]
    species <- gs_parts[2]
    return(paste0("italic(", genus, "~", species, ")~\"(", strain, ")\""))
  }

  # Anything else (multi-word controls etc.) → keep quoted as plain text
  return(paste0('"', label, '"'))
}, USE.NAMES = TRUE)

# 2) Parse into expressions (safe)
legend_labels_facet_labels_flask <- setNames(
  lapply(legend_labels_clean_flask_str, function(x) parse(text = x)[[1]]),
  names(legend_labels_clean_flask_str)
)

# # Fix color vector names
# pal_tax_assiggnment_clean <- pal_tax_assiggnment
# names(pal_tax_assiggnment_clean) <- legend_order_clean

legend_labels_clean <- sapply(legend_order, function(label) {
  # 1. Special case: "C. reinhardtii (CC-1690)" → C. reinhardtii in italics + (CC-1690)
  if (grepl("^C\\. reinhardtii \\(CC-1690\\)$", label)) {
    return(bquote(italic("C. reinhardtii") ~ "(CC-1690)"))
  }
  
  # 2. "Genus sp." or "Genus cf." with strain
  if (grepl("^[A-Z][a-z]+ (sp\\.|cf\\.)$", label)) {
    parts <- strsplit(label, " ")[[1]]
    genus <- parts[1]
    type <- parts[2]
    return(bquote(italic(.(genus)) ~ .(type)))
  }
  
  
  # 4. Abbreviated genus (e.g. "S. muscicola")
  if (grepl("^[A-Z]\\.[ ]?[a-z]+$", label)) {
    return(bquote(italic(.(label))))
  }
  
  # 5. Control/other: leave unstyled
  return(label)
}, USE.NAMES = TRUE)

legend_labels_clean_str <- sapply(legend_order, function(label) {

  # Special: C. reinhardtii (CC-1690)
  if (grepl("^C\\. reinhardtii \\(CC-1690\\)$", label)) {
    return('italic(C.~reinhardtii)~"(CC-1690)"')
  }

  # Genus sp./cf. with parentheses (e.g., "Genus sp. (STRAIN)")
  if (grepl("^[A-Z][a-z]+ (sp\\.|cf\\.) \\(.*\\)$", label)) {
    parts <- strsplit(label, " ")[[1]]
    genus <- parts[1]
    type  <- parts[2]            # "sp." or "cf."
    strain <- sub(".*\\((.*)\\)", "\\1", label)
    return(paste0('italic(', genus, ')~"', type, '"~"(', strain, ')"'))
  }

  # Genus sp./cf. without parentheses (e.g., "Mesotaenium sp.")
  if (grepl("^[A-Z][a-z]+ (sp\\.|cf\\.)$", label)) {
    parts <- strsplit(label, " ")[[1]]
    genus <- parts[1]
    type  <- parts[2]
    return(paste0('italic(', genus, ')~"', type, '"'))
  }

  # Abbreviated genus + species, e.g. "S. muscicola" or "L. mokradensis"
  if (grepl("^[A-Z]\\.[ ]?[a-z]+$", label)) {
    parts <- strsplit(label, "[ ]+")[[1]]   # e.g. c("L.", "mokradensis")
    genus_abbrev <- parts[1]
    species <- parts[2]
    # remove trailing dot from abbrev for the symbol, but keep visual dot by using . after the symbol in plotmath
    genus_sym <- sub("\\.$", "", genus_abbrev)   # "L"
    return(paste0("italic(", genus_sym, ".~", species, ")"))
  }

  # Full binomial with strain in parentheses: "Genus species (STRAIN)"
  if (grepl("^[A-Z][a-z]+ [a-z]+ \\(.*\\)$", label)) {
    genus_species <- sub(" \\(.*", "", label)            # "Genus species"
    strain <- sub(".*\\((.*)\\)", "\\1", label)          # "STRAIN"
    # split genus + species
    gs_parts <- strsplit(genus_species, " ")[[1]]
    genus <- gs_parts[1]
    species <- gs_parts[2]
    return(paste0("italic(", genus, "~", species, ")~\"(", strain, ")\""))
  }

  # Anything else (multi-word controls etc.) → keep quoted as plain text
  return(paste0('"', label, '"'))
}, USE.NAMES = TRUE)


# 2) Parse into expressions (safe)
legend_labels_facet_labels <- setNames(
  lapply(legend_labels_clean_str, function(x) parse(text = x)[[1]]),
  names(legend_labels_clean_str)
)


# order for Treatment_layer
filtered_legend_order <- legend_order[(!legend_order %in% c("Input CAS",
                                                            "No alga control, dark",
                                                            "No alga control, day/night"))]

filtered_legend_order <- paste0(filtered_legend_order, ", surface")

treatment_layer_order_ext <- c("Input CAS, bulk soil",
                      "No alga control, dark, deep",
                      "No alga control, day/night, deep",
                      "No alga control, dark, surface",
                      "No alga control, day/night, surface")
treatment_layer_legend_order <- c(treatment_layer_order_ext, filtered_legend_order)

treatment_layer_labels_clean <- sapply(treatment_layer_legend_order, function(label) {
  # Split potential trailing layer info (e.g., ", surface" or ", deep")
  parts <- strsplit(label, ", ")[[1]]
  main <- parts[1]
  layer <- ifelse(length(parts) > 1, paste0(", ", parts[2]), "")

  # 1. Special case: C. reinhardtii (CC-1690)
  if (grepl("^C\\. reinhardtii \\(CC-1690\\)$", main)) {
    return(bquote(italic("C. reinhardtii") ~ "(CC-1690)" * .(layer)))
  }

  # 1b. Genus sp. / cf. without strain (e.g., "Mesotaenium sp.")
  if (grepl("^[A-Z][a-z]+ (sp\\.|cf\\.)", main)) {
    genus <- strsplit(main, " ")[[1]][1]
    type <- strsplit(main, " ")[[1]][2]
    type_layer <- paste0(" ", type, layer)
    return(bquote(italic(.(genus)) * .(type_layer)))
  }


  # 4. Abbreviated genus (e.g., "S. muscicola")
  if (grepl("^[A-Z]\\.[ ]?[a-z]+$", main)) {
    return(bquote(italic(.(main)) * .(layer)))
  }

  # 5. Control/other: leave unstyled
  return(label)
}, USE.NAMES = TRUE)


treatment_layer_labels_expr <- sapply(treatment_layer_legend_order, function(label) {
  # Split potential trailing layer info (e.g., ", surface" or ", deep")
  parts <- strsplit(label, ", ")[[1]]
  main <- parts[1]
  layer <- ifelse(length(parts) > 1, paste0(", ", parts[2]), "")

  # 1. Special case: C. reinhardtii (CC-1690)
  if (grepl("^C\\. reinhardtii \\(CC-1690\\)$", main)) {
    return(paste0("italic(C.~reinhardtii)~'(CC-1690)'~'", layer, "'"))
  }

  # 2. Genus sp./cf. without strain (e.g., "Mesotaenium sp.")
  if (grepl("^[A-Z][a-z]+ (sp\\.|cf\\.)$", main)) {
    parts2 <- strsplit(main, " ")[[1]]
    genus <- parts2[1]
    type <- parts2[2]
    return(paste0("italic(", genus, ")~'", type, layer, "'"))
  }


  # 4. Abbreviated genus (e.g., "S. muscicola")
  if (grepl("^[A-Z]\\.[ ]?[a-z]+$", main)) {
    return(paste0("italic('", main, "')~'", layer, "'"))
  }

  # 5. Unstyled controls
  return(paste0("'", label, "'"))
}, USE.NAMES = TRUE)

treatment_layer_noalgalayer_labels_expr <- sapply(treatment_layer_legend_order, function(label) {
  # Split potential trailing layer info (e.g., ", surface" or ", deep")
  parts <- strsplit(label, ", ")[[1]]
  main <- parts[1]
  layer <- ifelse(length(parts) > 1, paste0(", ", parts[2]), "")

  # 1. Special case: C. reinhardtii (CC-1690)
  if (grepl("^C\\. reinhardtii \\(CC-1690\\)$", main)) {
    return(paste0("italic(C.~reinhardtii)~'(CC-1690)'"))
  }

  # 2. Genus sp./cf. without strain (e.g., "Mesotaenium sp.")
  if (grepl("^[A-Z][a-z]+ (sp\\.|cf\\.)$", main)) {
    parts2 <- strsplit(main, " ")[[1]]
    genus <- parts2[1]
    type <- parts2[2]
    return(paste0("italic(", genus, ")~'", type, "'"))
  }


  # 4. Abbreviated genus (e.g., "S. muscicola")
  if (grepl("^[A-Z]\\.[ ]?[a-z]+$", main)) {
    return(paste0("italic('", main, "')", "'"))
  }

  # 5. Unstyled controls
  return(paste0("'", label, "'"))
}, USE.NAMES = TRUE)






















# for old data from chlamy_paper
pal_chlamy_paper <- newpal(col = c("#8F4C00","#16a11d" ), 
                           names = c( "no alga control","Chlamydomonas reinhardtii (CC-1690)"))

treatment_coverage_compartment_palette <- newpal(
  col = c("#000000","#16a11d", 
          (brewer.pal(11,"BrBG"))[1],
            (brewer.pal(11,"RdYlBu"))[2],
            (brewer.pal(11,"RdBu"))[11],
            (brewer.pal(11,"PuOr"))[9]
          ), 
  names = c("input CAS, bulk soil", "Chlamydomonas reinhardtii (CC-1690), phycosphere", 
            "no alga control, covered, soil", "no alga control, covered, soil surface" , 
            "no alga control, uncovered, soil", "no alga control, uncovered, soil surface"))



################
# Eifel natural samples specific

################
# Color palettes for sites

wes_palette_comb1_cols <- c(wes_palette("AsteroidCity3")[c(1,3)],
                            wes_palette("Chevalier1")[2],
                            wes_palette("AsteroidCity1")[1],
                            wes_palette("AsteroidCity1")[3],
                            wes_palette("IsleofDogs1")[1],
                            wes_palette("AsteroidCity3")[4],
                            wes_palette("Moonrise3")[1],
                            wes_palette("AsteroidCity1")[4],
                            wes_palette("IsleofDogs1")[2],
                            wes_palette("IsleofDogs2")[c(2,3,4)])

# Site order
mapping <- read.table(paste0(metadata.dir, "2024_Eifel_natural_metadata.tsv"), header = T, sep = "\t", 
                      check.names = F, quote = "", comment.char = "") 

site_order <- c("rock moss, site 1", "moss growing closer to plant roots on top of the rock",
                "rock moss, site 2", "rock moss, lichen-like zone",
                "green \"moss\" inside a rock opening (dark spot)", "soil at foot level (same location as rock opening)",   
                "river rock algae", "river water","light green moss, rock behind the bridge","rock surface (brown)",
                "enrichment culture 1", "enrichment culture 2", "enrichment culture 3") 

wes_palette_comb1 <- newpal(wes_palette_comb1_cols, site_order)
wes_palette_comb1_CAS <- wes_palette_comb1[site_order %in% c("rock moss, site 1", "moss growing closer to plant roots on top of the rock",
                                                             "rock moss, site 2", "rock moss, lichen-like zone",
                                                             "green \"moss\" inside a rock opening (dark spot)", "soil at foot level (same location as rock opening)")]  
single_letters_site_order_CAS <- c("A", "B", "C", "D", "E", "F", "CAS")
wes_palette_comb1_CAS <- c(wes_palette_comb1_CAS, newpal("#000000", "CAS"))
names(wes_palette_comb1_CAS) <- single_letters_site_order_CAS

general_site_order <- c("the Eifel rock", "river rock", "river", "rock behind the bridge", "other rock")



# algae_metadata <- read.table(paste0(metadata.dir, "ASC_algae_metadata.csv"), header = T, sep = ",", 
#                              check.names = F, quote = '', comment.char = "") 

# algae_factor_levels <- unique(algae_metadata$Algae_ID)

# ASC_timepoints <- read.table(paste0(output_ASC_16S.dir, "mapping.tsv"), header = T, sep = "\t", 
#                              check.names = F, quote = '', comment.char = "")

# ASC_timepoints_days <- unique(ASC_timepoints$Timepoint)
# ASC_timepoints_days_sorted <- ASC_timepoints_days[order(as.numeric(sub("day ", "", ASC_timepoints_days)))]




# # flask experiment palette
# # Clean and shorten legend labels (e.g. "Chlamydomonas sp. (MEL 1030 B)" → "C.")
# flask_legend_order_clean <- c("input CAS-derived bacteria", "no alga control",legend_order_clean[!(legend_order_clean %in% c("input CAS","no alga control, dark","no alga control, day/night"))])

# # Fix color vector names
# flask_pal_tax_assiggnment_clean <- pal_tax_assiggnment[setdiff(legend_order, legend_order_CAS)]
# flask_pal_tax_assiggnment_clean <- c(
#   "input CAS-derived bacteria" = "#000000",
#   "no alga control" = "gray50",
#   flask_pal_tax_assiggnment_clean
# )
# names(flask_pal_tax_assiggnment_clean) <- flask_legend_order_clean

# flask_legend_labels_clean <- sapply(flask_legend_order_clean, function(label) {
#   # Keep CC-1690 label, with italics on the name only
#   if (grepl("CC-1690", label)) {
#     genus_species <- sub(" \\(.*", "", label)
#     return(bquote(italic(.(genus_species))~"(CC-1690)"))
#   }
  
#   # Match "Genus sp." or "Genus cf." pattern
#   if (grepl("^[A-Z][a-z]+ (sp\\.|cf\\.)$", label)) {
#     parts <- strsplit(label, " ")[[1]]
#     return(bquote(italic(.(parts[1]))~.(parts[2])))
#   }
  
#   # Match "Genus species" or "A. species"
#   if (grepl("^[A-Z]\\.? ?[a-z]+$", label) || grepl("^[A-Z]\\.[ ]?[a-z]+$", label)) {
#     return(bquote(italic(.(label))))
#   }
  
#   # Leave control or non-taxonomic names unstyled
#   return(label)
# })


# palette for Algae_group
algae_group_names <- c("no alga control", "Chlorophyceae", "Trebouxiophyceae", "Klebsormidiophyceae", "Zygnematophyceae")
group_colors <- c("#8B4513", "#66A61E",  "#6A51A3", "#2171B5",  "#D95F02")
pal_algae_group <- newpal(col = group_colors, names = algae_group_names)



# add ref sample to the palette
pal_tax_assiggnment_clean_ref <- pal_treatments
pal_tax_assiggnment_clean_ref <- c(pal_tax_assiggnment_clean_ref, "#1f78b4")
names(pal_tax_assiggnment_clean_ref) <- c(names(pal_treatments),"reference")


# add ref sample to the palette
pal_treatments_ref <- pal_treatments
pal_treatments_ref <- c(pal_treatments_ref, "#1f78b4")
names(pal_treatments_ref) <- c(names(pal_treatments),"reference")

legend_order_ref <- names(pal_treatments_ref)
legend_labels_clean_ref <- c(legend_labels_clean, "reference")
names(legend_labels_clean_ref) <- c(names(legend_labels_clean), "reference")

bact_tax_family_pal_allu_df <- read.table(file = paste0(metadata.dir, "bact_tax_family_pal_allu_df_new.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")
fungi_tax_family_pal_allu_df <- read.table(file = paste0(metadata.dir, "fungi_tax_family_pal_allu_df_new.tsv"), 
sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?")

bact_tax_family_pal_allu <- newpal(col = bact_tax_family_pal_allu_df$Color, names = bact_tax_family_pal_allu_df$Family)
fungi_tax_family_pal_allu <- newpal(col = fungi_tax_family_pal_allu_df$Color, names = fungi_tax_family_pal_allu_df$Family)

bact_tax_family_pal <- bact_tax_family_pal_allu[!(names(bact_tax_family_pal_allu) %in% c("unknown", "unique low abundant", "shared low abundant"))]
bact_tax_family_pal <- c(bact_tax_family_pal, newpal(col  = c("#E5E5E5", "#000000"),
names = c("low abundant","unknown")))

fungi_tax_family_pal <- fungi_tax_family_pal_allu[!(names(fungi_tax_family_pal_allu) %in% c("unknown", "unique low abundant", "shared low abundant"))]
fungi_tax_family_pal <- c(fungi_tax_family_pal, newpal(col  = c("#E5E5E5", "#000000"),
names = c("low abundant","unknown")))