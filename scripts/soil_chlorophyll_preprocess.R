######################
# Data preprocessing for chlorophyll amount determination

# Chlorophyll amount in soil, based on Caesar et al. 2018
# formula based on soil dry weight:
# Chl a+b[ug] = [(A665-A700)]*8.02+(A648-A700)*20.2]*DF*S
# DF - dilution factor
# S - amount of solvent (mL)
# Chl a+b [ug*g-1] = Chl a+b[ug]/DW
# DW - soil dry weight [g]

#
# source("paths.R")

######################

######################
# Load necessary data (preprocessed before)
chlorophyll_metadata <- read.table(paste0(metadata.dir, "chlorophyll_soil_extraction_final_metadata.tsv"), sep = "\t", quote = "", 
                                   header = T, check.names = F)
mapping_chlorophyll <- read.table(paste0(output_soil_16S.dir, "mapping.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T,comment.char = "?",) %>%
  dplyr::select(c("PotID", "Timepoint", "Light", "Algae_group", "Algae_ID",
                  "Algae_number", "Taxonomic_assignment", "Treatment")) %>%
  unique()



######################
##############################
# preprocess

# metadata - plate layouts
plates <- read.csv(paste0(metadata.dir, "chlorophyll_extracts_plates.csv"), check.names = F,
                   header = F)

meta_list <- list()

names_rows <- seq(11, (nrow(plates)+1)-10, 10)


for(i in c(1, names_rows)){
  plate_name <- plates[i,1]
  
  plate <- plates[(i+1):(i+9),]
  
  rownames(plate) <- plate[,1]
  plate <- plate[,-1]
  colnames(plate) <- NULL
  colnames(plate) <- plate[1,]
  plate <- plate[-1,]
  
  
  plate.list <- data.frame("PositionRow" = NA,
                           "PositionCol" = NA, "SampleID" = NA)
  
  for(j in (1:ncol(plate))){
    a <- plate[,j]
    b <- rep(j, nrow(plate))
    c <- data.frame("PositionRow" = row.names(plate),
                    "PositionCol" = b,
                    "SampleID" = a)
    plate.list <- rbind(plate.list,c)
  }
  
  plate.list$Position <- paste0(plate.list$PositionRow, plate.list$PositionCol)
  
  plate.list <- plate.list %>%
    dplyr::select(Position, SampleID) %>%
    filter(!(is.na(SampleID))) %>%
    filter(SampleID != "") 
  
  # Add PlateID column to plate.list
  plate.list$PlateID <- plate_name
  
  # Add the data frame to the list
  meta_list[[plate_name]] <- plate.list
}

# Bind the data frames together into a single large data frame
meta_combined <- bind_rows(meta_list)

# Modify meta_combined to remove NAs and get replicates column

meta_combined <- meta_combined %>%
  filter(!(is.na(SampleID))) %>%
  filter(!(is.null(SampleID))) %>%
  mutate(PotID = gsub("_[1-6]$", "", SampleID))

#
# Tecan data
#
# Set the path to the directory containing the files
path <- paste0(datachl.dir, "20241016_chlorophyll/")

# Get a list of all the files in the directory
files <- list.files(path)

# Initialize an empty list to store the data frames
df_list <- list()

# Loop through the files
for (file in files) {
  # Read the file
  df <- read.csv(paste0(path, file), check.names = F)
  
  ##########
  rownames(df) <- df[,1]
  df <- df[,-1]
  
  df.list <- data.frame("PositionRow" = NA,
                        "PositionCol" = NA, "Value" = NA)
  
  for(i in (1:ncol(df))){
    a <- df[,i]
    b <- rep(i, nrow(df))
    c <- data.frame("PositionRow" = row.names(df),
                    "PositionCol" = b,
                    "Value" = a)
    df.list <- rbind(df.list,c)
  }
  
  df.list$Position <- paste0(df.list$PositionRow, df.list$PositionCol)
  
  df.list <- df.list %>%
    dplyr::select(Position, Value) %>%
    filter(!(is.na(Value)))
  
  df <- df.list
  
  # Extract the information from the file name
  
  date <- strsplit(file, "_")[[1]][1]
  plate_name <- strsplit(file, "-")[[1]][2]
  wavelength <- strsplit(file, "-")[[1]][3]
  wavelength <- strsplit(wavelength, "\\.")[[1]][1]
  measurement_filename <- strsplit(file, "-")[[1]][1]
  
  
  # Add new columns to the data frame with the extracted information
  df$Wavelength <- wavelength
  df$Measurement_date <- date
  df$PlateID <- plate_name
  df$Measurement_filename <- measurement_filename
  # 
  # df <- df %>%
  #   left_join(meta_combined) 
  
  df$Value <- as.numeric(df$Value)
  # Add the data frame to the list
  df_list[[file]] <- df
  
  rm(df)
  rm(date)
  rm(plate_name)
  rm(wavelength)
  rm(measurement_filename)
}

# Bind the data frames together into a single large data frame
df_combined <- bind_rows(df_list)

# Bind the data frame to the layout data frames
growth_df <- df_combined

growth_df <- growth_df %>%
  left_join(meta_combined) %>%
  left_join(mapping_chlorophyll, relationship = "many-to-many") %>%
  filter(!is.na(SampleID) & SampleID != "empty")

growth_df$Value <- as.numeric(growth_df$Value)

# Pivot the growth df to wide format
growth_wide <- growth_df %>%
  group_by(SampleID, Measurement_date, Wavelength, PlateID, Measurement_filename, Position, Treatment) %>%
  pivot_wider(., names_from = Wavelength, values_from = Value) 

##############################
# Add metadata
growth_wide_extended <- growth_wide %>%
  left_join(chlorophyll_metadata) %>%
  left_join(mapping_chlorophyll)

blank <- growth_wide_extended %>%
  filter(Notes == "blank") %>%
  mutate(Type = "DMSO_extract") %>%
  group_by(Type) %>%
  dplyr::summarize(A648_blank = mean(A648),
            A665_blank = mean(A665),
            A700_blank = mean(A700)) 

growth_wide_new <- growth_wide_extended %>%
  dplyr::rename("A648_raw" = "A648",
                "A665_raw" = "A665",
                "A700_raw" = "A700") %>%
  mutate(Type = "DMSO_extract",
         S = 12,
         DF = 1) %>%
  left_join(blank) %>%
  mutate(A648 = A648_raw - A648_blank,
         A665 = A665_raw - A665_blank,
         A700 = A700_raw - A700_blank,
         # Chlorophyll amount in soil, based on Caesar et al. 2018
         # 
         # Chl a+b[ug] = [(A665-A700)]*8.02+(A648-A700)*20.2]*DF*S
         # DF - dilution factor
         # S - amount of solvent (mL)
         #
         # Chl a+b [ug*g-1] = Chl a+b[ug]DW
         # DW - soil dry weight [g]
         Chl_tot =((A665-A700)*8.02+(A648-A700)*20.2)*DF*S,
         Chl_tot_per_g_soil = Chl_tot/Dry_soil_weight_g)

growth_wide_per_pot <-  growth_wide_new %>%
  group_by(PotID, Timepoint, Light, Algae_group, Algae_ID, Algae_number, Taxonomic_assignment, Treatment,
           S, DF) %>%
  dplyr::summarize(Chl_tot_per_g_soil = mean(Chl_tot_per_g_soil))

write.table(growth_wide_new, file = paste0(output_soil_chl.dir, "total_chlorophyll_content_persample.tsv"), quote = F, sep = "\t", col.names = T, row.names = F)
write.table(growth_wide_per_pot, file = paste0(output_soil_chl.dir, "total_chlorophyll_content_perpot.tsv"), quote = F, sep = "\t", col.names = T, row.names = F)

write.table(growth_wide_new, file = paste0(output.dir, "soil_final/soil_chlorophyll/total_chlorophyll_content_persample.tsv"), quote = F, sep = "\t", col.names = T, row.names = F)
write.table(growth_wide_per_pot, file = paste0(output.dir, "soil_final/soil_chlorophyll/total_chlorophyll_content_perpot.tsv"), quote = F, sep = "\t", col.names = T, row.names = F)