######################
# Build phyloseq object and rarefy data
# 16S

######################
######################
# Load necessary data (preprocessed before)
asv_table_16S <- read.table(paste0(output_soil_16S.dir, "asv_table_7200.tsv"), sep = "\t", quote = "", header = T, check.names = F)
bact_taxonomy <- read.table(paste0(output_soil_16S.dir, "16S_taxonomy_7200.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T)
mapping4phyloseq_16S_df <- read.table(file = paste0(output_soil_16S.dir, "asv_table_long_plus_7200.tsv"), sep = "\t", quote = "", header = T, check.names = F, fill = T, comment.char = "?") %>%
  dplyr::select(-c("Depth", "RA", "Taxon", "Domain", "Phylum", "Counts", "ID",
                   "Class","Order","Family", "Genus","Species", "ASV_type", "Exclude")) %>%
  unique()

mapping4phyloseq_16S_df$SampleID <- as.character(mapping4phyloseq_16S_df$SampleID)

################
# Build phyloseq object
# phyloseq
mapping4phyloseq_16S <- mapping4phyloseq_16S_df
rownames(mapping4phyloseq_16S) <- mapping4phyloseq_16S$SampleID

bact_taxonomy4phyloseq_16S <- bact_taxonomy
rownames(bact_taxonomy4phyloseq_16S) <- bact_taxonomy4phyloseq_16S$ID

bact_taxonomy4phyloseq_16S <- bact_taxonomy4phyloseq_16S %>%
  filter(ID %in% rownames(asv_table_16S)) %>%
  dplyr::select(c("ID","Domain", "Phylum", "Class", "Order", "Family","Genus", "Species"))

rownames(bact_taxonomy4phyloseq_16S) <- bact_taxonomy4phyloseq_16S$ID
bact_taxonomy4phyloseq_16S <- bact_taxonomy4phyloseq_16S[
  match(rownames(asv_table_16S), rownames(bact_taxonomy4phyloseq_16S)), ]
stopifnot(identical(rownames(asv_table_16S), rownames(bact_taxonomy4phyloseq_16S)))

# ---- Build phyloseq ----
OTU <- otu_table(as.matrix(asv_table_16S), taxa_are_rows = TRUE)
TAX <- tax_table(as.matrix(bact_taxonomy4phyloseq_16S))
SAM <- sample_data(mapping4phyloseq_16S)
physeq <- phyloseq(OTU, TAX, SAM)

# free big objects you no longer need
rm(asv_table_16S, bact_taxonomy, mapping4phyloseq_16S_df, bact_taxonomy4phyloseq_16S, OTU, TAX, SAM)
gc()

# ---- Batched mirlyn rarefaction + running sum ----
depth <- 7200
reps_total <- 1000
rep_batch <- 20       
seed0 <- 360

taxa_ids <- taxa_names(physeq)
samp_ids <- sample_names(physeq)

# running sum (taxa x samples)
sum_mat <- matrix(0, nrow = length(taxa_ids), ncol = length(samp_ids),
                  dimnames = list(taxa_ids, samp_ids))

done <- 0
while (done < reps_total) {
  reps_now <- min(rep_batch, reps_total - done)
  cat("Batch", done + 1, "to", done + reps_now, "of", reps_total, "\n")

  physeq_raref <- mirl(physeq, libsize = depth, rep = reps_now, set.seed = seed0 + done)

  # taxa x (samples*reps_now)
  m <- mirlyn:::repotu_df(physeq_raref)

  # columns look like "1-SampleA" etc -> get base sample name
  base <- sub("^[0-9]+-", "", colnames(m))

  # sum counts over replicates for each sample (within this batch)
  idx_list <- split(seq_along(base), base)
  for (s in names(idx_list)) {
    sum_mat[, s] <- sum_mat[, s] + rowSums(m[, idx_list[[s]], drop = FALSE])
  }

  done <- done + reps_now
  cat(sprintf("Done: %d/%d reps (%.1f%%)\n", done, reps_total, 100*done/reps_total))

  if (done %% 100 == 0) {
  saveRDS(list(sum_mat = sum_mat, done = done),
          file = paste0(output_soil_16S.dir, "rarefy_checkpoint.rds"))
  cat("Checkpoint saved at", done, "reps\n")
}

  rm(physeq_raref, m, base, idx_list)
  gc()
}

avg_mat <- sum_mat / reps_total

write.table(avg_mat,
            paste0(output_soil_16S.dir, "average_raref_matrix_7200.tsv"),
            sep="\t", quote=FALSE, row.names=TRUE, col.names=TRUE)

rm(avg_mat, sum_mat, physeq)
gc()