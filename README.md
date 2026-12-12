# Diverse subaerial green algae assemble host-specific bacterial and fungal communities from soil

Analysis code for the manuscript:

> **Diverse subaerial green algae assemble host-specific bacterial and fungal communities from soil**
> Magdalena W. Slawinska, Barbara Melkonian, Michael Melkonian, José Flores-Uribe, Paloma Durán & Ruben Garrido-Oter

These scripts are made available to facilitate the reproducibility of our research. If you re-use any or part of this code, please reference with comments and cite our paper. Raw data and intermediate results necessary to run these scripts can be downloaded from metadata/ and data/.

Our manuscript is currently available as a preprint in bioRxiv.

This repository contains the R scripts used to process data and to generate the figures and statistics in the paper. It covers three datasets:

- **Eifel natural samples** (2022 and 2025 sampling): natural site sampling (called *Eifel*)
- **Soil-based experiment**: soil-based system experiment with the subaerial algae (called *soil*)
- **Mesocosm experiment**: mesocosm system experiment with the subaerial algae (called *flask*)

## Pipeline overview

All the scripts are in scripts/.

The whole workflow is orchestrated by [`run_preprocessing.r`](run_preprocessing.r) (steps 0–4), [`master_rarefaction.slurm`](master_rarefaction.slurm) (step 5) and [`run_analysis_after_rarefaction.r`](run_analysis_after_rarefaction.r) (steps 6–8), which source the scripts below in order.

Before you start, define your BASE_DIR in `run_preprocessing.r`, `paths.R` and change the directory path in `master_rarefaction.slurm` and `rarefaction_job.sh`.

| Stage | Purpose | Scripts |
|---|---|---|
| 0. Setup | Paths, packages, helper functions, plotting parameters and colour palettes | `paths.R`, `libraries.R`, `functions.R`, `plotting_parameters.R`, `eifel_color_palettes.r` |
| 1. Pre-rarefaction data | Load the unrarefied tables | `load_pre_data_16S_ASC.R`, `load_pre_data_16S_soil.R`, `load_pre_data_16S_flask.R`, `load_pre_data_16S_soil_7k.R` |
| 2. ASV exclusion | Define ASVs to remove (e.g. ASVs already present in the initial cultures), with supplementary plots of their abundance at the start and later | `ASVs2exclude_soil_16S.r`, `ASVs2exclude_flask.r`,  |
| 3. Load data | Import and clean the 16S/ITS data for soil, Eifel 2022, Eifel 2025 sampling rounds and mesocosm | `load_data_16S_soil.R`, `load_data_16S_soil_7k.R`, `load_data_ITS_soil.R`, `load_data_16S_Eifel.R`, `load_data_ITS_Eifel.R`, `load_data_16S_Eifel25.R`, `load_data_ITS_Eifel25.R`, `load_data_16S_flask.R` |
| 4. Sample curation | `soil_samples2exclude.R`|
| 5. Rarefaction | Run as SLURM jobs, separately | `master_rarefaction.slurm`, `rarefaction_job.sh`, `rarefaction_16S_Eifel10000.r`, `rarefaction_16S_flask.R`, `rarefaction_16S_soil.R`, `rarefaction_ITS_Eifel25.r`,
`rarefaction_ITS_Eifel.R`, `rarefaction_ITS_soil.R`, `rarefaction_16S_Eifel25_batch.r`, `rarefaction_16S_soil_7k.r` |
| 6. Main figures | Eifel vs. CAS and CC1690 comparisons (soil and flask) and their supplements | `filter_commonsamples_soil.r`, `figure_EifelvsCAS22_25_soilonly.r`, `figure_supplemental_eifel22_25.r`, `generate_taxonomy_palettes.R`, `figure_soil_CC1690.R`, `figure_flask_CC1690.R`, `figure_supplemental_soil_CC1690.r`, `figure_supplemental_flask_CC1690.r` |
| 7. Analyses with the final algal set (Algal strains for which molecular and morphological observations agreed), taxon enrichment tests (Wilcoxon) for flask and soil, and the corresponding figures | `load_data_final.r`, `paths_plotting_parameters_final.r`, `figure_soilexp.R`, `flask_enrichment_wilcoxon_extended_final.r`, `soil_enrichment_wilcoxon_new_final.r`, `figure_supplemental_soil_final.r`, `figure_supplemental_flask.r`, `figure_flask_full_final.r` |
| 8. Mantel tests | Community-distance correlation tests, Supplementary Table 6 | `mantel_tests.r` |

The scripts producing the figures: 
| Figure | Script | 
|---|---|
| Figure 1. | `figure_EifelvsCAS22_25_soilonly.r`|
| Figure 2. | `figure_soil_CC1690.r `|
| Figure 3. | `figure_soilexp.R`|
| Figure 4. | `figure_flask_CC1690.R`|
| Figure 5. | `figure_flask_full_final.r`|
| Supplementary Figure S1.–S2.|`figure_supplemental_eifel22_25.r`|
| Supplementary Figure S3.–S4.|`figure_supplemental_soil_CC1690.r`|
| Supplementary Figure S5.–S11.|`figure_supplemental_soil_final.r`|
| Supplementary Figure S12.|`figure_supplemental_flask_CC1690.r`|
| Supplementary Figure S13.–S16.|`figure_supplemental_flask.r`|

## 
## Requirements

- R 4.4.0
- Packages are loaded in `libraries.R`; check that file or scripts/sessionInfo.txt for the full list.
- A SLURM cluster for the rarefaction step (the remaining scripts can run interactively).

## Usage

1. Clone the repository:
   ```bash
   git clone https://github.com/mwslawinska/subaerial-algae-phycosphere-assembly.git
   cd subaerial-algae-phycosphere-assembly
   ```
2. Edit your BASE_DIR in `run_preprocessing.r`.
3. Run the pipeline, either interactively or as a job:
   ```bash
   Rscript run_preprocessing.r
   ```
   Then run ``master_rarefaction.slurm`.
   Finish with `run_analysis_after_rarefaction.r`, either interactively or as a job:
   ```bash
   Rscript run_analysis_after_rarefaction.r
   ```

## Data availability
Upon acceptance of the manuscript, raw sequencing data will be deposited into the European Nucleotide Archive (ENA) under the accession number PRJEB132098.


## Citation

If you use this code, please cite the paper above.

## Contact
For any questions regarding these scripts, please contact
Magdalena W. Slawinska: mslawinska@mpipz.mpg.de