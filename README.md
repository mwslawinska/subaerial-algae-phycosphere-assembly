# Assembly of host-specific bacterial and fungal communities from soil by diverse subaerial green algae

Analysis code for the manuscript:

> **Assembly of host-specific bacterial and fungal communities from soil by diverse subaerial green algae**
> Magdalena W. Slawinska, Barbara Melkonian, Michael Melkonian, José Flores-Uribe, Paloma Durán & Ruben Garrido-Oter

These scripts are made available to facilitate the reproducibility of our research. If you re-use any or part of this code, please reference with comments and cite our paper. Raw data and intermediate results necessary to run these scripts can also be downloaded here.

Our manuscript is currently available as a preprint in bioRxiv.

This repository contains the R scripts used to process data and to generate the figures and statistics in the paper. It covers three datasets:

- **Eifel natural samples** (2022 and 2025 sampling): natural site sampling
- **Soil-based experiment**: soil-based system experiment with the subaerial algae
- **Liquid-based (flask) experiment**: liquid-based system experiment with the subaerial algae

## Pipeline overview

The whole workflow is orchestrated by [`run_complete.r`](run_complete.r), which sources the scripts below in order.

| Stage | Purpose | Scripts |
|---|---|---|
| 0. Setup | Paths, packages, helper functions, plotting parameters and colour palettes | `paths.R`, `libraries.R`, `functions.R`, `plotting_parameters.R`, `eifel_color_palettes.r` |
| 1. Pre-rarefaction data | Load the unrarefied tables | `load_pre_data_16S_ASC.R`, `load_pre_data_16S_soil.R`, `load_pre_data_16S_flask.R`, `load_pre_data_16S_soil_7k.R`, `load_data_16S_soil_7k.R` |
| 2. ASV exclusion | Define ASVs to remove (e.g. ASVs already present in the initial cultures), with supplementary plots of their abundance at the start and later | `ASVs2exclude_soil_16S.r`, `ASVs2exclude_flask.r`, `ASVs2exclude_flask_v2.r` |
| 3. Load data | Import and clean the 16S/ITS data for soil, Eifel 2022, Eifel 2025 and flask | `load_data_16S_soil.R`, `load_data_ITS_soil.R`, `load_data_16S_Eifel.R`, `load_data_ITS_Eifel.R`, `load_data_16S_Eifel25.R`, `load_data_ITS_Eifel25.R`, `load_data_16S_flask.R` |
| 4. Sample curation | Samples to exclude from the soil experiment, samples shared between Eifel datasets, minimal sequencing depths for rarefaction | `soil_samples2exclude.R`, `common_samples_Eifel.r`, `minimal_depths.R` |
| 5. Rarefaction | Run as SLURM jobs, separately from `run_complete.r` | `master_rarefaction.slurm`, `rarefaction_job.sh`, `rarefaction_16S_soil.R`, `rarefaction_ITS_soil.R`, `rarefaction_16S_Eifel.R`, `rarefaction_ITS_Eifel.R`, `rarefaction_16S_flask.R` |
| 6. Main figures | Eifel vs. CAS and CC1690 comparisons (soil and flask) and their supplements | `filter_commonsamples_soil.r`, `figure_EifelvsCAS22_25_soilonly.r`, `figure_supplemental_eifel22_25.r`, `generate_taxonomy_palettes.R`, `figure_soil_CC1690.R`, `figure_flask_CC1690.R`, `figure_supplemental_soil_CC1690.r`, `figure_supplemental_flask_CC1690.r` |
| 7. Analyses with the final algal set, taxon enrichment tests (Wilcoxon) for flask and soil, and the corresponding figures | `load_data_no1034.r`, `paths_plotting_parameters_no1034.r`, `flask_enrichment_wilcoxon_extended_no1034.r`, `soil_enrichment_wilcoxon_new_no1034.r`, `figure_supplemental_soil_no1034.r`, `figure_supplemental_flask.r`, `figure_flask_full_no1034.r` |
| 8. Mantel tests | Community-distance correlation tests | `mantel_tests.r` |

Rarefaction (stage 5) must be completed before `filter_commonsamples_soil.r` and the figure scripts are run.

## Requirements

- R 4.4.0
- Packages are loaded in `libraries.R`; check that file for the full list.
- A SLURM cluster for the rarefaction step (the remaining scripts can run interactively).

## Usage

1. Clone the repository:
   ```bash
   git clone https://github.com/mwslawinska/<repo-name>.git
   cd <repo-name>
   ```
2. Edit `paths.R` so the input and output paths point to your copy of the data. Also change the hard-coded `setwd()` at the top of `run_complete.r`.
3. Run the pipeline, either interactively or as a job:
   ```bash
   Rscript run_complete.r
   ```
   Before running the script, comment all the lines after the rarefaction stage 5. The rarefaction jobs (stage 5) are submitted separately with `master_rarefaction.slurm`. Between stage 4 and stage 6, run the rarefaction jobs and wait for them to finish. After running the rarefaction, comment the lines running the scripts form stages 1-4 and run stages 6-8. In `run_complete.r`, the stage 5 section only contains comments, so the script will not run the rarefaction itself.

## Data availability


## Citation

If you use this code, please cite the paper above.

## Contact
For any questions regarding these scripts, please contact
Magdalena W. Slawinska: mslawinska@mpipz.mpg.de