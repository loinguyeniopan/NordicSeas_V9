# R scripts for Nordic Seas marine eukaryote metabarcoding

This repository contains the R analysis and plotting scripts associated with Nguyen et al. (2024), *Taxonomic and abundance biases affect the record of marine eukaryotic plankton communities in sediment DNA archives*, **Molecular Ecology Resources**, 24, e14014. [https://doi.org/10.1111/1755-0998.14014](https://doi.org/10.1111/1755-0998.14014)

## About

The study compared 18S-V9 eDNA communities from surface water, 100 m water, bottom water, and surface sediment at 24 Nordic Seas stations. It examines how plankton diversity is preserved in sediment DNA archives and how taxonomic composition and abundance differ between the water column and seafloor.

## Script order

The scripts are ordered by the study workflow and the main-figure sequence where applicable.

- `00_eukaryote_filtering.R` - pre-analysis eukaryotic V9 sequence filtering and ASV preparation.
- `01_station_map.R` - Figure 1: map of Nordic Seas sampling stations.
- `02_alpha_beta_diversity.R` - Figure 2: Shannon diversity, CSS normalization, and NMDS.
- `03_species_accumulation.R` - Figure 2: ASV accumulation curves for the four sample types.
- `04_taxonomic_treemap.R` - Figure 2: taxonomic composition across water layers and sediment.
- `05_asv_overlap_venn.R` - Figure 3: ASV overlap between water and sediment sample types.
- `06_pr2_similarity_curve.R` - reference-similarity diagnostics against PR2.
- `07_exploratory_css_nmds.R` - exploratory CSS normalization and NMDS plots.

Scripts `00`, `06`, and `07` support preprocessing, quality assessment, or exploratory work and do not map one-to-one to a main-paper figure.

## Requirements

Use R 4.3 or later. Package requirements vary by script and are declared at the beginning of each file. Core packages include `vegan`, `ggplot2`, `dplyr`/`tidyverse`, `metagenomeSeq`, `DECIPHER`, `VennDiagram`, `treemap`, and `maps`.

## Data availability

This repository contains analysis code only. Raw 18S-V9 amplicon reads are available through NCBI SRA BioProject `PRJNA1044761`; supporting data and study details are available with the published article.
