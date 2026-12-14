# R scripts for Nordic Seas marine eukaryote metabarcoding

This repository contains the downstream R analyses for Nguyen et al. (2024), *Taxonomic and abundance biases affect the record of marine eukaryotic plankton communities in sediment DNA archives*, **Molecular Ecology Resources**, 24, e14014. [https://doi.org/10.1111/1755-0998.14014](https://doi.org/10.1111/1755-0998.14014)

## About

The study compared 18S-V9 eDNA communities from surface water, 100 m water, bottom water, and surface sediment at 24 Nordic Seas stations. It assessed how plankton diversity is recorded in sediment DNA archives and how taxonomic composition and abundance differ between the water column and seafloor.

The `analysis-plotting/` directory contains a concise, numbered workflow for input validation, alpha diversity, Bray–Curtis NMDS, species accumulation, and ASV overlap among the four sample types.

## Requirements

Use R 4.3 or later with `vegan`, `ggplot2`, and `ggrepel` installed.

## Data availability

This repository contains analysis code only. Raw 18S-V9 amplicon reads are available through NCBI SRA BioProject `PRJNA1044761`; supporting data and study details are available with the published article.

To run the scripts locally, create `data/raw/` containing `asv_counts.csv` (samples × ASVs) and `sample_metadata.csv`. Metadata must use matching sample IDs and include `sample_type` with one of: `surface_water`, `100m_water`, `bottom_water`, or `sediment`.
