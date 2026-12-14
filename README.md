# R scripts for Nordic Seas marine eukaryote metabarcoding

This repository contains the downstream R analyses for Nguyen et al. (2024), *Taxonomic and abundance biases affect the record of marine eukaryotic plankton communities in sediment DNA archives*, **Molecular Ecology Resources**, 24, e14014. [https://doi.org/10.1111/1755-0998.14014](https://doi.org/10.1111/1755-0998.14014)

## About

The study compared 18S-V9 eDNA communities from surface water, 100 m water, bottom water, and surface sediment at 24 Nordic Seas stations. It assessed how plankton diversity is recorded in sediment DNA archives and how taxonomic composition and abundance differ between the water column and seafloor.

The `analysis-plotting/` directory follows the paper workflow:

- `01_station_map.R` — Figure 1 station map;
- `02_alpha_beta_diversity.R` — Figure 2 alpha diversity and NMDS;
- `03_species_accumulation.R` — Figure 2 ASV accumulation curves;
- `04_taxonomic_treemap.R` — Figure 2 taxonomic composition;
- `05_asv_overlap_venn.R` — Figure 3 ASV overlap among sample types;
- `06_pr2_similarity_curve.R` — similarity diagnostics against PR2;
- `07_eukaryote_filtering.R` — eukaryotic V9 sequence filtering and ASV preparation; and
- `08_exploratory_css_nmds.R` — exploratory CSS normalization and NMDS plots.

## Requirements

Use R 4.3 or later with `vegan`, `ggplot2`, and `ggrepel` installed.

## Data availability

This repository contains analysis code only. Raw 18S-V9 amplicon reads are available through NCBI SRA BioProject `PRJNA1044761`; supporting data and study details are available with the published article.
