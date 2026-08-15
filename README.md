# Comparing Baited Remote Underwater Video with Conventional Gears in a Coastal Fish Monitoring Survey: Community, Size-Structure and Habitat Information

This repository contains the data, R scripts, analyses, and outputs from
my master's thesis.

## Abstract

Baited remote underwater video systems (BRUVs) are increasingly used in marine ecology and conservation, but their value in monitoring surveys relative to conventional sampling gears is not well understood. This thesis compared BRUVs with fyke nets and trammel nets in the Shallow Net Survey, an annual coastal monitoring survey conducted by the Institute of Marine Research along the Mid-Norwegian coast (63°–67°N). The goal was to evaluate whether BRUVs provide additional or different information on community biomass composition, size structure and fish-habitat associations. With similar field effort (and therefore cost), BRUVs recorded 35% more biomass and 70% more fish per site than the combination of fyke and trammel nets, with biomass largely driven by a few dominant gadoid species. Fish community biomass composition differed among all gears, while ordination plots showed the BRUVs were positioned between fyke nets and trammel nets, with substantial overlap. BRUVs recorded a broader size range that overlapped with the size classes sampled separately by fyke and trammel nets, including a higher detection of small fish below 10 cm than the net gears, such as Atlantic cod (Gadus morhua) juveniles. Habitat information recorded from the videos was associated with differences in fish diversity and explained a significant but modest part of biomass composition. Vegetation and relief were the most important local habitat variables. 
These results support the use of BRUVs as a complementary, non-extractive monitoring tool alongside conventional gears. BRUVs recorded high gadoid biomass across a broad length range and provided co-located fish and habitat observations that conventional gears do not produce. Further research should evaluate temporal consistency through repeated deployments and investigate the potential of BRUVs for use in survey indices and monitoring. 


## Repository structure

- `data_raw/` – original input data
- `data_interim/` – cleaned and analysis ready datasets
- `metadata/` – data documentation, contains data dictionary
- `scripts/` – R scripts used for data cleaning, analysis, and visualization
- `outputs/` – statistical results, tables, and figures


## Raw data

The `data_raw/` folder contains the original source files used during data
processing, habitat classification, and construction of the master datasets.

- `ALL Dot Point Measurements_2024.csv` and `ALL Dot Point Measurements_2025.csv` – TransectMeasure habitat analysis data for BRUV stations.
- `ALL Lengths_2024.csv` and `ALL Lengths_2025.csv` – Length measurements from BRUV observations.
- `ALL MaxN by stage_2024.csv` and `ALL MaxN by stage_2025.csv` – BRUV MaxN count data separated by stage. adult/juvenile for cod and male/female for cuckoo wrasse.
- `ALL MaxN_2024.csv` and `ALL MaxN_2025.csv` – BRUV MaxN count data without stage separation.
- `garn_ruse_age_clean.rds` – Data from trammel and fyke net catches, including age.
- `garn_ruse_station_clean.rds` – Station-level data from trammel and fyke net catches.
- `Habitat_attributes.xlsx` – Habitat attributes used as input to TransectMeasure for assigning habitat at a station.
- `LW_key.csv` – Length weight key used to assign weights from fish length measurements.

The cleaned analysis workflow uses the master and analysis-ready datasets
stored in `data_interim/`.

## Main analysis datasets

### `station_analysis.rds`

Station-level analysis dataset, one row per sampling station.

Contains sampling information, habitat variables, taxon-level abundance
and biomass, and community metrics including total abundance,
total biomass, richness, Shannon diversity, and evenness.

### `individual_analysis.rds`

Individual-level analysis dataset with one row per recorded individual.

It contains taxonomic information, sampling information, fish length,
weight, and associated habitat variables.

Detailed descriptions of the variables are provided in:

`metadata/data_dictionary.csv`

## Data preparation

The repository contains both master datasets and cleaned analysis-ready datasets.

`station_analysis.rds` was derived from `Station_level_final_with_zeros.rds`.
For BRUV stations, Atlantic herring (`Clupea harengus`) and Atlantic mackerel
(`Scomber scombrus`) were excluded from the analysis. These taxa were retained for trammel-net and fyke-net
samples. Total abundance, total biomass, richness, Shannon diversity, and
evenness were then recalculated.

`individual_analysis.rds` was derived from `garnruse_merged.rds`.
Crustaceans were removed from the individual-level analysis dataset for all
gears. Atlantic herring and Atlantic mackerel were removed only from BRUV
records and retained for trammel-net and fyke-net records.


All preparation steps are implemented in `scripts/00_prepare_data.R`.


## Analysis workflow

Scripts are intended to be run in numerical order

1. `00_prepare_data.R` – prepares the analysis datasets
2. `01_data_overview.R` – overviews sampling and dataset structure
3. `02_descriptive_results.R` – produces descriptive biological results and figures
4. `03_multivariate_analyses.R` – runs PERMANOVA, NMDS, pairwise PERMANOVA, SIMPER, and RDA analyses
5. `04_multivariate_checks.R` – performs multivariate diagnostics and sensitivity checks
6. `05_multivariate_visualization.R` – creates multivariate figures and result tables
7. `06_univariate_diversity_models.R` – fits BRUV diversity models
8. `07_univariate_checks.R` – performs diagnostics and sensitivity checks for the diversity models
9. `08_diversity_visualization.R` – creates diversity-model result tables and visualizations
10. `09_spatial_visualization.R` – creates the study-area map


## Data documentation

Variable descriptions and units for the analysis datasets are provided in:

`metadata/data_dictionary.csv`

## Software

Analyses were conducted in R version 4.4.1 (2024-06-14 ucrt).