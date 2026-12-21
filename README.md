# Project name

High-throughput phenome-wide analyses of electronic health records in primary care and secondary care to identify phenotypes associated with COVID-19 disease severity and acute post-infection sequelae.

## Project description

The sudden impact of the COVID-19 pandemic exposed a lack of health data infrastructure for responding to whole-system civil emergencies. Some underlying diseases were linked to severe COVID-19 infection, but clinical practice, research, and policy have largely considered diseases one at a time or in small groups, leaving knowledge across thousands of diseases missing or fragmented. In this project, we established a systematic, agnostic approach to assessing health across all diseases in an entire national population and implemented this approach on the eve of the pandemic in England.

## How to cite this work

Denaxas S, Torralbo A, Fitzpatrick N et al.
Atlas for Health—learning from the nation's health on the eve of the COVID-19 pandemic in England: the nation as a cohort study
The Lancet, 2026; 0

https://www.thelancet.com/journals/lancet/article/PIIS0140-6736(26)01478-9/fulltext

https://doi.org/10.1016/S0140-6736(26)01478-9

## Project approval

This project has been approved by the CVD-COVID-UK Approvals & Oversight Board (Project ID: CCU013).

## Contents

### Phenotypes

Project phenotypes (`atlascodes`) for project CCU013_02 

### Code

Curation and analysis code for project CCU013_02. The code runs inside the NHS England Secure Data Environment (SDE) in two stages:

1. **Databricks** (`Databricks/`): data curation in SQL and PySpark: define cohorts, map records to phenotypes (atlascodes) and build analysis tables.
2. **R** (`R/`): analysis in RStudio Server: read Databricks tables to produce counts, models, co-occurrence analyses and descriptive tables

Files are numbered (roughly) in the order they should be run.

## Databricks

| File | Description |
|------|-------------|
| `000_Define_covid_cohort` | Defines the COVID-19 cohorts |
| `0001a_Load_New_Lookups_Improved_Map_v200.ipynb` | Loads the atlascode lookups (dictionary, map, rollmap) |
| `0002_Pivot_HES_APC.ipynb` | Pivots HES APC diagnoses |
| `0003_Map_HES_to_atlascodes_v200.ipynb` | Maps HES diagnoses to atlascodes (v200) |
| `0004_Explode_atlascodes_v200.ipynb` | Builds the unrolled table of first events before study start, with QC |
| `001_Create_skinny_covid` | Joins the demographics tables to the COVID-19 population for use in R |
| `001bb_create_covid_most_severe_event.ipynb` | Finds each person's most severe COVID-19 event and its date |
| `006c_counts_hospitalisations_*.ipynb` | Builds hospitalisation tables and results (admissions, length of stay) |
| `007_ICS_gp.ipynb` | Identifies denominator |
| `008_med_gp_bnf.ipynb` | Builds the dispensed medications table (BNF) for the study population |
| `010_ethnicity_granular_prodDates.ipynb` | Maps granular ethnicity (adapted from Pineda-Moncusi et al., 2024) |
| `010_standpop.ipynb` | Builds the EU standard population used for standardisation |
| `013_sets.ipynb` | Counts people in sets of diseases |
| `014_denominators_run_random.py` | Samples the denominator population and counts diseases |
| `00_Load_helpers.py` | Helper functions used by the other notebooks |


## R

| File | Description |
|------|-------------|
| `00_atlas_functions.R`, `00_atlas_MM_functions.R` | Shared functions for the main and multimorbidity (MM) analyses |
| `01_atlas_main.R`, `01_atlas_main_models.R` | Main phenome-wide analysis and regression models |
| `01b_atlas_main_ics.R` | Main analysis run |
| `02_MM_cooc_1_dis.R`, `03_MM_cooc_1b_dis.R`, `03_MM_cooc_2_n.R` | Disease co-occurrence counts, prevalence and prevalence ratios |
| `04_MM_med_primarycare_meds_*.R` | Co-occurrence analyses with dispensed medications |
| `05b_outputs_functions_lists.R` | Helper functions for preparing outputs |
| `07_admissions.R` | Hospital admission descriptives |
| `07_table1*.R` | Descriptive "Table 1" summaries by cohort, data source and disease sets |


SNOMED Clinical Terms® content © International Health Terminology Standards Development Organisation.

ICD-10 codes, terms and text © World Health Organization, Third Edition. 2007.