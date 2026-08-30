# Cucumber rhizosphere microbiome analysis scripts

This directory contains the analysis code accompanying the manuscript on
cross-study integration of cucumber rhizosphere microbiomes and retrospective
enrichment of plant growth-promoting bacterial isolates.

## Script order

1. `01_QIIME2_Upstream_Pipeline.sh`  
   Primer-specific import and denoising, quality filtering, merging, and 99%
   SILVA closed-reference OTU construction.

2. `02_Community_Assembly_and_Biomarkers.R`  
   Analyses performed within rhizosphere samples, including core microbiome
   identification, treatment-associated differential abundance, and candidate
   biomarker visualization. This script does **not** use rhizosphere-versus-
   bulk-soil contrasts for isolate prioritization.

3. `03_CoOccurrence_Network_Topology.R`  
   Progressive network edge selection, density-controlled 5% fallback, Zi-Pi
   topology, network-hub identification, and network visualizations.

4. `04_Functional_Metabolic_Profiles.R`  
   Predicted functional-profile and metabolite-profile visualizations.

5. `05_Fig1_Alpha_Beta_Diversity_Reanalysis.R`  
   Complete Fig. 1 reanalysis. All samples are retained for descriptive panels;
   study-adjusted inference is used for the integrated dataset, and the
   within-study comparable subset contains independent samples from studies
   contributing both soil compartments. No one-to-one pairing is assumed.

6. `06_Fig2_Soil_Compartment_Reanalysis.R`  
   Fig. 2 rhizosphere-versus-bulk-soil differential genera. It combines a
   study-stratified Wilcoxon analysis of the within-study comparable subset with
   ANCOM-BC2 using Study as a covariate in the integrated dataset.

7. `07_Batch_Adjusted_Greenhouse_Screening_GLMM.R`  
   Binomial mixed-effects model for screening positivity:
   `Positive ~ Prioritized + (1 | Batch)`. The script exports the adjusted odds
   ratio, 95% Wald confidence interval, P value, batch-level summaries, and
   convergence/singularity diagnostics.

## Required input files

Place the required input files in the working directory before running the R
scripts:

- `feature-table.tsv`
- `taxonomy.tsv`
- `metadata_perfect_match.txt`
- functional-profile tables required by script 04
- `batch_analysis.xlsx` or `batch_analysis.csv` for script 07

The screening table must contain these columns:

| Column | Meaning |
|---|---|
| `Batch` | greenhouse screening batch |
| `Prioritized` | framework-prioritized status (1/0 or equivalent text) |
| `Positive` | screening outcome (1/0 or equivalent text) |
| `StrainID` | optional isolate identifier |

For the current manuscript dataset, the expected screening totals are 927
isolates from 39 batches: 56/63 prioritized isolates and 49/864
non-prioritized isolates were positive. With the manuscript input table,
script 07 reproduces an adjusted odds ratio of approximately 310.2
(95% CI 104.6-919.9).

## Reproducible execution

Run each R script from this directory. For example:

```bash
Rscript 05_Fig1_Alpha_Beta_Diversity_Reanalysis.R
Rscript 06_Fig2_Soil_Compartment_Reanalysis.R
Rscript 07_Batch_Adjusted_Greenhouse_Screening_GLMM.R batch_analysis.xlsx
```

Each reanalysis script writes outputs to its own subdirectory and records
`sessionInfo()` where applicable. Software and package versions reported in
the manuscript should be retained when reproducing the final submitted
figures.

## Important scope distinction

Fig. 1 and Fig. 2 characterize soil-compartment patterns. The isolate
prioritization framework itself is based on the union of rhizosphere-derived
core taxa, rhizosphere treatment-associated biomarkers, and rhizosphere
network hubs. Soil-compartment differential taxa were not used to select the
63 isolates.
