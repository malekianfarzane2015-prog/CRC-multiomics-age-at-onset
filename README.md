# Multi-omics analysis of colorectal cancer by age at onset

Analysis code for the manuscript on integrated metabolomic and inflammatory
marker profiling of early-onset (EOCRC, <50 years) and late-onset (LOCRC,
>=50 years) colorectal cancer in the ColoCare Study / MetaboCCC consortium.

Every script here was used to produce results reported in the manuscript.

## Cohort

| | |
|---|---|
| Patients with inflammatory marker data | 368 |
| Patients with metabolomic data | 298 |
| Matched on both platforms | 291 |
| After excluding discarded QC samples | 286 |
| After excluding stage 0 | **279** |
| Early-onset (<50 years) | 39 |
| Late-onset (>=50 years) | 240 |
| Metabolites retained | 142 |
| Inflammatory markers retained | 5 |

Survival analyses are restricted to stage I-III (224 patients, 33 deaths)
unless stated otherwise.

A subset of 100 patients also has 16S rRNA gene sequencing data (13 early-onset,
87 late-onset), after excluding samples with fewer than 1,000 reads. Microbiome
analyses are limited to that subset and are exploratory.

## Data

The scripts read three input files, which are **not** included in this
repository because they contain individual patient data:

| File | Contents |
|---|---|
| `merged_all_metaboCCC.xlsx` | clinical variables and 145 metabolites, 298 patients |
| `MetaboCCC_Germany_LOD.xlsx` | per-batch limits of detection |
| `cytokines_metaboCCC_CAW.xlsx` | inflammatory marker measurements and QC sheets |
| `Untrimmed_seqtab_center7_1.rds` | DADA2 sequence table, 106 samples x 56,668 ASVs |

The SILVA 138.1 reference files for taxonomy assignment are downloaded separately
from https://zenodo.org/records/4587955 into `data/`.

Data are available from the ColoCare Study on reasonable request, subject to
the consortium's data access policy. See `data/README.md`.

## Running the analysis

Place the three input files in `data/`, then:

```r
source("R/00_run_all.R")
```

Scripts write intermediate objects to `output/` and figures to `figures/`.
Each script can also be run on its own, in the order below.

### Data preparation

| Script | What it does |
|---|---|
| `01_lod_summary.R` | counts values below the limit of detection per metabolite |
| `02_impute_lod.R` | excludes metabolites with >=90% censored values; substitutes LOD/2 and LLOQ/2 |
| `03_build_dataset.R` | applies inflammatory marker QC per analyte, merges the two platforms, excludes stage 0 |
| `04_table1.R` | Table 1, cohort characteristics by age group |
| `05_transform_metabolites.R` | log2 transformation; archives the untransformed values |

### Single-platform analyses

| Script | What it does |
|---|---|
| `06_metabolite_pca_volcano.R` | PCA, PERMANOVA with dispersion test, volcano plot |
| `07_cytokine_pca_dotplot.R` | PCA and group comparisons for the inflammatory markers |
| `08_cytokine_qc_figure.R` | Figure S1, QC of the inflammatory marker assay |
| `09_lasso_metabolites.R` | LASSO logistic regression, cross-validated AUC, bootstrap stability |
| `10_lasso_cytokines.R` | multivariable logistic regression (primary) and LASSO (secondary) |
| `11_supplementary_tables.R` | Tables S1 and S2 |

### Supervised integration (DIABLO)

| Script | What it does |
|---|---|
| `12_diablo.R` | block sPLS-DA, tuning, loadings, Kaplan-Meier and Cox models |
| `13_diablo_forest.R` | forest plots of the DIABLO Cox models |

### Unsupervised integration (MOFA)

| Script | What it does |
|---|---|
| `14_mofa_export.R` | writes a single self-contained input file for MOFA |
| `15_mofa_train.R` | trains the model, tests every factor against age, checks the leading factor |
| `16_mofa_figures.R` | variance explained, factors by age group, feature weights, Kaplan-Meier |
| `17_mofa_forest.R` | forest plots of the MOFA Cox models |
| `18_mofa_network.R` | correlation network of the leading factor's features |

### Microbiome

| Script | What it does |
|---|---|
| `19_microbiome_prepare.R` | length filter, chimera removal, SILVA taxonomy, genus collapse, matching to the cohort |
| `20_microbiome_table2.R` | Table 2, characteristics of the three-platform cohort |
| `21_microbiome_alpha.R` | alpha diversity at ASV level, rarefied, with adjusted models |
| `22_microbiome_beta.R` | PCoA, PERMANOVA and dispersion, Bray-Curtis and Aitchison |
| `23_microbiome_differential.R` | differential genus abundance by age and by stage |
| `24_microbiome_survival.R` | Kaplan-Meier and Cox models for diversity and selected genera |

`19_microbiome_prepare.R` needs `dada2` and the SILVA 138.1 reference files in
`data/`; the rest do not.

`15_mofa_train.R` needs Python with `mofapy2`; the others do not. Training was
run on a separate machine, which is why `14_mofa_export.R` writes a portable
input file and the later scripts read saved results rather than refitting.

## Analysis decisions

Choices a reader may want to check, all implemented in the scripts rather than
applied by hand:

- **Left-censored values.** Metabolites with >=90% of values below the limit of
  detection were excluded; remaining censored values were replaced with LOD/2,
  and values below the lower limit of quantification with LLOQ/2.
- **Inflammatory marker QC.** Rules were applied per analyte, never per patient:
  discarded samples were removed, values above the upper limit of detection were
  truncated at that limit, values below the lower limit were replaced with
  LLOD/2, and remaining gaps were imputed by k-nearest neighbours (k = 5).
- **Transformation.** Both blocks were log2-transformed and each feature was
  autoscaled to zero mean and unit variance.
- **MOFA view scaling.** The metabolite block has 142 features against 5 for the
  inflammatory block, so view-level scaling was enabled; without it the
  metabolite block dominates every factor.
- **Number of MOFA factors.** Models were fitted with 10 and with 20 factors.
  Results are reported for 20; the age-associated factor was not resolved in the
  more constrained fit.
- **Multiple testing.** Benjamini-Hochberg correction was applied across all
  factors for the MOFA analyses and across all metabolites for the volcano plot.
- **Microbiome processing.** ASVs were restricted to 440-470 bp (99.8% of reads),
  chimeras removed by the consensus method, taxonomy assigned against SILVA
  138.1, and variants collapsed to genus. Samples below 1,000 reads were
  excluded. Genera were retained if present in at least 10% of either comparison
  group, rather than 10% overall: a global filter removes taxa that are common
  in a small group but rare in the cohort, which is the pattern a group
  comparison is meant to detect.
- **Alpha diversity** was computed at ASV level on the unfiltered table, since
  prevalence filtering removes the rare taxa that richness measures, and
  rarefied to the lowest depth over 100 averaged draws.
- **Survival models.** Restricted to stage I-III, since stage IV dominates the
  hazard. Component scores were analysed both continuously and dichotomised at
  the cohort median, with cut-point sensitivity at the 40th and 60th percentiles.

## Reproducibility

All scripts set `set.seed(123)`. MOFA training is stochastic; the trained model
used for the manuscript is saved as `output/MOFA_final.hdf5` and the downstream
scripts read it rather than refitting, so figures reproduce exactly.

Session information for the analysis environment is in `sessionInfo.txt`.

## Software

R (>= 4.3) with: dplyr, tidyr, ggplot2, readxl, openxlsx, gtsummary, flextable,
vegan, glmnet, pROC, mixOmics, MOFA2, survival, survminer, igraph, ggraph,
patchwork, VIM, dada2, ggrepel.

MOFA training additionally requires Python (>= 3.10) with `mofapy2`, reached
from R through `reticulate`.

## Citation

If you use this code, please cite the manuscript. Details will be added here on
publication.

## Contact

Questions about the code can be raised as an issue in this repository.
