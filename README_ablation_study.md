# *Mastomys natalensis* ablation study

This workflow compares LE-SINR range predictions generated from a baseline ecological description with predictions generated after removing words or phrases from that description. It produces:

- global GeoTIFF probability maps (`.tif`);
- GritLM text embeddings (`.pt`); and
- metrics quantifying semantic and spatial changes.

The study is divided into two ablation runs:

| Run | Script | SLURM script | Method | Output |
|---|---|---|---|---|
| Single-word | `le_sinr_ablation.py` | `run_ablation.sh` | Removes non-stopwords from the full prompt one at a time | `outputs/` |
| Targeted phrase | `pw_le_sinr_ablation.py` | `pw_run_ablation.sh` | Removes a defined list of phrases containing two or more paired words from the 12 prompt variants | `outputs2/` |

## Full workflow execution order

Run the steps in the following order. The scripts named in bold are the primary entry points for each stage.

| Step | Environment | Script / file | Primary input(s) | Key output(s) |
|---:|---|---|---|---|
| 1 | HPC (SLURM) | `run_ablation.sh` (`le_sinr_ablation.py`) | Pretrained LE-SINR model and covariates | `outputs/` with single-word `.tif` and `.pt` files |
| 2 | HPC (SLURM) | `pw_run_ablation.sh` (`pw_le_sinr_ablation.py`) | Pretrained LE-SINR model and covariates | `outputs2/` with paired-word `.tif` and `.pt` files |
| 3 | Local (Python) | `calculate_metrics.py` | `outputs/` and `outputs2/` | `data/ablation_metrics_summary.csv` |
| 4 | Local (Python) | `extract_embeddings.py` | `.pt` files in `outputs/` and `outputs2/` | `data/master_embeddings_matrix.csv` |
| 5 | Local (Python) | `pca_filenaming.py` | `outputs/` and `outputs2/` | `data/pca_file_order.csv` |
| 6 | Local (R) | `01_load_arha.R` | Project ArHa GitHub `.rds` | `data/arHa_m.nat_lassa_gt.csv` |
| 7 | Local (R) | `02_ablation_data_engineering.R` with `functions.R` | `outputs/`, `outputs2/`, and data CSVs | Processed CSVs in `results/` |
| 8 | Local (R/Quarto) | `03_exploratory_data_analysis.qmd` | Rasters, embeddings, and ArHa CSV | PCA, scree, and UMAP plots in `figures/` |
| 9 | Local (R) | `04_ablation_data_visualisation.R` with `functions.R` | Processed CSVs in `results/` | ROC-AUC, Boyce, PR-AUC, and spatial-delta plots in `figures/` |
| 10 | Local (R/Quarto) | `05_le_sinr_report.qmd` with `functions.R` | `data/` and `results/` CSVs | `05_le_sinr_report.md` |

## 1. Prerequisites

- A local copy of this repository.
- Python 3.9 and Conda.
- An NVIDIA GPU is recommended for GritLM-7B and LE-SINR inference.
- The LE-SINR source modules imported by the inference scripts (`utils`, `models`, `datasets`, and `setup`); they are not included in this repository snapshot.
- The LE-SINR checkpoint (`pretrained_models/model.pt`), environmental covariates and masks, and `paths.json`. The R helper `functions.R` is included at the project root.
- An HPC account with SLURM and access to a shared project directory.

Create and activate the environment locally or on the HPC:

```bash
conda create -n sinr_icml python=3.9
conda activate sinr_icml
pip install -r requirements.txt
python3 -m nltk.downloader stopwords
```

Download the environmental covariates and pretrained model from their authorized sources. Configure `paths.json` for the data and mask locations. Place the checkpoint in:

```text
pretrained_models/model.pt
```

### R and Quarto setup

Install R 4.6.1, the version recorded in `renv.lock`, and the latest RStudio Desktop. RStudio 2022.07 and later supports Quarto documents; you can open a `.qmd` file in RStudio and use its **Render** button without installing Quarto as an R package or running a Quarto command in the terminal.

Open the project in RStudio and restore the pinned R package versions in the R console:

```r
renv::restore()
```

The project `.Rprofile` bootstraps the pinned `renv` version, and `renv::restore()` installs the package versions recorded in `renv.lock`. `tools` and `grid` are included with R. Packages installed from source may require a working C/C++ toolchain; `sf` and `terra` may also require system libraries such as GDAL, GEOS, and PROJ. Install the versions appropriate for your operating system if package restoration fails.

Verify R is available in RStudio's Console:

```r
R.version.string
```

RStudio provides the Quarto rendering interface for `.qmd` reports.

## 2. Configure the HPC scripts

Before uploading, review the two SLURM scripts and replace cluster-specific values with those used by your project:

- `ENV_ROOT` or `${APPS}`: Conda or virtual-environment location;
- `cd ...`: repository path on the shared filesystem;
- `OUTPUT_DIR`: desired output directory;
- `--partition`, `--cpus-per-task`, `--mem`, `--time`, and `--mail-user`;
- the GPU allocation if required.

The scripts are currently configured for the project paths used by the original study. Do not assume that those paths exist on another HPC system.

Stage the required external datasets, `paths.json`, and pretrained model on the shared HPC filesystem; keep the expected relative paths intact when preparing the code and data directories.

## 3. Run the ablation studies on the HPC

From the repository directory on the HPC:

```bash
sbatch run_ablation.sh
sbatch pw_run_ablation.sh
```

Check the queue and logs:

```bash
squeue -u "$USER"
tail -f ablation_<JOB_ID>.log
```

`run_ablation.sh` submits `le_sinr_ablation.py` and writes to `outputs/`. It generates:

- `mastomys_<prompt_variant>.tif` for each prediction; and
- `embedding_<prompt_variant>.pt` for each GritLM text embedding.

`pw_run_ablation.sh` submits `pw_le_sinr_ablation.py` and writes to `outputs2/`. It applies the targeted phrase removals defined in `target_phrases` and uses the same `.tif` and `.pt` naming convention.

If a run fails, retain the `.log` and `.err`/`.out` files and check that the model, environmental data, masks, and Python environment are all accessible to the compute node.

## 4. Transfer the results locally

Copy both output folders back to the repository root, preserving their names:

```bash
scp -r <hpc-user>@<hpc-host>:/<shared-project-path>/outputs ./
scp -r <hpc-user>@<hpc-host>:/<shared-project-path>/outputs2 ./
```

Expected local structure:

```text
outputs/
├── mastomys_<prompt_variant>.tif
└── embedding_<prompt_variant>.pt

outputs2/
├── mastomys_<prompt_variant>.tif
└── embedding_<prompt_variant>.pt
```

Verify that GeoTIFF and embedding filenames correspond after transfer. The first run is the single-word baseline/ablation set, and the second run is the targeted-phrase ablation set.

## 5. Calculate ablation metrics

From the repository root, run:

```bash
python3 calculate_metrics.py
```

This loads the baseline and ablated rasters and embeddings, then exports `data/ablation_metrics_summary.csv`. The output includes:

- `ablation_target`: the filename-derived prompt variant;
- `ablation_type`: `single-word` or `paired-word`;
- `cosine_similarity`: semantic similarity between the full prompt and its corresponding  ablated text embeddings; and
- `mean_spatial_delta`: mean absolute difference between the baseline and ablated probability rasters.

For each ablation, the script selects the full-prompt raster and embedding from the same category. It also pairs the ablation map with its embedding by matching the prompt-variant name. For example, `mastomys_anthropogenic_commensalism_dd9_dropped_01_rodent.tif` is compared with that category's full-prompt files and paired with `embedding_anthropogenic_commensalism_dd9_dropped_01_rodent.pt`. Paired-word ablations in `outputs2/` use the corresponding category baselines from `outputs/`.

## 6. Prepare embedding matrices for PCA

`extract_embeddings.py` loads every `.pt` embedding in `outputs/` and `outputs2/`, stacks it into a matrix, and exports it to CSV. Both input folders and the output path are resolved relative to the script's project directory.

```bash
python3 extract_embeddings.py
```

The script writes the embeddings to `data/master_embeddings_matrix.csv` without headers or row numbers. Each row corresponds to one `.pt` file; use `data/pca_file_order.csv` to identify the file for each row. Both scripts sort files from `outputs/` first, followed by files from `outputs2/`, so the row order matches the filename order.

Use `pca_filenaming.py` to generate the corresponding filename order:

```bash
python3 pca_filenaming.py
```

The script reads `outputs/` and `outputs2/` relative to the project root and writes `data/pca_file_order.csv`, which should be joined to PCA or UMAP scores by row position.

## 7. Preparing the ArHa ground-truth dataset (`01_load_arha.R`)

Before data engineering, run `01_load_arha.R` to download and prepare the Project ArHa database. The script downloads ArHa database v0.91 (`Project_ArHa_database_2026-01-09.rds`) directly from GitHub, then:

1. Joins the relational host and pathogen tables.
2. Filters for *Mastomys natalensis* and *Mammarenavirus lassaense* within West Africa:
   - longitude: −17.5 to 15.0;
   - latitude: 0.0 to 18.0.
3. Removes inconclusive records. It retains rows where `number_positive > 0` or `number_negative > 0`, then converts the field counts into a binary `Presence` variable:
   - `1` = Lassa-positive;
   - `0` = Lassa-negative.
4. Exports `Longitude`, `Latitude`, and `Presence` to `data/arHa_m.nat_lassa_gt.csv`.

Run the script from R or RStudio before Step 8:

```r
source("01_load_arha.R")
```

## 8. Data engineering (`02_ablation_data_engineering.R`)

After preparing the ArHa ground-truth file, run `02_ablation_data_engineering.R`. This script uses the root-level `functions.R` and combines the transferred rasters with the Python and ArHa CSV outputs.

```r
source("02_ablation_data_engineering.R")
```

For each GeoTIFF, the workflow:

1. Reads the raster and masks invalid ocean or `NoData` cells.
2. Converts valid cell probabilities into tabular records containing longitude and latitude.
3. Adds the ablation filename and ablation type.
4. Matches baseline and ablated predictions to the ArHa trapping records (161 rows in the current dataset, representing 110 host records at 83 coordinates).
5. For the global comparison, samples 1,000 random valid locations from the first raster once, then extracts values from every raster at those same locations.
6. Writes the processed, analysis-ready CSV files to `results/`.

The global random locations and the ArHa trapping records are separate sets. The current ArHa export contains 161 trapping records from 110 host records at 83 coordinates; multiple records or host records can share a coordinate. The script uses the same random locations across all rasters for the global comparison, and the same ArHa trapping records for the local comparison. Reusing records makes prediction differences attributable to prompt ablation rather than to differences in sampling.

For local ablation effects, each ablated raster is compared with the unablated `FULL_PROMPT` raster from the same prompt category at the same ArHa records. Base Text probabilities are retained separately for the baseline performance calculations. The local-delta, summary, synthesis, and downstream visualization files must be regenerated after changing this pairing.

Single-word ROC-AUC changes in the visualization workflow are also calculated relative to the full prompt from the same category, rather than to one global Base Text AUC.

## 9. Step 2: Exploratory Embedding Analysis — PCA & UMAP (`03_exploratory_data_analysis.qmd`)

The complete rendered workflow, including code, results, and plots, is available in the committed [exploratory analysis report](./03_exploratory_data_analysis.md). To rerun the analysis, open `03_exploratory_data_analysis.qmd` in RStudio and click **Render**.

1. **Dynamic Baseline Extraction:** Extract probabilities at the ArHa trapping records directly from `outputs/` and `outputs2/`, matching each ablated `.tif` to its corresponding category `FULL_PROMPT` baseline.
2. **Principal Component Analysis (PCA):** Load `data/master_embeddings_matrix.csv` with `col_names = FALSE` and `data/pca_file_order.csv`, then run `prcomp(..., center = TRUE, scale. = TRUE)` and join PC1–PC5 with median spatial deltas. Generate scree plots, cumulative variance curves with a 90% threshold, and multi-panel PCA scatter plots highlighting the top 5% most disruptive words:
   - `PCA_Semantic_Spatial_Fixed.png`
   - `PCA_4_Components_Grid.png`
   - `PCA_4_Components_extreme.png`
3. **UMAP Projection:** Run `umap()` with `n_neighbors = 15` and `random_state = 42` on the embedding matrix to visualise local non-linear semantic neighbourhoods coloured by `median_spatial_delta`:
   - `UMAP_Semantic_Spatial.png`
   - `UMAP_SS_Extreme.png`

## 10. Step 3: Statistical Evaluation & Visualisation (`04_ablation_data_visualisation.R`)

Run `04_ablation_data_visualisation.R` after Step 7 completes. It reads the processed CSVs from `results/`, applies a consistent 13-category colour palette (`universal_category_colours`), and exports publication-ready figures to `figures/`:

- **Global Hurdle Evaluation:** Evaluate global reach as the percentage of pixels exceeding `noise_threshold = 0.01` and impact intensity as boxplots of active probability shifts. Combine the results with `patchwork` in `hurdle_evaluation_plot.png`.
- **Semantic Drift Distributions:** Generate density, boxplot, violin, and ranked lollipop plots comparing single-word and paired-word cosine similarities.
- **Semantic–Spatial Correlation:** Create a scatter plot and Pearson correlation test (`r`, `R^2`, and *p*-value) between `cosine_similarity` and `worst_local_drop` in `semantic_drift_scatter_1.png`.
- **Model Specificity & Local Category Impact:** Compare vector-only versus Lassa spillover-niche degradation in `model_specificity_boxplot.png`, and compare prompt-category delta distributions at ArHa sites in `local_Category_Boxplot_.png`.
- **ROC-AUC & Feature Importance:** Compute global baseline ROC-AUC and per-word AUC drops using `pROC`. Generate top-20 lollipop charts, a top-20 unique-word dumbbell chart (`Top20_unique_ROC_AUC_Dumbell.png`), and faceted ROC curve-collapse panels (`roc_category_collapse_panels.png`).
- **Ecological Calibration & Precision–Recall:** Compute the Continuous Boyce Index (`r_B`) with `ecospat::ecospat.boyce()` and export `baseline_boyce_curve.png`. Compute the Precision–Recall curve and PR-AUC using `PRROC`.
- **Word-Specific Local Variance:** Generate jitter and presence/absence boxplots for the top 20 most impactful words:
   - `jitter_local_spatial_variance.png`
   - `variance_local_delta_boxplot.png`

Account for spatial autocorrelation and use appropriate uncertainty estimates when interpreting repeated or spatially clustered observations. A large text-embedding or raster change should not be interpreted as proof of a biological mechanism without assessing stability across prompt variants, geographic regions, and repeated runs. The inputs and model may also contain geographic and taxonomic bias.

## 11. Full Methods & Results Report (`05_le_sinr_report.qmd`)

`05_le_sinr_report.qmd` is a Quarto report that documents the full R analysis, combining executable code, statistical tests, and written interpretations. It includes Spearman correlations, linear models, Wilcoxon rank-sum tests, and interpretations of ROC-AUC, the Continuous Boyce Index, and spatial-delta visualisations.

Run `02_ablation_data_engineering.R` first so that the required processed CSV files exist in `results/`:

```bash
Rscript "02_ablation_data_engineering.R"
```

The report's input and output paths are relative to the project root. The complete rendered report is available in the committed [methods and results report](./05_le_sinr_report.md). To rerun it, open `05_le_sinr_report.qmd` in RStudio and click **Render**.

Rendering produces a Markdown report containing the embedded figures and statistical summaries.
