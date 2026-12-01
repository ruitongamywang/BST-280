# BST-280 group project

# Data preparation (`01_script/00_DataPrep.Rmd`)

### Data source
Reference paper: Young et al. (2021) with Zenodo record [3960874](https://zenodo.org/records/3960874).

- The authors' files are **not** in this repo. Download and unzip them next to the repo. 

All files in `data/` were provided by the course instructors, except `data/tb_expression_log2cpm_raw.txt`, which we added from the authors' Zenodo record (3960874) for the batch check.

- `data/tb_expression_log2cpm.txt` (3,974 genes x 69 samples) is the authors' **batch-corrected** matrix. It is identical to `log2CPM.rm.batch` in Young et al. 2021 (Zenodo 3960874, `rdata/log2CPM.RData`; max difference 5e-14).
- `data/tb_expression_log2cpm_raw.txt` is the **uncorrected** matrix (`log2CPM` from the same Zenodo file), added for the batch-effect check (PCA, heatmap and clustering, raw vs. corrected).
- Both files: genes (Rv IDs) as rows, samples as columns, tab-separated. Sample metadata is in `data/tb_samples.txt`.


### Input files used
All inputs are in the repo's `data/` folder.

| File | Contents | Use |
|---|---|---|
| `data/tb_expression_log2cpm.txt` | Batch-corrected log2CPM, 3,974 genes × 69 samples (provided by instructors; identical to the authors' `log2CPM.rm.batch`) | PCA, heatmap, clustering, top 50 DE genes (limma, T4 vs T10, 48 h) |
| `data/tb_expression_log2cpm_raw.txt` | Uncorrected log2CPM, same genes and samples (added by us from Zenodo 3960874, `log2CPM`) | Raw vs. corrected batch check |
| `data/tb_samples.txt` | Sample metadata: compound (DMSO/T4/T10), time (0/12/24/48 h), experiment (exp6/8/9 = batch) | Sample labels for all plots |
| `data/tb_expression_inhibitor.txt`, `data/tb_expression_control.txt` | T4 (27) and T10 (27) subsets of the corrected matrix (provided by instructors) | Confirming T4 = active inhibitor, T10 = inactive control |

### Sample metadata
There is no separate sample sheet. The metadata is parsed from the sample names, e.g. `T10_24hr_exp8_rep2`:

| Field | Levels |
|---|---|
| treatment | DMSO, T4, T10 |
| time | 0hr, 12hr, 24hr, 48hr |
| experiment (batch) | exp6, exp8, exp9 |
| rep | rep1–rep6 |

### Design notes
- DMSO is only at 0 hr (n = 15). T4 and T10 each have 27 samples (12/24/48 hr × 3 experiments × 3 reps). Total: 69.
- There is no time-matched control, so time effects are measured against the 0 hr baseline.
- Each experiment has 6 samples per time point, except exp6, which has 3 at 0 hr.
- `log2CPM` and `log2CPM.rm.batch` have identical sample order.

### Output
A `meta` data frame (one row per sample) used by the downstream PCA and heatmap scripts.


#  Step 1: Exploratory data analysis (`01_script/01_ExploratoryDataAnalysis.Rmd`)

### Input
`log2CPM` (raw) and `log2CPM.rm.batch` (authors' batch-corrected), 3,974 genes x 69 samples,
with sample metadata parsed from sample names (see Data preparation).
T4 = active PknA/PknB inhibitor, T10 = inactive control, DMSO = 0 h baseline.

### Steps
1. **PCA** (`prcomp`, centered, unscaled) on raw and corrected data, colored by time and experiment.
2. **Batch check:** R² of experiment, time and treatment on PC1–PC5 (`lm(PC ~ label)`).
3. **Loadings:** top 15 genes for PC1/PC2; overlap of PC2's top 50 genes with the authors' top 50 DE genes at 48 h (`dge.rdata`).
4. **Heatmap:** top 500 most variable genes, row-centered, Ward.D2 row clustering (`pheatmap`).
5. **Clustering:** Ward.D2 hierarchical clustering of samples (k = 4) and k-means elbow plot on the first 10 PCs (`dendextend`, `set.seed(2807)`).

### Outputs
| File | Content |
|---|---|
| `02_figures/PCA_by_time.png`, `PCA_by_batch.png` | PCA, raw vs. corrected |
| `02_figures/heatmap_top500_raw.png`, `_corrected.png` | Top-500 gene heatmaps |
| `02_figures/dendrogram_raw_vs_corrected.png` | Ward clustering with annotation bars |
| `02_figures/PC_loadings_top15.png` | Top PC1/PC2 genes (slide format) |
| `03_results/batch_check_R2.csv` | R² of batch, time, treatment per PC |
| `03_results/top15_loadings_PC1.csv`, `_PC2.csv` | Top loading genes |
| `03_results/PC2_top50_overlap_authorsDE.csv` | PC2 genes shared with authors' DE list |