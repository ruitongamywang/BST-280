03_NetworkAnalysis
================
Amy Wang
2026-12-03

##### 0. Setup environment

Required R packages:

``` r
install.packages(c("BiocManager", "here", "tidyverse", "pheatmap", "igraph", "reticulate"))
BiocManager::install(c("SummarizedExperiment", "netZooR", "fgsea"))
```

Required input files:

- `data/tb_kinase_inhibition.rds`
- `data/tb_motif_prior.txt` (three columns: TF, gene, binding weight)
- `data/tb_ppi.txt` (three columns: TF, TF, interaction weight)
- `data/kegg_mtu.rds` (created in Step 2)
- `03_results/step2_GSEA_KEGG_by_time.csv` (created in Step 2)

``` r
library(here)
library(SummarizedExperiment)
```

    ## Warning: package 'S4Vectors' was built under R version 4.5.3

    ## Warning: package 'Biobase' was built under R version 4.5.3

``` r
library(netZooR)
```

    ## Warning: package 'netZooR' was built under R version 4.5.3

``` r
library(fgsea)
library(tidyverse)
library(pheatmap)
library(igraph)
library(reticulate)
library(limma)
library(ggrepel)
py_require(c("numpy", "pandas", "scipy", "joblib"))

fig_dir <- here("02_figures")
res_dir <- here("03_results")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

FDR_CUT <- 0.05 #false discovery rate
LFC_MIN <- 0.5 #threshold for log2FC
set.seed(280)
times <- c("12h", "24h", "48h")
conditions <- c("Control", "Inhibitor")

rds_file <- here("data", "tb_kinase_inhibition.rds")
motif_file <- here("data", "tb_motif_prior.txt")
ppi_file <- here("data", "tb_ppi.txt")
kegg_file <- here("data", "kegg_mtu.rds")
gsea_file <- file.path(res_dir, "step2_GSEA_KEGG_by_time.csv")
res_all <- read_csv(here("03_results", "step2_limma_all_genes.csv"))

save_plot <- function(p, name, width = 8, height = 5) {
  ggsave(file.path(fig_dir, paste0("step3_", name, ".png")), p,
         width = width, height = height, dpi = 300)
}
save_result <- function(x, name) {
  write_csv(x, file.path(res_dir, paste0("step3_", name, ".csv")))
}
```

##### 1. Load expression data and priors

**Note:**

- **Low-expression filtering:** No additional filtering was performed,
  as the 3,974 genes in the supplied dataset had already been filtered
  by the original authors.

- **Normalization and log transformation:** The supplied expression data
  had already been CPM-normalized, log2-transformed, and
  batch-corrected. Therefore, the preprocessed expression matrix
  (`log2cpm`) was used directly for network inference.

``` r
# Load data
se <- readRDS(rds_file)

# Extract sample metadata
meta <- as.data.frame(colData(se)) %>%
  mutate(time = paste0(time_hr, "h"))

# Extract the preprocessed, batch-corrected expression matrix.
expr_bc <- assay(se, "log2cpm")

# Read motif and ppi files
read_prior <- function(path, labels) {
  x <- read.delim(path, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE)
  names(x) <- labels
  x
}
motif <- read_prior(motif_file, c("TF", "gene", "weight"))
ppi <- read_prior(ppi_file, c("TF1", "TF2", "weight"))

# Create all six combinations of time points and treatment groups
net_grid <- expand_grid(time = times, treatment = conditions)

# Extract unique target gene IDs from the motif prior
motif_genes <- unique(motif$gene)

# Extract gene IDs from the expression matrix
expr_genes <- rownames(expr_bc)

# Identify genes present in both datasets
common_genes <- intersect(motif_genes, expr_genes)

# Ensure that the motif prior file matches the gene names in expression data
length(motif_genes)
```

    ## [1] 2501

``` r
length(expr_genes)
```

    ## [1] 3974

``` r
length(common_genes)
```

    ## [1] 2501

``` r
# Read GSEA outputs from Step 2
expression_gsea <- read_csv(gsea_file, show_col_types = FALSE) %>%
  mutate(time = as.character(time))
```

At this stage, we have obtained the batch-corrected gene expression
matrix, sample metadata, TF–gene binding prior, and TF–TF interaction
prior. We also identified the overlapping genes between the expression
data and the motif prior and defined six time-treatment combinations.
These data will be used to construct treatment- and time-specific
regulatory networks using PANDA.

##### 2. PANDA network construction: 2 treatment groups \* 3 time points

``` r
# Extract expression data for the 12h control and inhibitor groups
expr_C12 <- expr_bc[common_genes,
                   meta$time == "12h" & meta$treatment == "Control"]
expr_I12 <- expr_bc[common_genes,
                   meta$time == "12h" & meta$treatment == "Inhibitor"]

# Extract expression data for the 24h control and inhibitor groups
expr_C24 <- expr_bc[common_genes,
                   meta$time == "24h" & meta$treatment == "Control"]
expr_I24 <- expr_bc[common_genes,
                   meta$time == "24h" & meta$treatment == "Inhibitor"]

# Extract expression data for the 48h control and inhibitor groups
expr_C48 <- expr_bc[common_genes,
                   meta$time == "48h" & meta$treatment == "Control"]
expr_I48 <- expr_bc[common_genes,
                   meta$time == "48h" & meta$treatment == "Inhibitor"]

# Create a folder for PANDA input files
dir.create(here("data", "panda_inputs"),
           showWarnings = FALSE, recursive = TRUE)

# Define expression file paths
C12_file <- here("data", "panda_inputs", "expr_C12.txt")
I12_file <- here("data", "panda_inputs", "expr_I12.txt")
C24_file <- here("data", "panda_inputs", "expr_C24.txt")
I24_file <- here("data", "panda_inputs", "expr_I24.txt")
C48_file <- here("data", "panda_inputs", "expr_C48.txt")
I48_file <- here("data", "panda_inputs", "expr_I48.txt")

expr_list <- list(expr_C12, expr_I12, expr_C24, expr_I24, expr_C48, expr_I48)
file_list <- c(C12_file, I12_file, C24_file, I24_file, C48_file, I48_file)
for (i in seq_along(expr_list)) {
  write.table(expr_list[[i]], file_list[i],
              sep = "\t", quote = FALSE, col.names = FALSE)
}

# Run PANDA for the 12h inhibitor network
I12_panda_result <- pandaPy(
  expr_file = I12_file,
  motif_file = motif_file,
  ppi_file = ppi_file,
  modeProcess = "legacy",
  remove_missing = TRUE
)
```

    ## Loading motif data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading expression data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading PPI data ...
    ## Number of PPIs: 311930
    ##   Elapsed time: 0.09 sec.
    ## Remove expression not in motif:
    ##    0 rows removed from the initial 2501
    ## Remove motif not in expression data:
    ##    0 rows removed from the initial 6517
    ## Remove ppi not in motif:
    ##    311066 rows removed from the initial 311930
    ## new case
    ## Calculating coexpression network ...
    ##   Elapsed time: 0.01 sec.
    ## Creating motif network ...
    ##   Elapsed time: 0.00 sec.
    ## Creating PPI network ...
    ##   Elapsed time: 0.00 sec.
    ## legacy /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_motif_prior.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/panda_inputs/expr_I12.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_ppi.txt False True False
    ## Normalizing networks ...
    ##   Elapsed time: 0.08 sec.
    ## Saving expression matrix and normalized networks ...
    ##   Elapsed time: 0.00 sec.
    ## Running PANDA algorithm ...
    ## step: 0, hamming: 0.622974498506314
    ## step: 1, hamming: 0.29744685388962866
    ## step: 2, hamming: 0.1997472013843701
    ## step: 3, hamming: 0.15039613982644223
    ## step: 4, hamming: 0.1191014058357727
    ## step: 5, hamming: 0.0969536292634806
    ## step: 6, hamming: 0.08023805905637758
    ## step: 7, hamming: 0.06706110237495158
    ## step: 8, hamming: 0.05636700121445232
    ## step: 9, hamming: 0.04751803059811019
    ## step: 10, hamming: 0.04010454160796294
    ## step: 11, hamming: 0.033848714969286584
    ## step: 12, hamming: 0.028548471818261863
    ## step: 13, hamming: 0.024049796906390496
    ## step: 14, hamming: 0.020230718015574904
    ## step: 15, hamming: 0.01699105837841004
    ## step: 16, hamming: 0.01424668654959034
    ## step: 17, hamming: 0.011925945852263732
    ## step: 18, hamming: 0.009967196838911832
    ## step: 19, hamming: 0.008317243579297778
    ## step: 20, hamming: 0.006930138813810627
    ## step: 21, hamming: 0.005766297481801356
    ## step: 22, hamming: 0.004791598899126672
    ## step: 23, hamming: 0.003976766333143664
    ## step: 24, hamming: 0.0032967324444144823
    ## step: 25, hamming: 0.0027300888790709674
    ## step: 26, hamming: 0.0022586215329532013
    ## step: 27, hamming: 0.0018668799440832635
    ## step: 28, hamming: 0.001541792417368796
    ## step: 29, hamming: 0.0012723342599805126
    ## step: 30, hamming: 0.0010492271632145014
    ## step: 31, hamming: 0.0008646810611335063
    ## Running panda took: 1.80 seconds!

``` r
# Run PANDA for the 12h control network
C12_panda_result <- pandaPy(
  expr_file = C12_file,
  motif_file = motif_file,
  ppi_file = ppi_file,
  modeProcess = "legacy",
  remove_missing = TRUE
)
```

    ## Loading motif data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading expression data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading PPI data ...
    ## Number of PPIs: 311930
    ##   Elapsed time: 0.09 sec.
    ## Remove expression not in motif:
    ##    0 rows removed from the initial 2501
    ## Remove motif not in expression data:
    ##    0 rows removed from the initial 6517
    ## Remove ppi not in motif:
    ##    311066 rows removed from the initial 311930
    ## new case
    ## Calculating coexpression network ...
    ##   Elapsed time: 0.01 sec.
    ## Creating motif network ...
    ##   Elapsed time: 0.00 sec.
    ## Creating PPI network ...
    ##   Elapsed time: 0.00 sec.
    ## legacy /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_motif_prior.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/panda_inputs/expr_C12.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_ppi.txt False True False
    ## Normalizing networks ...
    ##   Elapsed time: 0.07 sec.
    ## Saving expression matrix and normalized networks ...
    ##   Elapsed time: 0.00 sec.
    ## Running PANDA algorithm ...
    ## step: 0, hamming: 0.6246803289826037
    ## step: 1, hamming: 0.2857693517781031
    ## step: 2, hamming: 0.18689334445632402
    ## step: 3, hamming: 0.1386952384698404
    ## step: 4, hamming: 0.10879820972356018
    ## step: 5, hamming: 0.08796949000587317
    ## step: 6, hamming: 0.07242184775706986
    ## step: 7, hamming: 0.06027983783471238
    ## step: 8, hamming: 0.050497802532193395
    ## step: 9, hamming: 0.042450412085990145
    ## step: 10, hamming: 0.03574133400613207
    ## step: 11, hamming: 0.03010220321157952
    ## step: 12, hamming: 0.025339804429378714
    ## step: 13, hamming: 0.021309244280773642
    ## step: 14, hamming: 0.017896378256578558
    ## step: 15, hamming: 0.015008074637931391
    ## step: 16, hamming: 0.012566537688533549
    ## step: 17, hamming: 0.01050592441661849
    ## step: 18, hamming: 0.00876982389768583
    ## step: 19, hamming: 0.007309858827656805
    ## step: 20, hamming: 0.006084407337820983
    ## step: 21, hamming: 0.0050576846335785046
    ## step: 22, hamming: 0.004198981308336051
    ## step: 23, hamming: 0.0034820151735229996
    ## step: 24, hamming: 0.0028843428298870604
    ## step: 25, hamming: 0.0023868564717996386
    ## step: 26, hamming: 0.001973341652932703
    ## step: 27, hamming: 0.0016300694343724066
    ## step: 28, hamming: 0.0013454488599272528
    ## step: 29, hamming: 0.0011097195166883441
    ## step: 30, hamming: 0.0009146813902894227
    ## Running panda took: 1.69 seconds!

``` r
# Access PANDA regulatory networks
I12_net <- I12_panda_result$panda
C12_net <- C12_panda_result$panda
# Access gene-level weighted indegree
I12_indegree <- I12_panda_result$indegree
C12_indegree <- C12_panda_result$indegree
# Access TF-level weighted outdegree
I12_outdegree <- I12_panda_result$outdegree
C12_outdegree <- C12_panda_result$outdegree

# Run PANDA for the 24h inhibitor network
I24_panda_result <- pandaPy(
  expr_file = I24_file,
  motif_file = motif_file,
  ppi_file = ppi_file,
  modeProcess = "legacy",
  remove_missing = TRUE
)
```

    ## Loading motif data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading expression data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading PPI data ...
    ## Number of PPIs: 311930
    ##   Elapsed time: 0.10 sec.
    ## Remove expression not in motif:
    ##    0 rows removed from the initial 2501
    ## Remove motif not in expression data:
    ##    0 rows removed from the initial 6517
    ## Remove ppi not in motif:
    ##    311066 rows removed from the initial 311930
    ## new case
    ## Calculating coexpression network ...
    ##   Elapsed time: 0.01 sec.
    ## Creating motif network ...
    ##   Elapsed time: 0.00 sec.
    ## Creating PPI network ...
    ##   Elapsed time: 0.00 sec.
    ## legacy /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_motif_prior.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/panda_inputs/expr_I24.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_ppi.txt False True False
    ## Normalizing networks ...
    ##   Elapsed time: 0.07 sec.
    ## Saving expression matrix and normalized networks ...
    ##   Elapsed time: 0.00 sec.
    ## Running PANDA algorithm ...
    ## step: 0, hamming: 0.6125759486622386
    ## step: 1, hamming: 0.2623013578281891
    ## step: 2, hamming: 0.17062139897743028
    ## step: 3, hamming: 0.126729837378669
    ## step: 4, hamming: 0.09959086132777574
    ## step: 5, hamming: 0.08064470356572247
    ## step: 6, hamming: 0.06647183076914598
    ## step: 7, hamming: 0.05537206411538456
    ## step: 8, hamming: 0.046406894776275756
    ## step: 9, hamming: 0.03901965288962616
    ## step: 10, hamming: 0.032854307635102796
    ## step: 11, hamming: 0.027668253767058528
    ## step: 12, hamming: 0.023286624693319505
    ## step: 13, hamming: 0.019577884306171793
    ## step: 14, hamming: 0.016437582309576752
    ## step: 15, hamming: 0.013780324017336108
    ## step: 16, hamming: 0.01153466105717715
    ## step: 17, hamming: 0.009639895801539839
    ## step: 18, hamming: 0.008044089630150485
    ## step: 19, hamming: 0.006702608228558705
    ## step: 20, hamming: 0.005577027939186331
    ## step: 21, hamming: 0.0046343646169978905
    ## step: 22, hamming: 0.0038462833785139873
    ## step: 23, hamming: 0.0031885428724033535
    ## step: 24, hamming: 0.0026404577294809723
    ## step: 25, hamming: 0.002184421374489783
    ## step: 26, hamming: 0.001805497430413743
    ## step: 27, hamming: 0.0014910482560266112
    ## step: 28, hamming: 0.0012304112788374356
    ## step: 29, hamming: 0.0010146133374290493
    ## step: 30, hamming: 0.000836119091792272
    ## Running panda took: 1.75 seconds!

``` r
# Run PANDA for the 24h control network
C24_panda_result <- pandaPy(
  expr_file = C24_file,
  motif_file = motif_file,
  ppi_file = ppi_file,
  modeProcess = "legacy",
  remove_missing = TRUE
)
```

    ## Loading motif data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading expression data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading PPI data ...
    ## Number of PPIs: 311930
    ##   Elapsed time: 0.10 sec.
    ## Remove expression not in motif:
    ##    0 rows removed from the initial 2501
    ## Remove motif not in expression data:
    ##    0 rows removed from the initial 6517
    ## Remove ppi not in motif:
    ##    311066 rows removed from the initial 311930
    ## new case
    ## Calculating coexpression network ...
    ##   Elapsed time: 0.01 sec.
    ## Creating motif network ...
    ##   Elapsed time: 0.00 sec.
    ## Creating PPI network ...
    ##   Elapsed time: 0.00 sec.
    ## legacy /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_motif_prior.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/panda_inputs/expr_C24.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_ppi.txt False True False
    ## Normalizing networks ...
    ##   Elapsed time: 0.08 sec.
    ## Saving expression matrix and normalized networks ...
    ##   Elapsed time: 0.00 sec.
    ## Running PANDA algorithm ...
    ## step: 0, hamming: 0.558372353483165
    ## step: 1, hamming: 0.23882284983510055
    ## step: 2, hamming: 0.15784466441411163
    ## step: 3, hamming: 0.11805578881469746
    ## step: 4, hamming: 0.09304299576721166
    ## step: 5, hamming: 0.07543081539981025
    ## step: 6, hamming: 0.06220388826332939
    ## step: 7, hamming: 0.0518272146358781
    ## step: 8, hamming: 0.04343779738597286
    ## step: 9, hamming: 0.03652054855921747
    ## step: 10, hamming: 0.030745248306444366
    ## step: 11, hamming: 0.025887014789092385
    ## step: 12, hamming: 0.02178349750709329
    ## step: 13, hamming: 0.01831087436693778
    ## step: 14, hamming: 0.015371037583580861
    ## step: 15, hamming: 0.012883775257544626
    ## step: 16, hamming: 0.01078213102094536
    ## step: 17, hamming: 0.009009230692702213
    ## step: 18, hamming: 0.007516360545825617
    ## step: 19, hamming: 0.006261667930671003
    ## step: 20, hamming: 0.005209158845940214
    ## step: 21, hamming: 0.00432787558585888
    ## step: 22, hamming: 0.0035912743431052697
    ## step: 23, hamming: 0.002976632333175707
    ## step: 24, hamming: 0.0024645702003254742
    ## step: 25, hamming: 0.0020385971384524033
    ## step: 26, hamming: 0.0016847225033113458
    ## step: 27, hamming: 0.0013911160313534135
    ## step: 28, hamming: 0.0011478005742493551
    ## step: 29, hamming: 0.0009463786146958608
    ## Running panda took: 1.67 seconds!

``` r
# Access PANDA regulatory networks
I24_net <- I24_panda_result$panda
C24_net <- C24_panda_result$panda
# Access gene-level weighted indegree
I24_indegree <- I24_panda_result$indegree
C24_indegree <- C24_panda_result$indegree
# Access TF-level weighted outdegree
I24_outdegree <- I24_panda_result$outdegree
C24_outdegree <- C24_panda_result$outdegree

# Run PANDA for the 48h inhibitor network
I48_panda_result <- pandaPy(
  expr_file = I48_file,
  motif_file = motif_file,
  ppi_file = ppi_file,
  modeProcess = "legacy",
  remove_missing = TRUE
)
```

    ## Loading motif data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading expression data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading PPI data ...
    ## Number of PPIs: 311930
    ##   Elapsed time: 0.10 sec.
    ## Remove expression not in motif:
    ##    0 rows removed from the initial 2501
    ## Remove motif not in expression data:
    ##    0 rows removed from the initial 6517
    ## Remove ppi not in motif:
    ##    311066 rows removed from the initial 311930
    ## new case
    ## Calculating coexpression network ...
    ##   Elapsed time: 0.01 sec.
    ## Creating motif network ...
    ##   Elapsed time: 0.00 sec.
    ## Creating PPI network ...
    ##   Elapsed time: 0.00 sec.
    ## legacy /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_motif_prior.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/panda_inputs/expr_I48.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_ppi.txt False True False
    ## Normalizing networks ...
    ##   Elapsed time: 0.08 sec.
    ## Saving expression matrix and normalized networks ...
    ##   Elapsed time: 0.00 sec.
    ## Running PANDA algorithm ...
    ## step: 0, hamming: 0.5810870649315351
    ## step: 1, hamming: 0.25479357178657813
    ## step: 2, hamming: 0.16809356040166282
    ## step: 3, hamming: 0.12532782692302494
    ## step: 4, hamming: 0.09847902925853808
    ## step: 5, hamming: 0.0796294812333039
    ## step: 6, hamming: 0.06550710481827561
    ## step: 7, hamming: 0.05445570712942739
    ## step: 8, hamming: 0.0455466245373111
    ## step: 9, hamming: 0.03822271649598754
    ## step: 10, hamming: 0.03212531904639538
    ## step: 11, hamming: 0.027009889274285315
    ## step: 12, hamming: 0.02269917420964649
    ## step: 13, hamming: 0.019058800867317028
    ## step: 14, hamming: 0.01598287058904978
    ## step: 15, hamming: 0.013385123471601743
    ## step: 16, hamming: 0.011193489915892226
    ## step: 17, hamming: 0.009347041736672921
    ## step: 18, hamming: 0.007793934724267724
    ## step: 19, hamming: 0.006489853625200271
    ## step: 20, hamming: 0.005396796969697066
    ## step: 21, hamming: 0.004482197423463366
    ## step: 22, hamming: 0.003718194258341159
    ## step: 23, hamming: 0.003081015963258231
    ## step: 24, hamming: 0.002550414292641191
    ## step: 25, hamming: 0.0021091842147113117
    ## step: 26, hamming: 0.0017427563198664118
    ## step: 27, hamming: 0.0014388208636001117
    ## step: 28, hamming: 0.0011870059130561954
    ## step: 29, hamming: 0.0009785912722056853
    ## Running panda took: 1.57 seconds!

``` r
# Run PANDA for the 48h control network
C48_panda_result <- pandaPy(
  expr_file = C48_file,
  motif_file = motif_file,
  ppi_file = ppi_file,
  modeProcess = "legacy",
  remove_missing = TRUE
)
```

    ## Loading motif data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading expression data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading PPI data ...
    ## Number of PPIs: 311930
    ##   Elapsed time: 0.10 sec.
    ## Remove expression not in motif:
    ##    0 rows removed from the initial 2501
    ## Remove motif not in expression data:
    ##    0 rows removed from the initial 6517
    ## Remove ppi not in motif:
    ##    311066 rows removed from the initial 311930
    ## new case
    ## Calculating coexpression network ...
    ##   Elapsed time: 0.01 sec.
    ## Creating motif network ...
    ##   Elapsed time: 0.00 sec.
    ## Creating PPI network ...
    ##   Elapsed time: 0.00 sec.
    ## legacy /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_motif_prior.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/panda_inputs/expr_C48.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_ppi.txt False True False
    ## Normalizing networks ...
    ##   Elapsed time: 0.08 sec.
    ## Saving expression matrix and normalized networks ...
    ##   Elapsed time: 0.00 sec.
    ## Running PANDA algorithm ...
    ## step: 0, hamming: 0.586913478694138
    ## step: 1, hamming: 0.26254664789393056
    ## step: 2, hamming: 0.17212550366455107
    ## step: 3, hamming: 0.12757238632806558
    ## step: 4, hamming: 0.09982013748511749
    ## step: 5, hamming: 0.0804520410848438
    ## step: 6, hamming: 0.06602497129926618
    ## step: 7, hamming: 0.05479111542962381
    ## step: 8, hamming: 0.04577225534676112
    ## step: 9, hamming: 0.038378848786230636
    ## step: 10, hamming: 0.03223674295777839
    ## step: 11, hamming: 0.027091554037284474
    ## step: 12, hamming: 0.022761011027609638
    ## step: 13, hamming: 0.019106999441065906
    ## step: 14, hamming: 0.016021346144142887
    ## step: 15, hamming: 0.0134161897581514
    ## step: 16, hamming: 0.011218716486161597
    ## step: 17, hamming: 0.009367665914586874
    ## step: 18, hamming: 0.007810920185271405
    ## step: 19, hamming: 0.006503865262828853
    ## step: 20, hamming: 0.005408362346101657
    ## step: 21, hamming: 0.004491755893099206
    ## step: 22, hamming: 0.0037261148463060183
    ## step: 23, hamming: 0.0030875823760826322
    ## step: 24, hamming: 0.0025558549641418863
    ## step: 25, hamming: 0.002113690427651233
    ## step: 26, hamming: 0.0017464839134380896
    ## step: 27, hamming: 0.0014419016024399226
    ## step: 28, hamming: 0.001189549712775598
    ## step: 29, hamming: 0.000980691103337895
    ## Running panda took: 1.67 seconds!

``` r
# Access PANDA regulatory networks
I48_net <- I48_panda_result$panda
C48_net <- C48_panda_result$panda
# Access gene-level weighted indegree
I48_indegree <- I48_panda_result$indegree
C48_indegree <- C48_panda_result$indegree
# Access TF-level weighted outdegree
I48_outdegree <- I48_panda_result$outdegree
C48_outdegree <- C48_panda_result$outdegree

#Brief check
head(I12_net)
```

    ##            TF       Gene Motif       Score
    ## 1 reg_Rv0022c tar_Rv0029     1  9.60551022
    ## 2  reg_Rv0023 tar_Rv0029     0 -0.08848722
    ## 3 reg_Rv0042c tar_Rv0029     0 -0.27403891
    ## 4 reg_Rv0043c tar_Rv0029     0  0.21050297
    ## 5 reg_Rv0047c tar_Rv0029     0 -0.37341242
    ## 6  reg_Rv0054 tar_Rv0029     0 -0.21331349

Six regulatory networks containing TF–gene edge weights, gene-level
weighted indegree, and TF-level weighted outdegree were constructed
separately for the inhibitor and control groups at 12, 24, and 48 hours,
using the same motif and PPI priors. Network inference was restricted to
the 2,501 genes shared between the expression dataset and the motif
prior (62.9% of the 3,974 expression genes) to ensure a consistent gene
list across all six networks.

##### 3. Network characterization and visualization

``` r
# Combine regulatory networks across time points and treatments
all_networks <- bind_rows(
  C12_net %>% mutate(time = "12h", treatment = "Control"),
  I12_net %>% mutate(time = "12h", treatment = "Inhibitor"),
  C24_net %>% mutate(time = "24h", treatment = "Control"),
  I24_net %>% mutate(time = "24h", treatment = "Inhibitor"),
  C48_net %>% mutate(time = "48h", treatment = "Control"),
  I48_net %>% mutate(time = "48h", treatment = "Inhibitor")
)

# Summarize network characteristics
network_summary <- all_networks %>%
  group_by(time, treatment) %>%
  summarise(
    n_TFs = n_distinct(TF),
    n_genes = n_distinct(Gene),
    n_edges = n(),
    mean_weight = mean(Score),
    median_weight = median(Score),
    sd_weight = sd(Score),
    min_weight = min(Score),
    max_weight = max(Score),
    .groups = "drop"
  )
knitr::kable(network_summary, digits = 3)
```

| time | treatment | n_TFs | n_genes | n_edges | mean_weight | median_weight | sd_weight | min_weight | max_weight |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 12h | Control | 143 | 2501 | 357643 | -0.003 | -0.151 | 1.307 | -2.371 | 41.007 |
| 12h | Inhibitor | 143 | 2501 | 357643 | -0.003 | -0.153 | 1.310 | -2.571 | 41.120 |
| 24h | Control | 143 | 2501 | 357643 | -0.005 | -0.161 | 1.300 | -2.082 | 41.419 |
| 24h | Inhibitor | 143 | 2501 | 357643 | -0.006 | -0.160 | 1.304 | -2.016 | 41.273 |
| 48h | Control | 143 | 2501 | 357643 | -0.005 | -0.156 | 1.302 | -2.024 | 40.822 |
| 48h | Inhibitor | 143 | 2501 | 357643 | -0.005 | -0.161 | 1.301 | -3.201 | 40.814 |

``` r
write_csv(network_summary,
          here("03_results", "step3_network_summary.csv"))

# Combine PANDA weighted out-degree (TFs) and in-degree (genes) across the six networks
# (pandaPy returns two columns: node name, weighted degree = sum of edge weights)
tidy_degree <- function(x, time, treatment, type) {
  x %>%
    as_tibble() %>%
    setNames(c("node", "degree")) %>%
    mutate(node = sub("^(reg_|tar_)", "", node),
           time = time, treatment = treatment, type = type)
}

degree_df <- bind_rows(
  tidy_degree(C12_outdegree, "12h", "Control", "Out-degree (TFs)"),
  tidy_degree(I12_outdegree, "12h", "Inhibitor", "Out-degree (TFs)"),
  tidy_degree(C24_outdegree, "24h", "Control", "Out-degree (TFs)"),
  tidy_degree(I24_outdegree, "24h", "Inhibitor", "Out-degree (TFs)"),
  tidy_degree(C48_outdegree, "48h", "Control", "Out-degree (TFs)"),
  tidy_degree(I48_outdegree, "48h", "Inhibitor", "Out-degree (TFs)"),
  tidy_degree(C12_indegree, "12h", "Control", "In-degree (genes)"),
  tidy_degree(I12_indegree, "12h", "Inhibitor", "In-degree (genes)"),
  tidy_degree(C24_indegree, "24h", "Control", "In-degree (genes)"),
  tidy_degree(I24_indegree, "24h", "Inhibitor", "In-degree (genes)"),
  tidy_degree(C48_indegree, "48h", "Control", "In-degree (genes)"),
  tidy_degree(I48_indegree, "48h", "Inhibitor", "In-degree (genes)")
)

# Distribution of weighted degree in each network
p_degree <- ggplot(degree_df, aes(time, 
                                  degree, 
                                  fill = treatment)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~ type, scales = "free_y") +
  scale_fill_manual(values = c(Control = "steelblue", 
                               Inhibitor = "firebrick")) +
  labs(title = "Weighted degree distributions of the six PANDA networks",
       x = NULL, y = "Weighted degree (sum of edge weights)", fill = NULL) +
  theme_bw()
p_degree
```

![](03_NetworkAnalysis_files/figure-gfm/panda%20description-1.png)<!-- -->

``` r
ggsave(here("02_figures", "step3_network_degree.png"), p_degree,
       width = 8, 
       height = 4, 
       dpi = 300)

# Network visualization
TOP_TF <- 5L # maximum candidate TFs per time
TOP_TARGETS <- 10L # maximum candidate targets per TF
all_networks_plot <- all_networks %>%
  mutate(
    TF = sub("^reg_", "", TF),
    Gene = sub("^tar_", "", Gene)
  )

# Select the top 5 TFs by weighted outdegree in each network
top_TFs <- all_networks_plot %>%
  group_by(time, treatment, TF) %>%
  summarise(outdegree = sum(Score), .groups = "drop") %>%
  group_by(time, treatment) %>%
  slice_max(outdegree, n = TOP_TF, with_ties = FALSE) %>%
  ungroup()

# For each selected TF, keep the top 10 positive target genes
top_edges <- all_networks_plot %>%
  semi_join(top_TFs, by = c("time", "treatment", "TF")) %>%
  filter(Score > 0) %>%
  group_by(time, treatment, TF) %>%
  slice_max(Score, n = TOP_TARGETS, with_ties = FALSE) %>%
  ungroup()

# Common edge width scaling across all six panels
max_weight <- max(top_edges$Score, na.rm = TRUE)

par(mfrow = c(1, 1), mar = c(2, 2, 3, 2))

# Generate and save network plots separately as JPEG files
for (trt in conditions) {
  for (tp in times) {
    edges <- top_edges %>%
      filter(time == tp, treatment == trt) %>%
      transmute(
        from = paste0("TF:", TF),
        to = paste0("Gene:", Gene),
        weight = Score
      )
    g <- graph_from_data_frame(edges, directed = TRUE)
    V(g)$type <- startsWith(V(g)$name, "TF:")
    V(g)$color <- ifelse(
      V(g)$type, "purple3", "lightblue"
    )
    V(g)$label <- sub(
      "^(TF:|Gene:)(reg_|tar_)?", "", V(g)$name
    )
    set.seed(280)
    network_layout <- layout_with_fr(
      g, weights = NA, niter = 2000
    )
    jpeg(
      filename = file.path(fig_dir,
                           paste0("step3_network_", tp, "_", trt, ".jpg")),
      width = 2400,
      height = 2000,
      res = 300,
      quality = 100
    )
    par(mfrow = c(1, 1), mar = c(2, 2, 3, 2))
    plot(
      g,
      layout = network_layout,
      vertex.size = ifelse(V(g)$type, 12, 4),
      vertex.label.cex = ifelse(V(g)$type, 0.9, 0.7),
      vertex.label.color = "black",
      vertex.label.dist = ifelse(V(g)$type, 0, 1.5),
      vertex.shape = ifelse(
        V(g)$type, "square", "circle"
      ),
      vertex.frame.color = NA,
      edge.color = adjustcolor("grey50", alpha.f = 0.5),
      edge.width = 0.5 + 2 * E(g)$weight / max_weight,
      edge.arrow.size = 0.15,
      margin = 0.15,
      main = paste(tp, trt, "- Top 5 TFs and their top 10 targets")
    )

    legend(
      "topleft",
      legend = c("Transcription factor", "Target gene"),
      col = c("purple3", "lightblue"),
      pch = c(15, 19),
      bty = "n",
      cex = 0.8
    )
    dev.off()
  }
}
network_files <- file.path("..", "02_figures",
                           paste0("step3_network_",
                                  rep(times, each = 2), "_",
                                  rep(conditions, times = 3), ".jpg"))
knitr::include_graphics(network_files)
```

<img src="../02_figures/step3_network_12h_Control.jpg" width="768" /><img src="../02_figures/step3_network_12h_Inhibitor.jpg" width="768" /><img src="../02_figures/step3_network_24h_Control.jpg" width="768" /><img src="../02_figures/step3_network_24h_Inhibitor.jpg" width="768" /><img src="../02_figures/step3_network_48h_Control.jpg" width="768" /><img src="../02_figures/step3_network_48h_Inhibitor.jpg" width="768" />
All six inferred PANDA regulatory networks contained 143 TFs, 2,501
target genes, and 357,643 TF–gene edges. The overall distributions of
edge weights were similar across treatment groups and time points. The
same five TFs (Rv0081, Rv0678, Rv0047c, Rv1353c, and Rv0967)
consistently ranked highest in weighted outdegree across all six
networks. However, their top ten target genes varied across treatment
groups and time points. Note: For visualization purposes, we only
selected the five TFs with the highest outdegree from each network. For
each selected TF, we only displayed the ten target genes with the
highest positive edge weights. Node sizes and positions are for
visualization purposes only and do not reflect regulatory importance or
biological proximity.

##### 4. Differential TF activity and TF-specific target gene sets

The six condition-level PANDA networks give one value per edge per
condition, so a Control-vs-Inhibitor difference has no sample-level
variance and no p-value. Here, we use LIONESS, which estimates one
network per sample from a PANDA model built on all samples. Summing each
sample network over target genes gives a TF targeting score (weighted
out-degree) per TF per sample, and summing over TFs gives a gene
targeting score (weighted in-degree) per gene per sample. We then tested
the scores with limma using the same time-by-treatment design as the
expression analysis in Step 2.

``` r
# One expression file containing all samples.
# Keep only the six groups being compared (drop DMSO_0h baseline)
keep <- meta$time %in% times & meta$treatment %in% conditions
all_file <- here("data", "panda_inputs", "expr_all.txt")
write.table(expr_bc[common_genes, keep], all_file,
            sep = "\t", quote = FALSE, col.names = FALSE)

sample_info <- meta[keep, ] %>%
  mutate(sample = colnames(expr_bc)[keep],
         group = factor(paste(treatment, time, sep = "_")))

# LIONESS single-sample networks
lioness_rds <- file.path(res_dir, "step3_lioness_all_samples.rds")
  lion <- lionessPy(
    expr_file = all_file,
    motif_file = motif_file,
    ppi_file = ppi_file,
    modeProcess = "legacy",
    remove_missing = TRUE,
    save_tmp = FALSE
  )
```

    ## Loading motif data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading expression data ...
    ##   Elapsed time: 0.00 sec.
    ## Loading PPI data ...
    ## Number of PPIs: 311930
    ##   Elapsed time: 0.10 sec.
    ## Remove expression not in motif:
    ##    0 rows removed from the initial 2501
    ## Remove motif not in expression data:
    ##    0 rows removed from the initial 6517
    ## Remove ppi not in motif:
    ##    311066 rows removed from the initial 311930
    ## new case
    ## Calculating coexpression network ...
    ##   Elapsed time: 0.01 sec.
    ## Creating motif network ...
    ##   Elapsed time: 0.00 sec.
    ## Creating PPI network ...
    ##   Elapsed time: 0.00 sec.
    ## legacy /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_motif_prior.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/panda_inputs/expr_all.txt /Users/amywang/Library/CloudStorage/OneDrive-HarvardUniversity/Desktop/2026 Fall/BST 280/BST-280/data/tb_ppi.txt False True True
    ## Normalizing networks ...
    ##   Elapsed time: 0.07 sec.
    ## Running PANDA algorithm ...
    ## step: 0, hamming: 0.5697740057609898
    ## step: 1, hamming: 0.25846582123175493
    ## step: 2, hamming: 0.17257438442654868
    ## step: 3, hamming: 0.12915182383621704
    ## step: 4, hamming: 0.10170813429568638
    ## step: 5, hamming: 0.08238169521076424
    ## step: 6, hamming: 0.0678816811910676
    ## step: 7, hamming: 0.05651995153069447
    ## step: 8, hamming: 0.04734842230593568
    ## step: 9, hamming: 0.03979670021205104
    ## step: 10, hamming: 0.033498817994721146
    ## step: 11, hamming: 0.028205230217716735
    ## step: 12, hamming: 0.02373601087635955
    ## step: 13, hamming: 0.019954644162238185
    ## step: 14, hamming: 0.0167537525020844
    ## step: 15, hamming: 0.014045829731100933
    ## step: 16, hamming: 0.011757667064679175
    ## step: 17, hamming: 0.009827164902335678
    ## step: 18, hamming: 0.008201198574003404
    ## step: 19, hamming: 0.006834247211944809
    ## step: 20, hamming: 0.005687186876569678
    ## step: 21, hamming: 0.004726441263315916
    ## step: 22, hamming: 0.0039231415121009465
    ## step: 23, hamming: 0.0032526047667631288
    ## step: 24, hamming: 0.0026937820399341194
    ## step: 25, hamming: 0.002228756318178869
    ## step: 26, hamming: 0.0018423149013540425
    ## step: 27, hamming: 0.0015215888836987274
    ## step: 28, hamming: 0.0012557185488997072
    ## step: 29, hamming: 0.0010355630326873428
    ## step: 30, hamming: 0.0008534453742602431
    ## Running panda took: 1.70 seconds!

    ## Loading input data ...
    ##   Elapsed time: 0.00 sec.
    ## Number of total samples: 54
    ## Number of computed samples: 54
    ## Number of parallel cores: 1
    ## Running LIONESS for sample 1:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5696614003485984
    ## step: 1, hamming: 0.25824438721923076
    ## step: 2, hamming: 0.17239514089003669
    ## step: 3, hamming: 0.12900970956210003
    ## step: 4, hamming: 0.10159253277854279
    ## step: 5, hamming: 0.0822861485664378
    ## step: 6, hamming: 0.06780136497158104
    ## step: 7, hamming: 0.05645199672299787
    ## step: 8, hamming: 0.047290867085794906
    ## step: 9, hamming: 0.039748135154860705
    ## step: 10, hamming: 0.03345741930172327
    ## step: 11, hamming: 0.028169974894000818
    ## step: 12, hamming: 0.023706009385921874
    ## step: 13, hamming: 0.019929232232855514
    ## step: 14, hamming: 0.016732225945700965
    ## step: 15, hamming: 0.014027639245474757
    ## step: 16, hamming: 0.011742294498809796
    ## step: 17, hamming: 0.009814215451719576
    ## step: 18, hamming: 0.008190312048913536
    ## step: 19, hamming: 0.006825107814892655
    ## step: 20, hamming: 0.0056795360135943945
    ## step: 21, hamming: 0.004720038196446369
    ## step: 22, hamming: 0.003917790004129015
    ## step: 23, hamming: 0.0032481436762048866
    ## step: 24, hamming: 0.002690066746672511
    ## step: 25, hamming: 0.0022256651306947553
    ## step: 26, hamming: 0.0018397448583912504
    ## step: 27, hamming: 0.0015194550370880222
    ## step: 28, hamming: 0.001253949611543639
    ## step: 29, hamming: 0.0010340978439721984
    ## step: 30, hamming: 0.0008522328683406309
    ##   Elapsed time: 1.62 sec.
    ## Running LIONESS for sample 2:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5697384885308464
    ## step: 1, hamming: 0.2581653745699094
    ## step: 2, hamming: 0.17232170863567833
    ## step: 3, hamming: 0.12895347726637035
    ## step: 4, hamming: 0.10155009389568405
    ## step: 5, hamming: 0.08225380574228522
    ## step: 6, hamming: 0.06777672151994009
    ## step: 7, hamming: 0.05643295283654663
    ## step: 8, hamming: 0.04727581626485745
    ## step: 9, hamming: 0.039736193108962536
    ## step: 10, hamming: 0.033448009405194885
    ## step: 11, hamming: 0.02816253534546263
    ## step: 12, hamming: 0.023700140412605947
    ## step: 13, hamming: 0.01992452512145762
    ## step: 14, hamming: 0.01672848471663984
    ## step: 15, hamming: 0.01402462408268804
    ## step: 16, hamming: 0.011739856242066481
    ## step: 17, hamming: 0.009812230913109598
    ## step: 18, hamming: 0.008188695574007334
    ## step: 19, hamming: 0.006823788650084081
    ## step: 20, hamming: 0.005678458563460966
    ## step: 21, hamming: 0.00471915275357119
    ## step: 22, hamming: 0.003917064936299701
    ## step: 23, hamming: 0.0032475477541632656
    ## step: 24, hamming: 0.0026895790822382107
    ## step: 25, hamming: 0.0022252640515251
    ## step: 26, hamming: 0.0018394173943427456
    ## step: 27, hamming: 0.0015191867370953865
    ## step: 28, hamming: 0.0012537290050550116
    ## step: 29, hamming: 0.001033916478457328
    ## step: 30, hamming: 0.0008520841263956783
    ##   Elapsed time: 1.71 sec.
    ## Running LIONESS for sample 3:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.569619434894771
    ## step: 1, hamming: 0.25824012316633566
    ## step: 2, hamming: 0.17239864256690413
    ## step: 3, hamming: 0.12901362542408665
    ## step: 4, hamming: 0.10159661393374872
    ## step: 5, hamming: 0.08228879207120766
    ## step: 6, hamming: 0.06780302265008858
    ## step: 7, hamming: 0.056452801372461406
    ## step: 8, hamming: 0.047291072217391726
    ## step: 9, hamming: 0.03974765180730698
    ## step: 10, hamming: 0.03345666174000934
    ## step: 11, hamming: 0.02816924785116143
    ## step: 12, hamming: 0.023705234186418785
    ## step: 13, hamming: 0.019928392272103208
    ## step: 14, hamming: 0.016731399016906436
    ## step: 15, hamming: 0.014026863953325796
    ## step: 16, hamming: 0.011741606195150687
    ## step: 17, hamming: 0.00981361329621415
    ## step: 18, hamming: 0.008189779506786414
    ## step: 19, hamming: 0.0068246530804568755
    ## step: 20, hamming: 0.005679144650591175
    ## step: 21, hamming: 0.004719697714572842
    ## step: 22, hamming: 0.003917497055257242
    ## step: 23, hamming: 0.003247896068574304
    ## step: 24, hamming: 0.002689859768033579
    ## step: 25, hamming: 0.0022254907587377993
    ## step: 26, hamming: 0.001839600223137968
    ## step: 27, hamming: 0.0015193348742475123
    ## step: 28, hamming: 0.0012538493893065536
    ## step: 29, hamming: 0.0010340145841413806
    ## step: 30, hamming: 0.0008521639904440713
    ##   Elapsed time: 1.74 sec.
    ## Running LIONESS for sample 4:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5707447367648514
    ## step: 1, hamming: 0.25965807894738774
    ## step: 2, hamming: 0.17361544669975074
    ## step: 3, hamming: 0.1300052530592733
    ## step: 4, hamming: 0.10240541711614526
    ## step: 5, hamming: 0.08295630968369412
    ## step: 6, hamming: 0.06835810820662978
    ## step: 7, hamming: 0.05691514213188262
    ## step: 8, hamming: 0.047678531407454705
    ## step: 9, hamming: 0.04007372127020602
    ## step: 10, hamming: 0.03373208119434967
    ## step: 11, hamming: 0.028401720823731515
    ## step: 12, hamming: 0.02390175217935206
    ## step: 13, hamming: 0.02009441836526455
    ## step: 14, hamming: 0.016871590941011327
    ## step: 15, hamming: 0.014145038353561606
    ## step: 16, hamming: 0.011841021022011395
    ## step: 17, hamming: 0.009897064679850518
    ## step: 18, hamming: 0.008259748205997317
    ## step: 19, hamming: 0.006883244455704343
    ## step: 20, hamming: 0.005728142362282592
    ## step: 21, hamming: 0.004760609297365348
    ## step: 22, hamming: 0.003951614193721547
    ## step: 23, hamming: 0.003276307472886428
    ## step: 24, hamming: 0.002713490312989689
    ## step: 25, hamming: 0.002245122186596492
    ## step: 26, hamming: 0.0018558877150851015
    ## step: 27, hamming: 0.0015328325944965753
    ## step: 28, hamming: 0.0012650244348748315
    ## step: 29, hamming: 0.0010432578011120798
    ## step: 30, hamming: 0.0008598026172804348
    ##   Elapsed time: 1.69 sec.
    ## Running LIONESS for sample 5:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5708370127874149
    ## step: 1, hamming: 0.2591493785180246
    ## step: 2, hamming: 0.1731348872339863
    ## step: 3, hamming: 0.129622954913529
    ## step: 4, hamming: 0.10211110894289685
    ## step: 5, hamming: 0.08273171692629812
    ## step: 6, hamming: 0.06818658906475604
    ## step: 7, hamming: 0.05678393401567492
    ## step: 8, hamming: 0.04757656108300265
    ## step: 9, hamming: 0.03999453885010938
    ## step: 10, hamming: 0.03367021900522725
    ## step: 11, hamming: 0.02835340289519859
    ## step: 12, hamming: 0.023863555370674288
    ## step: 13, hamming: 0.020064057353914862
    ## step: 14, hamming: 0.016847308573722578
    ## step: 15, hamming: 0.014125557994199343
    ## step: 16, hamming: 0.01182537363019915
    ## step: 17, hamming: 0.009884440146421874
    ## step: 18, hamming: 0.00824951654271556
    ## step: 19, hamming: 0.006874910017634696
    ## step: 20, hamming: 0.0057213575442718045
    ## step: 21, hamming: 0.004755081261910869
    ## step: 22, hamming: 0.0039471051481213045
    ## step: 23, hamming: 0.0032726278146971194
    ## step: 24, hamming: 0.002710485051341909
    ## step: 25, hamming: 0.0022426639990689137
    ## step: 26, hamming: 0.001853877963205225
    ## step: 27, hamming: 0.001531189566748352
    ## step: 28, hamming: 0.0012636798016324934
    ## step: 29, hamming: 0.001042156877619564
    ## step: 30, hamming: 0.0008589009037599586
    ##   Elapsed time: 1.74 sec.
    ## Running LIONESS for sample 6:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5710117965996188
    ## step: 1, hamming: 0.25916153830095173
    ## step: 2, hamming: 0.17303569653644765
    ## step: 3, hamming: 0.12950633816932494
    ## step: 4, hamming: 0.10199765322703228
    ## step: 5, hamming: 0.08262769753730677
    ## step: 6, hamming: 0.06809436622803156
    ## step: 7, hamming: 0.05670479773222861
    ## step: 8, hamming: 0.04750951727427538
    ## step: 9, hamming: 0.03993749503020286
    ## step: 10, hamming: 0.03362130774827839
    ## step: 11, hamming: 0.02831154034607331
    ## step: 12, hamming: 0.0238279126111164
    ## step: 13, hamming: 0.02003378972753108
    ## step: 14, hamming: 0.016821771382538635
    ## step: 15, hamming: 0.014104007557927522
    ## step: 16, hamming: 0.01180724996151272
    ## step: 17, hamming: 0.009869190657898949
    ## step: 18, hamming: 0.008236722798243088
    ## step: 19, hamming: 0.006864210544603657
    ## step: 20, hamming: 0.005712417853288711
    ## step: 21, hamming: 0.004747619409399916
    ## step: 22, hamming: 0.003940875064593214
    ## step: 23, hamming: 0.0032674336617520587
    ## step: 24, hamming: 0.0027061625955114355
    ## step: 25, hamming: 0.002239071600593774
    ## step: 26, hamming: 0.0018508961889958304
    ## step: 27, hamming: 0.001528717866768336
    ## step: 28, hamming: 0.001261632657988104
    ## step: 29, hamming: 0.0010404634620881723
    ## step: 30, hamming: 0.0008575006992544599
    ##   Elapsed time: 1.77 sec.
    ## Running LIONESS for sample 7:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.571874932391394
    ## step: 1, hamming: 0.2623101649823772
    ## step: 2, hamming: 0.17528170693871858
    ## step: 3, hamming: 0.1311124095490086
    ## step: 4, hamming: 0.10318819822117038
    ## step: 5, hamming: 0.08353434647266916
    ## step: 6, hamming: 0.06879745528693935
    ## step: 7, hamming: 0.05725831926922507
    ## step: 8, hamming: 0.04795384551274488
    ## step: 9, hamming: 0.04029677225595769
    ## step: 10, hamming: 0.03391389933127379
    ## step: 11, hamming: 0.028551157142056326
    ## step: 12, hamming: 0.024024701151539603
    ## step: 13, hamming: 0.020195987044293134
    ## step: 14, hamming: 0.016955798836614494
    ## step: 15, hamming: 0.014214958533474849
    ## step: 16, hamming: 0.01189914876472213
    ## step: 17, hamming: 0.009945380731294858
    ## step: 18, hamming: 0.008299872580845915
    ## step: 19, hamming: 0.00691654419303666
    ## step: 20, hamming: 0.005755777954410848
    ## step: 21, hamming: 0.0047835335343541265
    ## step: 22, hamming: 0.003970612823769852
    ## step: 23, hamming: 0.0032920451341224926
    ## step: 24, hamming: 0.002726521128136048
    ## step: 25, hamming: 0.0022559004263456614
    ## step: 26, hamming: 0.0018647969473832577
    ## step: 27, hamming: 0.0015401921794431766
    ## step: 28, hamming: 0.0012710994168489537
    ## step: 29, hamming: 0.001048269667105957
    ## step: 30, hamming: 0.0008639352837845825
    ##   Elapsed time: 1.67 sec.
    ## Running LIONESS for sample 8:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5713763968923744
    ## step: 1, hamming: 0.2609952118560257
    ## step: 2, hamming: 0.1743328374366025
    ## step: 3, hamming: 0.13043763405321265
    ## step: 4, hamming: 0.10269247703546694
    ## step: 5, hamming: 0.08315861099743066
    ## step: 6, hamming: 0.06850957076184672
    ## step: 7, hamming: 0.05703389628603811
    ## step: 8, hamming: 0.04777431915725019
    ## step: 9, hamming: 0.04015350352735886
    ## step: 10, hamming: 0.033799245592199476
    ## step: 11, hamming: 0.02845880285727489
    ## step: 12, hamming: 0.02394995271710809
    ## step: 13, hamming: 0.020135039778424582
    ## step: 14, hamming: 0.016905897242453786
    ## step: 15, hamming: 0.014174080987564591
    ## step: 16, hamming: 0.01186563938377334
    ## step: 17, hamming: 0.009917889752506523
    ## step: 18, hamming: 0.008277314092686654
    ## step: 19, hamming: 0.006898014029137886
    ## step: 20, hamming: 0.0057405313369190405
    ## step: 21, hamming: 0.004770997611780147
    ## step: 22, hamming: 0.003960300992740751
    ## step: 23, hamming: 0.003283561206013906
    ## step: 24, hamming: 0.002719537442998635
    ## step: 25, hamming: 0.0022501540511250273
    ## step: 26, hamming: 0.0018600707799660296
    ## step: 27, hamming: 0.0015363062452502985
    ## step: 28, hamming: 0.001267905799779763
    ## step: 29, hamming: 0.0010456443133785617
    ## step: 30, hamming: 0.0008617768918155288
    ##   Elapsed time: 1.62 sec.
    ## Running LIONESS for sample 9:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5687506215927137
    ## step: 1, hamming: 0.2577757605995023
    ## step: 2, hamming: 0.17214043147579255
    ## step: 3, hamming: 0.12883884193868012
    ## step: 4, hamming: 0.10146379389502816
    ## step: 5, hamming: 0.08218284704201205
    ## step: 6, hamming: 0.06771631051819989
    ## step: 7, hamming: 0.056379427288293336
    ## step: 8, hamming: 0.04722800273112629
    ## step: 9, hamming: 0.03969365966958345
    ## step: 10, hamming: 0.03341042296375203
    ## step: 11, hamming: 0.02812930708565682
    ## step: 12, hamming: 0.023671025761957835
    ## step: 13, hamming: 0.019899182633606707
    ## step: 14, hamming: 0.01670650051986521
    ## step: 15, hamming: 0.014005756039382918
    ## step: 16, hamming: 0.011723751298830026
    ## step: 17, hamming: 0.009798514757409633
    ## step: 18, hamming: 0.008177034114412354
    ## step: 19, hamming: 0.006813906438638153
    ## step: 20, hamming: 0.0056701293357273716
    ## step: 21, hamming: 0.004712144803866307
    ## step: 22, hamming: 0.003911188160887604
    ## step: 23, hamming: 0.003242635155214199
    ## step: 24, hamming: 0.002685481899944019
    ## step: 25, hamming: 0.002221854941192117
    ## step: 26, hamming: 0.001836582702042973
    ## step: 27, hamming: 0.0015168344839381351
    ## step: 28, hamming: 0.0012517797262404549
    ## step: 29, hamming: 0.0010323026927444555
    ## step: 30, hamming: 0.0008507491735532667
    ##   Elapsed time: 1.65 sec.
    ## Running LIONESS for sample 10:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.570052190890815
    ## step: 1, hamming: 0.25865751368784545
    ## step: 2, hamming: 0.17268246434337148
    ## step: 3, hamming: 0.1292216522240325
    ## step: 4, hamming: 0.10175733885167537
    ## step: 5, hamming: 0.08241765172945047
    ## step: 6, hamming: 0.06790875067652638
    ## step: 7, hamming: 0.056540900147948776
    ## step: 8, hamming: 0.04736509089470381
    ## step: 9, hamming: 0.03981006969779281
    ## step: 10, hamming: 0.03350953984014966
    ## step: 11, hamming: 0.02821400469261514
    ## step: 12, hamming: 0.02374321496243317
    ## step: 13, hamming: 0.019960572327368295
    ## step: 14, hamming: 0.016758677759438324
    ## step: 15, hamming: 0.014049912678509779
    ## step: 16, hamming: 0.011761036058307502
    ## step: 17, hamming: 0.009829949355513349
    ## step: 18, hamming: 0.00820351254428989
    ## step: 19, hamming: 0.0068361671412189755
    ## step: 20, hamming: 0.00568878335545512
    ## step: 21, hamming: 0.004727758691970735
    ## step: 22, hamming: 0.003924227801270982
    ## step: 23, hamming: 0.003253506316817169
    ## step: 24, hamming: 0.0026945319048436206
    ## step: 25, hamming: 0.00222937581245438
    ## step: 26, hamming: 0.001842826207916231
    ## step: 27, hamming: 0.0015220122111371148
    ## step: 28, hamming: 0.0012560687205563747
    ## step: 29, hamming: 0.0010358525286597437
    ## step: 30, hamming: 0.0008536844274485524
    ##   Elapsed time: 1.64 sec.
    ## Running LIONESS for sample 11:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5695298007820496
    ## step: 1, hamming: 0.2580703535102666
    ## step: 2, hamming: 0.17226156816400115
    ## step: 3, hamming: 0.1289048958496727
    ## step: 4, hamming: 0.10150909333624344
    ## step: 5, hamming: 0.08221691364389992
    ## step: 6, hamming: 0.06774349252060742
    ## step: 7, hamming: 0.0564027222336544
    ## step: 8, hamming: 0.047248603623897885
    ## step: 9, hamming: 0.03971187934337658
    ## step: 10, hamming: 0.033426311635715265
    ## step: 11, hamming: 0.02814349694598311
    ## step: 12, hamming: 0.023683411534405095
    ## step: 13, hamming: 0.019909864244828046
    ## step: 14, hamming: 0.01671567241569275
    ## step: 15, hamming: 0.014013557176102313
    ## step: 16, hamming: 0.01173036617676294
    ## step: 17, hamming: 0.009804133463147622
    ## step: 18, hamming: 0.008181807617638688
    ## step: 19, hamming: 0.006817962629773875
    ## step: 20, hamming: 0.0056735456887381545
    ## step: 21, hamming: 0.004715021755607666
    ## step: 22, hamming: 0.0039135955526858205
    ## step: 23, hamming: 0.0032446454993617
    ## step: 24, hamming: 0.0026871564193749783
    ## step: 25, hamming: 0.002223246433483959
    ## step: 26, hamming: 0.0018377386301868927
    ## step: 27, hamming: 0.00151779358630208
    ## step: 28, hamming: 0.001252574000535227
    ## step: 29, hamming: 0.0010329597183435341
    ## step: 30, hamming: 0.0008512926365558805
    ##   Elapsed time: 1.65 sec.
    ## Running LIONESS for sample 12:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5699842094208125
    ## step: 1, hamming: 0.2583181486113442
    ## step: 2, hamming: 0.17243563999733397
    ## step: 3, hamming: 0.12904300089782594
    ## step: 4, hamming: 0.10162344848937939
    ## step: 5, hamming: 0.08231454728584217
    ## step: 6, hamming: 0.06782782798825558
    ## step: 7, hamming: 0.05647577136024206
    ## step: 8, hamming: 0.04731224283329612
    ## step: 9, hamming: 0.03976688369664326
    ## step: 10, hamming: 0.033473932662593645
    ## step: 11, hamming: 0.028184553940548314
    ## step: 12, hamming: 0.023718704054809508
    ## step: 13, hamming: 0.01994016874248183
    ## step: 14, hamming: 0.016741634241705158
    ## step: 15, hamming: 0.014035670860491399
    ## step: 16, hamming: 0.011749159543903166
    ## step: 17, hamming: 0.009820068256659674
    ## step: 18, hamming: 0.008195284044967907
    ## step: 19, hamming: 0.006829313578154912
    ## step: 20, hamming: 0.005683080121338027
    ## step: 21, hamming: 0.004723013168506975
    ## step: 22, hamming: 0.003920280023042663
    ## step: 23, hamming: 0.0032502282614776247
    ## step: 24, hamming: 0.0026918102543056605
    ## step: 25, hamming: 0.0022271192068004184
    ## step: 26, hamming: 0.0018409572952746672
    ## step: 27, hamming: 0.0015204657465663278
    ## step: 28, hamming: 0.0012547894873770511
    ## step: 29, hamming: 0.0010347949227450073
    ## step: 30, hamming: 0.0008528109082611366
    ##   Elapsed time: 1.69 sec.
    ## Running LIONESS for sample 13:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5704806302449499
    ## step: 1, hamming: 0.2581468856053281
    ## step: 2, hamming: 0.17229834626385204
    ## step: 3, hamming: 0.12895368806233173
    ## step: 4, hamming: 0.10156970325798542
    ## step: 5, hamming: 0.08228441571246674
    ## step: 6, hamming: 0.06781312455556872
    ## step: 7, hamming: 0.056471871097957364
    ## step: 8, hamming: 0.04731412508969465
    ## step: 9, hamming: 0.03977188533622556
    ## step: 10, hamming: 0.03348084383133827
    ## step: 11, hamming: 0.028192409756484745
    ## step: 12, hamming: 0.023726685770489708
    ## step: 13, hamming: 0.019947996024479348
    ## step: 14, hamming: 0.01674911755797458
    ## step: 15, hamming: 0.01404255784685792
    ## step: 16, hamming: 0.011755394021824373
    ## step: 17, hamming: 0.009825544987538829
    ## step: 18, hamming: 0.008200061441280326
    ## step: 19, hamming: 0.006833443978421592
    ## step: 20, hamming: 0.005686631190331973
    ## step: 21, hamming: 0.004726053241024592
    ## step: 22, hamming: 0.003922876335125598
    ## step: 23, hamming: 0.003252431055977932
    ## step: 24, hamming: 0.0026936710292462286
    ## step: 25, hamming: 0.00222868571983269
    ## step: 26, hamming: 0.0018422732917534406
    ## step: 27, hamming: 0.0015215662672619762
    ## step: 28, hamming: 0.001255707761613972
    ## step: 29, hamming: 0.0010355595141946004
    ## step: 30, hamming: 0.0008534465131953105
    ##   Elapsed time: 1.63 sec.
    ## Running LIONESS for sample 14:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5700862189177998
    ## step: 1, hamming: 0.2580962413494014
    ## step: 2, hamming: 0.17224933264985814
    ## step: 3, hamming: 0.1288908838055091
    ## step: 4, hamming: 0.10150089664953985
    ## step: 5, hamming: 0.08221697790047924
    ## step: 6, hamming: 0.06774829270256646
    ## step: 7, hamming: 0.05641042285673837
    ## step: 8, hamming: 0.0472577388655204
    ## step: 9, hamming: 0.0397210980918028
    ## step: 10, hamming: 0.03343567161592222
    ## step: 11, hamming: 0.028152200315667775
    ## step: 12, hamming: 0.023691356037779176
    ## step: 13, hamming: 0.019917032557199326
    ## step: 14, hamming: 0.016722087894176854
    ## step: 15, hamming: 0.014019250257139872
    ## step: 16, hamming: 0.011735438460232662
    ## step: 17, hamming: 0.009808539638816456
    ## step: 18, hamming: 0.008185582723433888
    ## step: 19, hamming: 0.00682117370462454
    ## step: 20, hamming: 0.0056762780918887335
    ## step: 21, hamming: 0.004717326645802517
    ## step: 22, hamming: 0.0039155330161784515
    ## step: 23, hamming: 0.0032462717474436016
    ## step: 24, hamming: 0.002688521989987668
    ## step: 25, hamming: 0.0022243895890622666
    ## step: 26, hamming: 0.0018386940626227435
    ## step: 27, hamming: 0.0015185898136586503
    ## step: 28, hamming: 0.001253236932972667
    ## step: 29, hamming: 0.0010335107643930233
    ## step: 30, hamming: 0.0008517496043613899
    ##   Elapsed time: 1.62 sec.
    ## Running LIONESS for sample 15:
    ## Computing coexpression network:
    ##   Elapsed time: 0.02 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5691250701769948
    ## step: 1, hamming: 0.2577316308442754
    ## step: 2, hamming: 0.17205867929510205
    ## step: 3, hamming: 0.1287581835655964
    ## step: 4, hamming: 0.1013950616317276
    ## step: 5, hamming: 0.08212631254181586
    ## step: 6, hamming: 0.06766905565283118
    ## step: 7, hamming: 0.056341481880141576
    ## step: 8, hamming: 0.047196697613135795
    ## step: 9, hamming: 0.0396676869490572
    ## step: 10, hamming: 0.033388784765165005
    ## step: 11, hamming: 0.028111180363406957
    ## step: 12, hamming: 0.023655704010383447
    ## step: 13, hamming: 0.01988633221232042
    ## step: 14, hamming: 0.01669563069286335
    ## step: 15, hamming: 0.013996533859184953
    ## step: 16, hamming: 0.011715990035616578
    ## step: 17, hamming: 0.009791936600389888
    ## step: 18, hamming: 0.008171494525209825
    ## step: 19, hamming: 0.006809263694461244
    ## step: 20, hamming: 0.005666239487731217
    ## step: 21, hamming: 0.004708899352820719
    ## step: 22, hamming: 0.003908478389388931
    ## step: 23, hamming: 0.0032403782407525662
    ## step: 24, hamming: 0.0026836051229178993
    ## step: 25, hamming: 0.002220291753012173
    ## step: 26, hamming: 0.0018352842838146503
    ## step: 27, hamming: 0.001515757212633035
    ## step: 28, hamming: 0.0012508878929765814
    ## step: 29, hamming: 0.0010315649609892964
    ## step: 30, hamming: 0.0008501392215955031
    ##   Elapsed time: 1.68 sec.
    ## Running LIONESS for sample 16:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5694669796832939
    ## step: 1, hamming: 0.2582174260690124
    ## step: 2, hamming: 0.17240715843733495
    ## step: 3, hamming: 0.1290338868378178
    ## step: 4, hamming: 0.10162436901139425
    ## step: 5, hamming: 0.0823175085440328
    ## step: 6, hamming: 0.06783337075866991
    ## step: 7, hamming: 0.0564821093049628
    ## step: 8, hamming: 0.04731822983038919
    ## step: 9, hamming: 0.039772368175883255
    ## step: 10, hamming: 0.03347883703624933
    ## step: 11, hamming: 0.028188764056598373
    ## step: 12, hamming: 0.02372226988826577
    ## step: 13, hamming: 0.019943240314723488
    ## step: 14, hamming: 0.016744264613820108
    ## step: 15, hamming: 0.01403791573519251
    ## step: 16, hamming: 0.011751068089847196
    ## step: 17, hamming: 0.009821664570777567
    ## step: 18, hamming: 0.008196606891941089
    ## step: 19, hamming: 0.0068304102530504845
    ## step: 20, hamming: 0.00568398487852533
    ## step: 21, hamming: 0.004723760500488931
    ## step: 22, hamming: 0.003920904459288289
    ## step: 23, hamming: 0.0032507443153154125
    ## step: 24, hamming: 0.002692240411544654
    ## step: 25, hamming: 0.0022274791469115694
    ## step: 26, hamming: 0.0018412574667345915
    ## step: 27, hamming: 0.0015207141613523885
    ## step: 28, hamming: 0.0012549959658209246
    ## step: 29, hamming: 0.001034965717330302
    ## step: 30, hamming: 0.0008529518040982691
    ##   Elapsed time: 1.62 sec.
    ## Running LIONESS for sample 17:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5690050547121596
    ## step: 1, hamming: 0.25792596760842657
    ## step: 2, hamming: 0.17224446532955806
    ## step: 3, hamming: 0.1289196755670707
    ## step: 4, hamming: 0.10153348174581713
    ## step: 5, hamming: 0.08224198202302008
    ## step: 6, hamming: 0.06776748629748713
    ## step: 7, hamming: 0.05642348119913605
    ## step: 8, hamming: 0.04726632875469806
    ## step: 9, hamming: 0.0397266838681958
    ## step: 10, hamming: 0.03343887549295681
    ## step: 11, hamming: 0.028153612092264586
    ## step: 12, hamming: 0.023691771424220694
    ## step: 13, hamming: 0.019916951707659124
    ## step: 14, hamming: 0.01672168633720773
    ## step: 15, hamming: 0.014018634960125315
    ## step: 16, hamming: 0.011734622502598087
    ## step: 17, hamming: 0.009807679570913245
    ## step: 18, hamming: 0.008184758520672287
    ## step: 19, hamming: 0.006820399086621938
    ## step: 20, hamming: 0.005675561400308286
    ## step: 21, hamming: 0.004716688401694026
    ## step: 22, hamming: 0.003914974176681489
    ## step: 23, hamming: 0.00324578485845729
    ## step: 24, hamming: 0.002688098902315344
    ## step: 25, hamming: 0.002224029216697642
    ## step: 26, hamming: 0.0018383880586979196
    ## step: 27, hamming: 0.0015183304952794945
    ## step: 28, hamming: 0.0012530175470218418
    ## step: 29, hamming: 0.0010333258099090826
    ## step: 30, hamming: 0.0008515942662616402
    ##   Elapsed time: 1.66 sec.
    ## Running LIONESS for sample 18:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5685446565537543
    ## step: 1, hamming: 0.2575187361511064
    ## step: 2, hamming: 0.17196459451042365
    ## step: 3, hamming: 0.12871238495529802
    ## step: 4, hamming: 0.10137235258519875
    ## step: 5, hamming: 0.0821113594544693
    ## step: 6, hamming: 0.06766029249745922
    ## step: 7, hamming: 0.05633418147750751
    ## step: 8, hamming: 0.04719115855469776
    ## step: 9, hamming: 0.03966337391222395
    ## step: 10, hamming: 0.03338526530823124
    ## step: 11, hamming: 0.0281083615283211
    ## step: 12, hamming: 0.0236535126143027
    ## step: 13, hamming: 0.01988461716936321
    ## step: 14, hamming: 0.016694325016002824
    ## step: 15, hamming: 0.013995521178151862
    ## step: 16, hamming: 0.011715146440968476
    ## step: 17, hamming: 0.009791311089925725
    ## step: 18, hamming: 0.008171005864711483
    ## step: 19, hamming: 0.006808864492482853
    ## step: 20, hamming: 0.0056659069169232475
    ## step: 21, hamming: 0.0047086163366785935
    ## step: 22, hamming: 0.003908242696016075
    ## step: 23, hamming: 0.0032401819123372005
    ## step: 24, hamming: 0.0026834450227977806
    ## step: 25, hamming: 0.002220163818800494
    ## step: 26, hamming: 0.0018351812043241554
    ## step: 27, hamming: 0.0015156721036406163
    ## step: 28, hamming: 0.0012508168713734628
    ## step: 29, hamming: 0.0010315062580565127
    ## step: 30, hamming: 0.0008500907873633142
    ##   Elapsed time: 1.67 sec.
    ## Running LIONESS for sample 19:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5703075226270685
    ## step: 1, hamming: 0.2595503282707924
    ## step: 2, hamming: 0.17332559991698399
    ## step: 3, hamming: 0.12969429570995455
    ## step: 4, hamming: 0.10211740866177414
    ## step: 5, hamming: 0.0827018766615898
    ## step: 6, hamming: 0.06813735370426224
    ## step: 7, hamming: 0.056727376364011484
    ## step: 8, hamming: 0.04751895174928751
    ## step: 9, hamming: 0.03993775991079187
    ## step: 10, hamming: 0.033616149624206865
    ## step: 11, hamming: 0.02830305026125132
    ## step: 12, hamming: 0.023817610743870735
    ## step: 13, hamming: 0.02002272077987631
    ## step: 14, hamming: 0.01681069407532225
    ## step: 15, hamming: 0.01409347985890576
    ## step: 16, hamming: 0.011797486457385991
    ## step: 17, hamming: 0.009860396831341163
    ## step: 18, hamming: 0.0082289277086006
    ## step: 19, hamming: 0.006857376257479922
    ## step: 20, hamming: 0.00570645979148352
    ## step: 21, hamming: 0.004742477518135932
    ## step: 22, hamming: 0.0039364688952504825
    ## step: 23, hamming: 0.0032636771426081106
    ## step: 24, hamming: 0.0027029756522042687
    ## step: 25, hamming: 0.0022363801015554837
    ## step: 26, hamming: 0.0018486298938862338
    ## step: 27, hamming: 0.0015268153516468535
    ## step: 28, hamming: 0.0012600395518719656
    ## step: 29, hamming: 0.0010391320342303056
    ## step: 30, hamming: 0.0008563905579218851
    ##   Elapsed time: 1.81 sec.
    ## Running LIONESS for sample 20:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5699306814588344
    ## step: 1, hamming: 0.25893225850001567
    ## step: 2, hamming: 0.17290300037649997
    ## step: 3, hamming: 0.12938962806271628
    ## step: 4, hamming: 0.10188739376493465
    ## step: 5, hamming: 0.08252208167034006
    ## step: 6, hamming: 0.06799376341112771
    ## step: 7, hamming: 0.0566102486838709
    ## step: 8, hamming: 0.047422270491497276
    ## step: 9, hamming: 0.03985778100973633
    ## step: 10, hamming: 0.033549455793999504
    ## step: 11, hamming: 0.0282474814908759
    ## step: 12, hamming: 0.023771215259111494
    ## step: 13, hamming: 0.019984025701361555
    ## step: 14, hamming: 0.01677836449143779
    ## step: 15, hamming: 0.014066457207867608
    ## step: 16, hamming: 0.011774921953144389
    ## step: 17, hamming: 0.00984157576978915
    ## step: 18, hamming: 0.008213236770343366
    ## step: 19, hamming: 0.006844302306090216
    ## step: 20, hamming: 0.005695574714439473
    ## step: 21, hamming: 0.004733420863139445
    ## step: 22, hamming: 0.003928939607854734
    ## step: 23, hamming: 0.003257421308407021
    ## step: 24, hamming: 0.0026977803974597516
    ## step: 25, hamming: 0.0022320704493795254
    ## step: 26, hamming: 0.0018450599110554741
    ## step: 27, hamming: 0.001523860857293158
    ## step: 28, hamming: 0.0012575978862311005
    ## step: 29, hamming: 0.0010371159860093084
    ## step: 30, hamming: 0.0008547273318245775
    ##   Elapsed time: 1.83 sec.
    ## Running LIONESS for sample 21:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5700009633692684
    ## step: 1, hamming: 0.2590620999112449
    ## step: 2, hamming: 0.17299015875357987
    ## step: 3, hamming: 0.12945562523537676
    ## step: 4, hamming: 0.10194267406846025
    ## step: 5, hamming: 0.08257043151159697
    ## step: 6, hamming: 0.06803574249721515
    ## step: 7, hamming: 0.056646940782480594
    ## step: 8, hamming: 0.0474547327002352
    ## step: 9, hamming: 0.03988634100802599
    ## step: 10, hamming: 0.033574407805639014
    ## step: 11, hamming: 0.02826913449958377
    ## step: 12, hamming: 0.023789920441456783
    ## step: 13, hamming: 0.02000000575098991
    ## step: 14, hamming: 0.01679204830465074
    ## step: 15, hamming: 0.014078131400360927
    ## step: 16, hamming: 0.01178485256682357
    ## step: 17, hamming: 0.009849998172107641
    ## step: 18, hamming: 0.008220345877838368
    ## step: 19, hamming: 0.006850264770392326
    ## step: 20, hamming: 0.005700578252970729
    ## step: 21, hamming: 0.004737615048090639
    ## step: 22, hamming: 0.00393244746083732
    ## step: 23, hamming: 0.003260354840326844
    ## step: 24, hamming: 0.0027002284816778745
    ## step: 25, hamming: 0.0022341067267026447
    ## step: 26, hamming: 0.0018467501111628668
    ## step: 27, hamming: 0.001525264917707437
    ## step: 28, hamming: 0.0012587620518351825
    ## step: 29, hamming: 0.0010380796064407558
    ## step: 30, hamming: 0.000855524280721214
    ##   Elapsed time: 1.78 sec.
    ## Running LIONESS for sample 22:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.570991316596738
    ## step: 1, hamming: 0.25969729083222437
    ## step: 2, hamming: 0.17358305759290654
    ## step: 3, hamming: 0.12997573590604836
    ## step: 4, hamming: 0.10238498891679526
    ## step: 5, hamming: 0.08294706421384665
    ## step: 6, hamming: 0.06835682770784349
    ## step: 7, hamming: 0.05691882477507172
    ## step: 8, hamming: 0.04768445784114004
    ## step: 9, hamming: 0.04008017951408952
    ## step: 10, hamming: 0.03373826558843889
    ## step: 11, hamming: 0.028407540663182098
    ## step: 12, hamming: 0.023906834279301462
    ## step: 13, hamming: 0.020098759535750917
    ## step: 14, hamming: 0.016875218012608613
    ## step: 15, hamming: 0.014148116536971811
    ## step: 16, hamming: 0.011843711327369987
    ## step: 17, hamming: 0.009899354135544351
    ## step: 18, hamming: 0.008261669082405321
    ## step: 19, hamming: 0.006884846582092714
    ## step: 20, hamming: 0.005729499780275497
    ## step: 21, hamming: 0.004761756603185648
    ## step: 22, hamming: 0.0039525784154821
    ## step: 23, hamming: 0.0032771157712159194
    ## step: 24, hamming: 0.002714167849733775
    ## step: 25, hamming: 0.0022456878573971378
    ## step: 26, hamming: 0.0018563596354684037
    ## step: 27, hamming: 0.0015332247355208388
    ## step: 28, hamming: 0.0012653495415713718
    ## step: 29, hamming: 0.0010435268500741826
    ## step: 30, hamming: 0.0008600248816866152
    ##   Elapsed time: 1.80 sec.
    ## Running LIONESS for sample 23:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5712301303908092
    ## step: 1, hamming: 0.25915491744931496
    ## step: 2, hamming: 0.17304963393013797
    ## step: 3, hamming: 0.12952182850742172
    ## step: 4, hamming: 0.10201164040628383
    ## step: 5, hamming: 0.082638984753771
    ## step: 6, hamming: 0.0681015904535116
    ## step: 7, hamming: 0.05670806730209062
    ## step: 8, hamming: 0.04750995387700135
    ## step: 9, hamming: 0.0399349954583525
    ## step: 10, hamming: 0.03361709304607522
    ## step: 11, hamming: 0.028306176754082365
    ## step: 12, hamming: 0.023821758499782728
    ## step: 13, hamming: 0.020027372151398302
    ## step: 14, hamming: 0.016815457780646068
    ## step: 15, hamming: 0.014098125444062847
    ## step: 16, hamming: 0.011801883325068308
    ## step: 17, hamming: 0.009864386789212101
    ## step: 18, hamming: 0.008232504895606023
    ## step: 19, hamming: 0.006860518781831191
    ## step: 20, hamming: 0.005709200841350662
    ## step: 21, hamming: 0.004744837636625786
    ## step: 22, hamming: 0.003938489043192996
    ## step: 23, hamming: 0.003265395122040854
    ## step: 24, hamming: 0.0027044314305471957
    ## step: 25, hamming: 0.0022376080712178327
    ## step: 26, hamming: 0.0018496644194540516
    ## step: 27, hamming: 0.0015276833605845463
    ## step: 28, hamming: 0.0012607667252887559
    ## step: 29, hamming: 0.0010397400714658282
    ## step: 30, hamming: 0.0008568984562604307
    ##   Elapsed time: 1.79 sec.
    ## Running LIONESS for sample 24:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5698133282212041
    ## step: 1, hamming: 0.25800260613212445
    ## step: 2, hamming: 0.17221404856787256
    ## step: 3, hamming: 0.12888054145214622
    ## step: 4, hamming: 0.10150194104785541
    ## step: 5, hamming: 0.08222275031820664
    ## step: 6, hamming: 0.06775848332302482
    ## step: 7, hamming: 0.05642261378238193
    ## step: 8, hamming: 0.047270196942669214
    ## step: 9, hamming: 0.03973318382392972
    ## step: 10, hamming: 0.033447106151376395
    ## step: 11, hamming: 0.02816275004797889
    ## step: 12, hamming: 0.023700858395478912
    ## step: 13, hamming: 0.01992560382729996
    ## step: 14, hamming: 0.016729651809905502
    ## step: 15, hamming: 0.01402587315503484
    ## step: 16, hamming: 0.011741140432807873
    ## step: 17, hamming: 0.009813467917407734
    ## step: 18, hamming: 0.008189864661149382
    ## step: 19, hamming: 0.006824852940425815
    ## step: 20, hamming: 0.005679409287914677
    ## step: 21, hamming: 0.0047199831669205525
    ## step: 22, hamming: 0.0039177804712276386
    ## step: 23, hamming: 0.0032481670243348034
    ## step: 24, hamming: 0.0026901140216969285
    ## step: 25, hamming: 0.0022257255883334796
    ## step: 26, hamming: 0.0018398139173876895
    ## step: 27, hamming: 0.0015195261355481543
    ## step: 28, hamming: 0.0012540178511095282
    ## step: 29, hamming: 0.001034160678897267
    ## step: 30, hamming: 0.0008522894204022007
    ##   Elapsed time: 1.77 sec.
    ## Running LIONESS for sample 25:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5692063476883052
    ## step: 1, hamming: 0.2587754506666814
    ## step: 2, hamming: 0.17289193357308236
    ## step: 3, hamming: 0.12940191564224604
    ## step: 4, hamming: 0.10190321208854844
    ## step: 5, hamming: 0.08253282080513993
    ## step: 6, hamming: 0.06800064952771327
    ## step: 7, hamming: 0.05661436779542507
    ## step: 8, hamming: 0.04742364641018704
    ## step: 9, hamming: 0.039857077163981895
    ## step: 10, hamming: 0.033547546008379885
    ## step: 11, hamming: 0.028244691520948308
    ## step: 12, hamming: 0.02376793576899018
    ## step: 13, hamming: 0.019980635397201924
    ## step: 14, hamming: 0.01677498364014359
    ## step: 15, hamming: 0.014063204927723649
    ## step: 16, hamming: 0.011771889417860644
    ## step: 17, hamming: 0.009838810704584902
    ## step: 18, hamming: 0.008210736043604706
    ## step: 19, hamming: 0.006842069878421902
    ## step: 20, hamming: 0.0056936116814645344
    ## step: 21, hamming: 0.004731711422799017
    ## step: 22, hamming: 0.0039274683046684545
    ## step: 23, hamming: 0.003256163950240199
    ## step: 24, hamming: 0.0026967126036850043
    ## step: 25, hamming: 0.0022311692917389232
    ## step: 26, hamming: 0.001844301509968858
    ## step: 27, hamming: 0.001523224364105605
    ## step: 28, hamming: 0.001257065735052743
    ## step: 29, hamming: 0.0010366716305589237
    ## step: 30, hamming: 0.0008543573157298629
    ##   Elapsed time: 1.67 sec.
    ## Running LIONESS for sample 26:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.09 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.568866080743514
    ## step: 1, hamming: 0.25832698721425695
    ## step: 2, hamming: 0.1725717138302088
    ## step: 3, hamming: 0.129169909678383
    ## step: 4, hamming: 0.10172873866987679
    ## step: 5, hamming: 0.08239782114212649
    ## step: 6, hamming: 0.06789500426074596
    ## step: 7, hamming: 0.056529707020449856
    ## step: 8, hamming: 0.047354984824223546
    ## step: 9, hamming: 0.0398010285474862
    ## step: 10, hamming: 0.033501198677924886
    ## step: 11, hamming: 0.02820634515832393
    ## step: 12, hamming: 0.023736142099124977
    ## step: 13, hamming: 0.019954283352067455
    ## step: 14, hamming: 0.016753115392673042
    ## step: 15, hamming: 0.01404499701333215
    ## step: 16, hamming: 0.011756756892532179
    ## step: 17, hamming: 0.0098262212456067
    ## step: 18, hamming: 0.008200260074387697
    ## step: 19, hamming: 0.006833362042106373
    ## step: 20, hamming: 0.005686382062843052
    ## step: 21, hamming: 0.0047257049880280585
    ## step: 22, hamming: 0.003922480419434373
    ## step: 23, hamming: 0.003252031250849896
    ## step: 24, hamming: 0.0026932913643335564
    ## step: 25, hamming: 0.0022283403816434136
    ## step: 26, hamming: 0.001841964444479617
    ## step: 27, hamming: 0.0015212935668649328
    ## step: 28, hamming: 0.0012554705815243153
    ## step: 29, hamming: 0.0010353549689296184
    ## step: 30, hamming: 0.0008532710451714904
    ##   Elapsed time: 1.68 sec.
    ## Running LIONESS for sample 27:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5688361317856632
    ## step: 1, hamming: 0.25846661911316354
    ## step: 2, hamming: 0.17269392319471938
    ## step: 3, hamming: 0.12926093969682856
    ## step: 4, hamming: 0.10179237154583311
    ## step: 5, hamming: 0.0824432491151649
    ## step: 6, hamming: 0.06792679217911521
    ## step: 7, hamming: 0.05655209287634282
    ## step: 8, hamming: 0.04737090258669117
    ## step: 9, hamming: 0.039812439815386104
    ## step: 10, hamming: 0.03350960588894276
    ## step: 11, hamming: 0.028212473888657306
    ## step: 12, hamming: 0.02374071340981268
    ## step: 13, hamming: 0.019957612372905994
    ## step: 14, hamming: 0.016755581018309585
    ## step: 15, hamming: 0.014046887170603066
    ## step: 16, hamming: 0.01175820676644461
    ## step: 17, hamming: 0.00982728424396294
    ## step: 18, hamming: 0.00820106108327617
    ## step: 19, hamming: 0.006833977065533268
    ## step: 20, hamming: 0.005686857363051911
    ## step: 21, hamming: 0.004726074837158322
    ## step: 22, hamming: 0.0039227705711723845
    ## step: 23, hamming: 0.0032522623860176815
    ## step: 24, hamming: 0.0026934750756065534
    ## step: 25, hamming: 0.0022284845802300482
    ## step: 26, hamming: 0.0018420770406294888
    ## step: 27, hamming: 0.0015213827110484742
    ## step: 28, hamming: 0.001255542049230136
    ## step: 29, hamming: 0.0010354124503546625
    ## step: 30, hamming: 0.0008533171900728149
    ##   Elapsed time: 1.65 sec.
    ## Running LIONESS for sample 28:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5694954963010095
    ## step: 1, hamming: 0.25875943127651224
    ## step: 2, hamming: 0.17279467924387204
    ## step: 3, hamming: 0.12930508116563044
    ## step: 4, hamming: 0.1018153826276555
    ## step: 5, hamming: 0.08245703532917567
    ## step: 6, hamming: 0.0679349608004373
    ## step: 7, hamming: 0.0565580143122512
    ## step: 8, hamming: 0.047375958186338746
    ## step: 9, hamming: 0.039816747224277735
    ## step: 10, hamming: 0.033513232163502465
    ## step: 11, hamming: 0.028215676310488515
    ## step: 12, hamming: 0.02374356402823877
    ## step: 13, hamming: 0.019960095983079667
    ## step: 14, hamming: 0.01675767130515004
    ## step: 15, hamming: 0.014048703071203802
    ## step: 16, hamming: 0.011759732769328268
    ## step: 17, hamming: 0.009828632782252421
    ## step: 18, hamming: 0.008202252951322143
    ## step: 19, hamming: 0.006835012635113945
    ## step: 20, hamming: 0.005687744330049548
    ## step: 21, hamming: 0.004726838744956628
    ## step: 22, hamming: 0.003923425081356997
    ## step: 23, hamming: 0.003252809793978248
    ## step: 24, hamming: 0.002693927754491303
    ## step: 25, hamming: 0.002228857333972207
    ## step: 26, hamming: 0.001842384175797118
    ## step: 27, hamming: 0.001521636057104831
    ## step: 28, hamming: 0.001255749784918398
    ## step: 29, hamming: 0.0010355829800985019
    ## step: 30, hamming: 0.0008534573365952499
    ##   Elapsed time: 1.61 sec.
    ## Running LIONESS for sample 29:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5694919499917314
    ## step: 1, hamming: 0.2586189902188334
    ## step: 2, hamming: 0.1727042188361394
    ## step: 3, hamming: 0.12924535751891442
    ## step: 4, hamming: 0.10177426389439889
    ## step: 5, hamming: 0.08242864897307747
    ## step: 6, hamming: 0.0679150987723885
    ## step: 7, hamming: 0.05654411839551176
    ## step: 8, hamming: 0.04736589152007749
    ## step: 9, hamming: 0.039809274085990165
    ## step: 10, hamming: 0.033507903383619086
    ## step: 11, hamming: 0.02821176170888627
    ## step: 12, hamming: 0.02374075242035115
    ## step: 13, hamming: 0.019958092973542257
    ## step: 14, hamming: 0.016756255444029453
    ## step: 15, hamming: 0.014047669764866752
    ## step: 16, hamming: 0.011758981587780559
    ## step: 17, hamming: 0.009828097290057552
    ## step: 18, hamming: 0.008201862929910948
    ## step: 19, hamming: 0.006834725785088353
    ## step: 20, hamming: 0.005687533646534533
    ## step: 21, hamming: 0.004726686340031534
    ## step: 22, hamming: 0.003923313476559547
    ## step: 23, hamming: 0.0032527256401730206
    ## step: 24, hamming: 0.0026938664470810532
    ## step: 25, hamming: 0.0022288136697124396
    ## step: 26, hamming: 0.0018423535485310553
    ## step: 27, hamming: 0.0015216149488878087
    ## step: 28, hamming: 0.001255735428924117
    ## step: 29, hamming: 0.0010355734181799105
    ## step: 30, hamming: 0.0008534515403359955
    ##   Elapsed time: 1.59 sec.
    ## Running LIONESS for sample 30:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5696962423837041
    ## step: 1, hamming: 0.2586888970794863
    ## step: 2, hamming: 0.1727354453535861
    ## step: 3, hamming: 0.12926437676863883
    ## step: 4, hamming: 0.10178857756341776
    ## step: 5, hamming: 0.08244054011044623
    ## step: 6, hamming: 0.06792508065365215
    ## step: 7, hamming: 0.05655291142667662
    ## step: 8, hamming: 0.04737357489185951
    ## step: 9, hamming: 0.03981605057235826
    ## step: 10, hamming: 0.033513684241096985
    ## step: 11, hamming: 0.028216807325337805
    ## step: 12, hamming: 0.023745102421470442
    ## step: 13, hamming: 0.01996180919877232
    ## step: 14, hamming: 0.01675943427011975
    ## step: 15, hamming: 0.01405037390173434
    ## step: 16, hamming: 0.011761292801293547
    ## step: 17, hamming: 0.009830051233294992
    ## step: 18, hamming: 0.008203514853442164
    ## step: 19, hamming: 0.00683612252964861
    ## step: 20, hamming: 0.005688705528920773
    ## step: 21, hamming: 0.004727669583023385
    ## step: 22, hamming: 0.003924136175903948
    ## step: 23, hamming: 0.0032534145673396835
    ## step: 24, hamming: 0.0026944411641243162
    ## step: 25, hamming: 0.0022292928447458496
    ## step: 26, hamming: 0.0018427516497363293
    ## step: 27, hamming: 0.001521945214430613
    ## step: 28, hamming: 0.0012560095046003545
    ## step: 29, hamming: 0.0010358003178101143
    ## step: 30, hamming: 0.0008536391255330299
    ##   Elapsed time: 1.60 sec.
    ## Running LIONESS for sample 31:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5694438424133317
    ## step: 1, hamming: 0.25889370489226743
    ## step: 2, hamming: 0.1729406335506517
    ## step: 3, hamming: 0.12943088683807868
    ## step: 4, hamming: 0.10192248777504806
    ## step: 5, hamming: 0.0825484009673393
    ## step: 6, hamming: 0.06801325558050567
    ## step: 7, hamming: 0.05662624879845682
    ## step: 8, hamming: 0.04743531146449936
    ## step: 9, hamming: 0.039868417603873864
    ## step: 10, hamming: 0.03355846188689051
    ## step: 11, hamming: 0.028254784343710322
    ## step: 12, hamming: 0.023777438772114
    ## step: 13, hamming: 0.01998938048805752
    ## step: 14, hamming: 0.01678289592014199
    ## step: 15, hamming: 0.01407028047911924
    ## step: 16, hamming: 0.01177815103978411
    ## step: 17, hamming: 0.009844279312445183
    ## step: 18, hamming: 0.008215491508104347
    ## step: 19, hamming: 0.006846190487130855
    ## step: 20, hamming: 0.005697165078871402
    ## step: 21, hamming: 0.004734753346881737
    ## step: 22, hamming: 0.003930053542653456
    ## step: 23, hamming: 0.0032583561835996767
    ## step: 24, hamming: 0.002698566445458254
    ## step: 25, hamming: 0.002232728036622527
    ## step: 26, hamming: 0.001845608455294085
    ## step: 27, hamming: 0.0015243174537887601
    ## step: 28, hamming: 0.0012579765542806614
    ## step: 29, hamming: 0.0010374295151320465
    ## step: 30, hamming: 0.0008549866373749578
    ##   Elapsed time: 1.60 sec.
    ## Running LIONESS for sample 32:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5695123558934392
    ## step: 1, hamming: 0.25907569391100227
    ## step: 2, hamming: 0.17306977076865582
    ## step: 3, hamming: 0.12952752751333743
    ## step: 4, hamming: 0.10199606788852206
    ## step: 5, hamming: 0.08260594574418854
    ## step: 6, hamming: 0.06805901320813162
    ## step: 7, hamming: 0.05666267581869266
    ## step: 8, hamming: 0.04746495268978232
    ## step: 9, hamming: 0.03989269562032756
    ## step: 10, hamming: 0.03357842609160761
    ## step: 11, hamming: 0.02827123173507721
    ## step: 12, hamming: 0.023791098103495438
    ## step: 13, hamming: 0.02000068509559122
    ## step: 14, hamming: 0.016792337896717493
    ## step: 15, hamming: 0.014078135814058618
    ## step: 16, hamming: 0.011784700393248165
    ## step: 17, hamming: 0.00984972057527078
    ## step: 18, hamming: 0.008220003400999761
    ## step: 19, hamming: 0.006849944718342639
    ## step: 20, hamming: 0.0057002900308303454
    ## step: 21, hamming: 0.004737353658091793
    ## step: 22, hamming: 0.0039322178274926005
    ## step: 23, hamming: 0.003260149821044913
    ## step: 24, hamming: 0.002700052406877381
    ## step: 25, hamming: 0.002233960302226158
    ## step: 26, hamming: 0.0018466317074479152
    ## step: 27, hamming: 0.0015251649498674543
    ## step: 28, hamming: 0.0012586782162203089
    ## step: 29, hamming: 0.0010380099111536505
    ## step: 30, hamming: 0.0008554662440901436
    ##   Elapsed time: 1.59 sec.
    ## Running LIONESS for sample 33:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5701009306413417
    ## step: 1, hamming: 0.25930429113804926
    ## step: 2, hamming: 0.17318505784360458
    ## step: 3, hamming: 0.12959760687957775
    ## step: 4, hamming: 0.10204237928686322
    ## step: 5, hamming: 0.08263860760993828
    ## step: 6, hamming: 0.06808352699215803
    ## step: 7, hamming: 0.05668146919757713
    ## step: 8, hamming: 0.047478896427910575
    ## step: 9, hamming: 0.039902675784867815
    ## step: 10, hamming: 0.03358583372843154
    ## step: 11, hamming: 0.02827703157788556
    ## step: 12, hamming: 0.02379533774935042
    ## step: 13, hamming: 0.020003749122826514
    ## step: 14, hamming: 0.01679446361634478
    ## step: 15, hamming: 0.014079664751210363
    ## step: 16, hamming: 0.011785806930297477
    ## step: 17, hamming: 0.009850548983926757
    ## step: 18, hamming: 0.008220603146985209
    ## step: 19, hamming: 0.006850349047774052
    ## step: 20, hamming: 0.005700558942001944
    ## step: 21, hamming: 0.004737527882749998
    ## step: 22, hamming: 0.003932333605168399
    ## step: 23, hamming: 0.0032602212910975174
    ## step: 24, hamming: 0.0027000846650992822
    ## step: 25, hamming: 0.002233967868827113
    ## step: 26, hamming: 0.0018466220169785642
    ## step: 27, hamming: 0.001525146900853977
    ## step: 28, hamming: 0.0012586565847849149
    ## step: 29, hamming: 0.0010379863145061126
    ## step: 30, hamming: 0.0008554423331433763
    ##   Elapsed time: 1.60 sec.
    ## Running LIONESS for sample 34:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5693646876557017
    ## step: 1, hamming: 0.2586929378952225
    ## step: 2, hamming: 0.17277967126085142
    ## step: 3, hamming: 0.1293043514549618
    ## step: 4, hamming: 0.10181991654536256
    ## step: 5, hamming: 0.08246395164348598
    ## step: 6, hamming: 0.0679425464660172
    ## step: 7, hamming: 0.05656524557634529
    ## step: 8, hamming: 0.04738265139526633
    ## step: 9, hamming: 0.03982268991252905
    ## step: 10, hamming: 0.0335184256852444
    ## step: 11, hamming: 0.028220204567736558
    ## step: 12, hamming: 0.023747595096467716
    ## step: 13, hamming: 0.019963514507046566
    ## step: 14, hamming: 0.016760659397014058
    ## step: 15, hamming: 0.014051263503815267
    ## step: 16, hamming: 0.011761952573979259
    ## step: 17, hamming: 0.009830520199622573
    ## step: 18, hamming: 0.008203826071194185
    ## step: 19, hamming: 0.006836325595993449
    ## step: 20, hamming: 0.005688848015697164
    ## step: 21, hamming: 0.004727756597329143
    ## step: 22, hamming: 0.003924188261817519
    ## step: 23, hamming: 0.003253449319407571
    ## step: 24, hamming: 0.0026944607785192518
    ## step: 25, hamming: 0.0022293012043527027
    ## step: 26, hamming: 0.0018427543997965635
    ## step: 27, hamming: 0.0015219444955292545
    ## step: 28, hamming: 0.0012560068443993957
    ## step: 29, hamming: 0.0010357969828768436
    ## step: 30, hamming: 0.0008536353735250248
    ##   Elapsed time: 1.61 sec.
    ## Running LIONESS for sample 35:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5693642317016216
    ## step: 1, hamming: 0.2587622183387075
    ## step: 2, hamming: 0.17284230148491356
    ## step: 3, hamming: 0.1293566696515733
    ## step: 4, hamming: 0.1018625438598025
    ## step: 5, hamming: 0.08250032209367328
    ## step: 6, hamming: 0.06797362747534275
    ## step: 7, hamming: 0.05659197033802505
    ## step: 8, hamming: 0.047405816333687394
    ## step: 9, hamming: 0.039842856668735924
    ## step: 10, hamming: 0.033536082326568094
    ## step: 11, hamming: 0.028235457739171778
    ## step: 12, hamming: 0.02376068911364521
    ## step: 13, hamming: 0.019974734487199917
    ## step: 14, hamming: 0.016770194310096458
    ## step: 15, hamming: 0.01405938975568777
    ## step: 16, hamming: 0.011768905460198969
    ## step: 17, hamming: 0.009836425612165219
    ## step: 18, hamming: 0.008208836360748555
    ## step: 19, hamming: 0.006840549896661754
    ## step: 20, hamming: 0.005692406250955682
    ## step: 21, hamming: 0.004730747901021419
    ## step: 22, hamming: 0.003926700354992638
    ## step: 23, hamming: 0.0032555528105482454
    ## step: 24, hamming: 0.002696221399215828
    ## step: 25, hamming: 0.002230771457265634
    ## step: 26, hamming: 0.0018439786707250662
    ## step: 27, hamming: 0.001522960200309449
    ## step: 28, hamming: 0.0012568490613483654
    ## step: 29, hamming: 0.0010364948516453888
    ## step: 30, hamming: 0.0008542129504296747
    ##   Elapsed time: 1.58 sec.
    ## Running LIONESS for sample 36:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5690632243131776
    ## step: 1, hamming: 0.25879311902446195
    ## step: 2, hamming: 0.1728815222285228
    ## step: 3, hamming: 0.12938282880873972
    ## step: 4, hamming: 0.10187897565553744
    ## step: 5, hamming: 0.08250946039345884
    ## step: 6, hamming: 0.06797784053786073
    ## step: 7, hamming: 0.056593207192018234
    ## step: 8, hamming: 0.04740524386491932
    ## step: 9, hamming: 0.03984093759363964
    ## step: 10, hamming: 0.033533211094284456
    ## step: 11, hamming: 0.028232365751678788
    ## step: 12, hamming: 0.02375767812137105
    ## step: 13, hamming: 0.01997184062995357
    ## step: 14, hamming: 0.016767548808599136
    ## step: 15, hamming: 0.014056996573883209
    ## step: 16, hamming: 0.011766703223003296
    ## step: 17, hamming: 0.009834476506078372
    ## step: 18, hamming: 0.008207134691448705
    ## step: 19, hamming: 0.006839077910892244
    ## step: 20, hamming: 0.005691134414669098
    ## step: 21, hamming: 0.004729652006038213
    ## step: 22, hamming: 0.003925763823343065
    ## step: 23, hamming: 0.003254759905703725
    ## step: 24, hamming: 0.0026955502239944715
    ## step: 25, hamming: 0.0022302044155940197
    ## step: 26, hamming: 0.0018435018117729568
    ## step: 27, hamming: 0.001522562146906323
    ## step: 28, hamming: 0.0012565169638459588
    ## step: 29, hamming: 0.0010362184622733518
    ## step: 30, hamming: 0.000853983212140891
    ##   Elapsed time: 1.60 sec.
    ## Running LIONESS for sample 37:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5702993788670121
    ## step: 1, hamming: 0.2588481513652271
    ## step: 2, hamming: 0.17281330329532374
    ## step: 3, hamming: 0.12932286466649162
    ## step: 4, hamming: 0.10184257532817409
    ## step: 5, hamming: 0.08249172782522148
    ## step: 6, hamming: 0.06797314064534812
    ## step: 7, hamming: 0.056596973234670896
    ## step: 8, hamming: 0.04741384602323079
    ## step: 9, hamming: 0.03985233604796822
    ## step: 10, hamming: 0.033546139718723306
    ## step: 11, hamming: 0.02824561585497954
    ## step: 12, hamming: 0.023770364616615077
    ## step: 13, hamming: 0.019983766448842255
    ## step: 14, hamming: 0.016778457983275697
    ## step: 15, hamming: 0.014066771022816489
    ## step: 16, hamming: 0.011775362458810886
    ## step: 17, hamming: 0.009842062191431524
    ## step: 18, hamming: 0.008213706405868675
    ## step: 19, hamming: 0.006844739570687531
    ## step: 20, hamming: 0.005695973907669654
    ## step: 21, hamming: 0.004733785598195272
    ## step: 22, hamming: 0.003929267564142544
    ## step: 23, hamming: 0.003257710549525337
    ## step: 24, hamming: 0.002698035025964303
    ## step: 25, hamming: 0.0022322918663360163
    ## step: 26, hamming: 0.0018452511452747798
    ## step: 27, hamming: 0.0015240244923511532
    ## step: 28, hamming: 0.0012577361481641953
    ## step: 29, hamming: 0.0010372327675980287
    ## step: 30, hamming: 0.0008548254687890751
    ##   Elapsed time: 1.61 sec.
    ## Running LIONESS for sample 38:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5702735439787989
    ## step: 1, hamming: 0.2590537192126128
    ## step: 2, hamming: 0.1729828792261455
    ## step: 3, hamming: 0.129449722880034
    ## step: 4, hamming: 0.10193749540398962
    ## step: 5, hamming: 0.08256393046990693
    ## step: 6, hamming: 0.06802923252595736
    ## step: 7, hamming: 0.05664074775252416
    ## step: 8, hamming: 0.047448529564389504
    ## step: 9, hamming: 0.03988016484184769
    ## step: 10, hamming: 0.033568525471873216
    ## step: 11, hamming: 0.028263638949117847
    ## step: 12, hamming: 0.02378501814346353
    ## step: 13, hamming: 0.019995821360699478
    ## step: 14, hamming: 0.01678836754143354
    ## step: 15, hamming: 0.01407492128618879
    ## step: 16, hamming: 0.011782060498492015
    ## step: 17, hamming: 0.009847593335104182
    ## step: 18, hamming: 0.008218285893842549
    ## step: 19, hamming: 0.006848521429069645
    ## step: 20, hamming: 0.0056991044773122505
    ## step: 21, hamming: 0.004736367783898446
    ## step: 22, hamming: 0.003931402599080017
    ## step: 23, hamming: 0.0032594747055030527
    ## step: 24, hamming: 0.002699491158074554
    ## step: 25, hamming: 0.0022334939034788673
    ## step: 26, hamming: 0.001846241576897596
    ## step: 27, hamming: 0.0015248411283099882
    ## step: 28, hamming: 0.0012584102071288338
    ## step: 29, hamming: 0.0010377880500543747
    ## step: 30, hamming: 0.0008552827333427403
    ##   Elapsed time: 1.59 sec.
    ## Running LIONESS for sample 39:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5702518348341262
    ## step: 1, hamming: 0.2587671132340409
    ## step: 2, hamming: 0.17275985975073124
    ## step: 3, hamming: 0.12928288370585225
    ## step: 4, hamming: 0.10180817714214715
    ## step: 5, hamming: 0.08246168116215546
    ## step: 6, hamming: 0.06794686274260756
    ## step: 7, hamming: 0.05657403784636664
    ## step: 8, hamming: 0.0473937006946806
    ## step: 9, hamming: 0.03983468777575947
    ## step: 10, hamming: 0.03353080497485613
    ## step: 11, hamming: 0.028232187758992007
    ## step: 12, hamming: 0.023758700314548072
    ## step: 13, hamming: 0.019973744936923773
    ## step: 14, hamming: 0.01676982797220248
    ## step: 15, hamming: 0.014059391043301948
    ## step: 16, hamming: 0.011769081698858624
    ## step: 17, hamming: 0.009836722183138337
    ## step: 18, hamming: 0.008209186408484535
    ## step: 19, hamming: 0.006840923721994467
    ## step: 20, hamming: 0.005692767572746229
    ## step: 21, hamming: 0.004731091612158501
    ## step: 22, hamming: 0.003927007293829036
    ## step: 23, hamming: 0.003255819725939969
    ## step: 24, hamming: 0.002696453431648679
    ## step: 25, hamming: 0.0022309735424846508
    ## step: 26, hamming: 0.0018441538308049035
    ## step: 27, hamming: 0.0015231125804052125
    ## step: 28, hamming: 0.0012569795797657008
    ## step: 29, hamming: 0.0010366053515364303
    ## step: 30, hamming: 0.0008543062797374642
    ##   Elapsed time: 1.59 sec.
    ## Running LIONESS for sample 40:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5699879326483467
    ## step: 1, hamming: 0.2584587776209458
    ## step: 2, hamming: 0.17255823656665778
    ## step: 3, hamming: 0.12914546422344694
    ## step: 4, hamming: 0.10170972056021482
    ## step: 5, hamming: 0.08238847303752635
    ## step: 6, hamming: 0.06789114395688624
    ## step: 7, hamming: 0.05652993051099016
    ## step: 8, hamming: 0.04735856246206518
    ## step: 9, hamming: 0.03980650970357885
    ## step: 10, hamming: 0.03350793681525631
    ## step: 11, hamming: 0.028213530575644994
    ## step: 12, hamming: 0.023743351234600998
    ## step: 13, hamming: 0.019961173125235467
    ## step: 14, hamming: 0.016759562753779465
    ## step: 15, hamming: 0.014050955352709385
    ## step: 16, hamming: 0.01176210693991449
    ## step: 17, hamming: 0.00983095933140219
    ## step: 18, hamming: 0.008204437671168715
    ## step: 19, hamming: 0.006836984808160164
    ## step: 20, hamming: 0.0056895091595873465
    ## step: 21, hamming: 0.004728391510694817
    ## step: 22, hamming: 0.003924773869193756
    ## step: 23, hamming: 0.0032539738160034582
    ## step: 24, hamming: 0.0026949261135390053
    ## step: 25, hamming: 0.002229708463041121
    ## step: 26, hamming: 0.0018431062526652528
    ## step: 27, hamming: 0.0015222459345120038
    ## step: 28, hamming: 0.0012562633460099163
    ## step: 29, hamming: 0.0010360141873669206
    ## step: 30, hamming: 0.0008538181064337475
    ##   Elapsed time: 1.66 sec.
    ## Running LIONESS for sample 41:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5701440511112044
    ## step: 1, hamming: 0.2585883436865159
    ## step: 2, hamming: 0.17266035836844912
    ## step: 3, hamming: 0.12923003783213363
    ## step: 4, hamming: 0.10178355391257289
    ## step: 5, hamming: 0.0824531075777707
    ## step: 6, hamming: 0.06794872731176611
    ## step: 7, hamming: 0.05658147491395993
    ## step: 8, hamming: 0.04740407764908471
    ## step: 9, hamming: 0.03984691656984746
    ## step: 10, hamming: 0.03354368956805577
    ## step: 11, hamming: 0.028245017062508072
    ## step: 12, hamming: 0.02377097637747627
    ## step: 13, hamming: 0.019985107809303154
    ## step: 14, hamming: 0.01678019589751749
    ## step: 15, hamming: 0.014068668371685038
    ## step: 16, hamming: 0.011777282948226046
    ## step: 17, hamming: 0.009843910036209222
    ## step: 18, hamming: 0.008215423891059795
    ## step: 19, hamming: 0.006846309533520555
    ## step: 20, hamming: 0.005697396717331264
    ## step: 21, hamming: 0.0047350472639714125
    ## step: 22, hamming: 0.003930370402151924
    ## step: 23, hamming: 0.003258668418280657
    ## step: 24, hamming: 0.0026988581596037245
    ## step: 25, hamming: 0.002232993937169396
    ## step: 26, hamming: 0.0018458469021982496
    ## step: 27, hamming: 0.0015245292435772113
    ## step: 28, hamming: 0.0012581620364600728
    ## step: 29, hamming: 0.0010375897223781022
    ## step: 30, hamming: 0.0008551234372056756
    ##   Elapsed time: 1.63 sec.
    ## Running LIONESS for sample 42:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5703168147621956
    ## step: 1, hamming: 0.25870379234033253
    ## step: 2, hamming: 0.1727606102396394
    ## step: 3, hamming: 0.12931544280426258
    ## step: 4, hamming: 0.10185628777177655
    ## step: 5, hamming: 0.0825144286724463
    ## step: 6, hamming: 0.06800052038585971
    ## step: 7, hamming: 0.056625962904860404
    ## step: 8, hamming: 0.047442084764545846
    ## step: 9, hamming: 0.03987904352799084
    ## step: 10, hamming: 0.033570793142912565
    ## step: 11, hamming: 0.028267761129894774
    ## step: 12, hamming: 0.023790032523154366
    ## step: 13, hamming: 0.02000113070971847
    ## step: 14, hamming: 0.016793631215632755
    ## step: 15, hamming: 0.014079885706973012
    ## step: 16, hamming: 0.011786668980305146
    ## step: 17, hamming: 0.009851734510301982
    ## step: 18, hamming: 0.008221937476721956
    ## step: 19, hamming: 0.006851723864078797
    ## step: 20, hamming: 0.005701894673958549
    ## step: 21, hamming: 0.0047387784054353415
    ## step: 22, hamming: 0.0039334677656061145
    ## step: 23, hamming: 0.003261237015807326
    ## step: 24, hamming: 0.0027009828310172314
    ## step: 25, hamming: 0.0022347518726386767
    ## step: 26, hamming: 0.0018473006989886615
    ## step: 27, hamming: 0.0015257283249121426
    ## step: 28, hamming: 0.0012591515493773047
    ## step: 29, hamming: 0.0010384068101708637
    ## step: 30, hamming: 0.0008557982918891305
    ##   Elapsed time: 1.66 sec.
    ## Running LIONESS for sample 43:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5695942758733594
    ## step: 1, hamming: 0.2581642954288272
    ## step: 2, hamming: 0.17235719169852
    ## step: 3, hamming: 0.12899786548616293
    ## step: 4, hamming: 0.10159836452627033
    ## step: 5, hamming: 0.08230064224513216
    ## step: 6, hamming: 0.06782159686483834
    ## step: 7, hamming: 0.056473703516811115
    ## step: 8, hamming: 0.04731295966747961
    ## step: 9, hamming: 0.03976936407623635
    ## step: 10, hamming: 0.03347738035914299
    ## step: 11, hamming: 0.028188416490225514
    ## step: 12, hamming: 0.02372269696599087
    ## step: 13, hamming: 0.019944112263988723
    ## step: 14, hamming: 0.01674535269486022
    ## step: 15, hamming: 0.01403912163113223
    ## step: 16, hamming: 0.01175230561406099
    ## step: 17, hamming: 0.009822827016457737
    ## step: 18, hamming: 0.008197685604977852
    ## step: 19, hamming: 0.006831398483902078
    ## step: 20, hamming: 0.0056848773334563524
    ## step: 21, hamming: 0.0047245573828394154
    ## step: 22, hamming: 0.003921606282181032
    ## step: 23, hamming: 0.003251353061138906
    ## step: 24, hamming: 0.0026927657275259476
    ## step: 25, hamming: 0.0022279275458078254
    ## step: 26, hamming: 0.0018416385324078626
    ## step: 27, hamming: 0.001521036055966372
    ## step: 28, hamming: 0.001255265996354034
    ## step: 29, hamming: 0.0010351919817141422
    ## step: 30, hamming: 0.0008531406276848374
    ##   Elapsed time: 1.65 sec.
    ## Running LIONESS for sample 44:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5698952341839231
    ## step: 1, hamming: 0.2584699700811274
    ## step: 2, hamming: 0.17257265873719965
    ## step: 3, hamming: 0.1291587056453716
    ## step: 4, hamming: 0.10172263704758555
    ## step: 5, hamming: 0.08240164215216578
    ## step: 6, hamming: 0.06790584333921816
    ## step: 7, hamming: 0.05654575232394373
    ## step: 8, hamming: 0.04737520694799392
    ## step: 9, hamming: 0.03982321263885371
    ## step: 10, hamming: 0.03352392458599902
    ## step: 11, hamming: 0.02822864360356902
    ## step: 12, hamming: 0.02375742863682245
    ## step: 13, hamming: 0.0199738137085665
    ## step: 14, hamming: 0.016770796164430404
    ## step: 15, hamming: 0.014060830453834869
    ## step: 16, hamming: 0.01177079749924399
    ## step: 17, hamming: 0.009838507598035957
    ## step: 18, hamming: 0.008210937318684199
    ## step: 19, hamming: 0.006842576184485962
    ## step: 20, hamming: 0.0056942934426773536
    ## step: 21, hamming: 0.004732470785992232
    ## step: 22, hamming: 0.003928238614287859
    ## step: 23, hamming: 0.003256904829200587
    ## step: 24, hamming: 0.0026973996720857252
    ## step: 25, hamming: 0.0022317896222293684
    ## step: 26, hamming: 0.001844851431717284
    ## step: 27, hamming: 0.001523706663632243
    ## step: 28, hamming: 0.0012574833426906064
    ## step: 29, hamming: 0.0010370307142472256
    ## step: 30, hamming: 0.000854663585373886
    ##   Elapsed time: 1.65 sec.
    ## Running LIONESS for sample 45:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5698269855322323
    ## step: 1, hamming: 0.2585712147978174
    ## step: 2, hamming: 0.1726470490438224
    ## step: 3, hamming: 0.12921194148456008
    ## step: 4, hamming: 0.10176631164468992
    ## step: 5, hamming: 0.0824375374907168
    ## step: 6, hamming: 0.06793527308869761
    ## step: 7, hamming: 0.0565705799247987
    ## step: 8, hamming: 0.04739637823718855
    ## step: 9, hamming: 0.0398413659431353
    ## step: 10, hamming: 0.03353942637459817
    ## step: 11, hamming: 0.028241634231999994
    ## step: 12, hamming: 0.023768276868687467
    ## step: 13, hamming: 0.019982995760196024
    ## step: 14, hamming: 0.016778521284192455
    ## step: 15, hamming: 0.014067376579048618
    ## step: 16, hamming: 0.011776307325095523
    ## step: 17, hamming: 0.009843138450268945
    ## step: 18, hamming: 0.00821481179676071
    ## step: 19, hamming: 0.006845796290853413
    ## step: 20, hamming: 0.00569696824865175
    ## step: 21, hamming: 0.004734694148333483
    ## step: 22, hamming: 0.0039300795012437665
    ## step: 23, hamming: 0.0032584276398816827
    ## step: 24, hamming: 0.002698661677920185
    ## step: 25, hamming: 0.0022328337645994988
    ## step: 26, hamming: 0.0018457145969191936
    ## step: 27, hamming: 0.0015244204560259935
    ## step: 28, hamming: 0.001258073632570077
    ## step: 29, hamming: 0.0010375188905741885
    ## step: 30, hamming: 0.0008550669724823306
    ##   Elapsed time: 1.61 sec.
    ## Running LIONESS for sample 46:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5691907003529423
    ## step: 1, hamming: 0.2567644341117791
    ## step: 2, hamming: 0.1712410523170692
    ## step: 3, hamming: 0.12811767452510023
    ## step: 4, hamming: 0.10088322628370781
    ## step: 5, hamming: 0.08171228067159211
    ## step: 6, hamming: 0.06733093018326639
    ## step: 7, hamming: 0.05606208235843452
    ## step: 8, hamming: 0.04696387509842677
    ## step: 9, hamming: 0.03947323681389929
    ## step: 10, hamming: 0.033225985296158354
    ## step: 11, hamming: 0.02797406223768425
    ## step: 12, hamming: 0.023539868692941043
    ## step: 13, hamming: 0.01978864269698219
    ## step: 14, hamming: 0.01661355976891794
    ## step: 15, hamming: 0.013927692472668271
    ## step: 16, hamming: 0.011658186219580003
    ## step: 17, hamming: 0.00974353562978202
    ## step: 18, hamming: 0.008130993939837988
    ## step: 19, hamming: 0.006775406619740817
    ## step: 20, hamming: 0.005637969704972655
    ## step: 21, hamming: 0.004685314188929877
    ## step: 22, hamming: 0.003888824555379752
    ## step: 23, hamming: 0.0032240213517790257
    ## step: 24, hamming: 0.002670006752961554
    ## step: 25, hamming: 0.002209003834845768
    ## step: 26, hamming: 0.001825923140478314
    ## step: 27, hamming: 0.001508000309018887
    ## step: 28, hamming: 0.0012444650973661394
    ## step: 29, hamming: 0.0010262522237331271
    ## step: 30, hamming: 0.0008457486326587645
    ##   Elapsed time: 1.59 sec.
    ## Running LIONESS for sample 47:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5695040107560196
    ## step: 1, hamming: 0.2566983343926002
    ## step: 2, hamming: 0.1711504858056838
    ## step: 3, hamming: 0.12805098715332167
    ## step: 4, hamming: 0.10084169777548219
    ## step: 5, hamming: 0.08168574893043426
    ## step: 6, hamming: 0.06731616707925167
    ## step: 7, hamming: 0.05605637704882949
    ## step: 8, hamming: 0.04696418638149892
    ## step: 9, hamming: 0.03947704808166632
    ## step: 10, hamming: 0.03323170959792442
    ## step: 11, hamming: 0.027981187149234362
    ## step: 12, hamming: 0.02354747552396047
    ## step: 13, hamming: 0.01979626834748619
    ## step: 14, hamming: 0.016620844842367928
    ## step: 15, hamming: 0.01393437568479454
    ## step: 16, hamming: 0.011664247307830895
    ## step: 17, hamming: 0.00974892691136404
    ## step: 18, hamming: 0.008135719699601076
    ## step: 19, hamming: 0.006779533686265913
    ## step: 20, hamming: 0.005641545219037499
    ## step: 21, hamming: 0.0046883856379509896
    ## step: 22, hamming: 0.0038914515450143485
    ## step: 23, hamming: 0.0032262551283520416
    ## step: 24, hamming: 0.0026718986498881054
    ## step: 25, hamming: 0.0022105964667232555
    ## step: 26, hamming: 0.00182726056493626
    ## step: 27, hamming: 0.001509121821922012
    ## step: 28, hamming: 0.0012454039867027334
    ## step: 29, hamming: 0.0010270370487679842
    ## step: 30, hamming: 0.0008464033352258428
    ##   Elapsed time: 1.61 sec.
    ## Running LIONESS for sample 48:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5687989076916279
    ## step: 1, hamming: 0.2567356031791272
    ## step: 2, hamming: 0.17123668911808018
    ## step: 3, hamming: 0.12811322458642496
    ## step: 4, hamming: 0.10088094129947915
    ## step: 5, hamming: 0.08170938326609499
    ## step: 6, hamming: 0.06732761319562032
    ## step: 7, hamming: 0.056058378983377614
    ## step: 8, hamming: 0.046959817179346025
    ## step: 9, hamming: 0.039469265150529356
    ## step: 10, hamming: 0.033222446664729406
    ## step: 11, hamming: 0.027971093787339227
    ## step: 12, hamming: 0.023537331684550543
    ## step: 13, hamming: 0.019786462994322983
    ## step: 14, hamming: 0.016611632904639857
    ## step: 15, hamming: 0.013926013264457915
    ## step: 16, hamming: 0.011656784878275428
    ## step: 17, hamming: 0.009742359225520273
    ## step: 18, hamming: 0.00813001154136923
    ## step: 19, hamming: 0.006774589955592519
    ## step: 20, hamming: 0.005637286982668698
    ## step: 21, hamming: 0.004684740270433896
    ## step: 22, hamming: 0.003888343640052453
    ## step: 23, hamming: 0.003223616548726973
    ## step: 24, hamming: 0.0026696682859112452
    ## step: 25, hamming: 0.0022087210849362367
    ## step: 26, hamming: 0.0018256895046716494
    ## step: 27, hamming: 0.001507807335248344
    ## step: 28, hamming: 0.0012443057197212763
    ## step: 29, hamming: 0.001026120734529533
    ## step: 30, hamming: 0.0008456402035749755
    ##   Elapsed time: 1.61 sec.
    ## Running LIONESS for sample 49:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5681717214737371
    ## step: 1, hamming: 0.25648389070677613
    ## step: 2, hamming: 0.1711080791076773
    ## step: 3, hamming: 0.1280306532213876
    ## step: 4, hamming: 0.10082347049127667
    ## step: 5, hamming: 0.08166891986037024
    ## step: 6, hamming: 0.06729453930340501
    ## step: 7, hamming: 0.056032026920443345
    ## step: 8, hamming: 0.04693941681903335
    ## step: 9, hamming: 0.03945353807520791
    ## step: 10, hamming: 0.03320907205043089
    ## step: 11, hamming: 0.027960238087637253
    ## step: 12, hamming: 0.02352886892494129
    ## step: 13, hamming: 0.01977973570508633
    ## step: 14, hamming: 0.01660616005042567
    ## step: 15, hamming: 0.013921521433706894
    ## step: 16, hamming: 0.011653165258078958
    ## step: 17, hamming: 0.009739419219420094
    ## step: 18, hamming: 0.008127613834607597
    ## step: 19, hamming: 0.006772626386775676
    ## step: 20, hamming: 0.005635667352554089
    ## step: 21, hamming: 0.004683418193231856
    ## step: 22, hamming: 0.0038872691338120704
    ## step: 23, hamming: 0.0032227436933269823
    ## step: 24, hamming: 0.00266895733021629
    ## step: 25, hamming: 0.0022081375443650775
    ## step: 26, hamming: 0.0018252081842706912
    ## step: 27, hamming: 0.0015074103003679868
    ## step: 28, hamming: 0.001243978681059372
    ## step: 29, hamming: 0.001025851682189166
    ## step: 30, hamming: 0.0008454189014566379
    ##   Elapsed time: 1.59 sec.
    ## Running LIONESS for sample 50:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5703111003949873
    ## step: 1, hamming: 0.257959684927179
    ## step: 2, hamming: 0.1720825609414212
    ## step: 3, hamming: 0.12875969810949062
    ## step: 4, hamming: 0.10140246819823293
    ## step: 5, hamming: 0.08214566056390313
    ## step: 6, hamming: 0.0676973840024054
    ## step: 7, hamming: 0.056376479978365826
    ## step: 8, hamming: 0.0472351931328299
    ## step: 9, hamming: 0.03970781259113088
    ## step: 10, hamming: 0.033428173736471084
    ## step: 11, hamming: 0.0281487677610033
    ## step: 12, hamming: 0.023690618741726396
    ## step: 13, hamming: 0.019918029520729345
    ## step: 14, hamming: 0.016724082540220557
    ## step: 15, hamming: 0.014021753821484278
    ## step: 16, hamming: 0.011738123517063596
    ## step: 17, hamming: 0.009811257404385446
    ## step: 18, hamming: 0.008188186813285288
    ## step: 19, hamming: 0.006823598284838169
    ## step: 20, hamming: 0.005678468790301231
    ## step: 21, hamming: 0.004719273477419034
    ## step: 22, hamming: 0.003917248582214582
    ## step: 23, hamming: 0.003247761624135237
    ## step: 24, hamming: 0.0026898048334456754
    ## step: 25, hamming: 0.002225486562099062
    ## step: 26, hamming: 0.0018396250835353725
    ## step: 27, hamming: 0.0015193748849916104
    ## step: 28, hamming: 0.0012538957734913917
    ## step: 29, hamming: 0.001034062994302968
    ## step: 30, hamming: 0.0008522111926764554
    ##   Elapsed time: 1.59 sec.
    ## Running LIONESS for sample 51:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5700478549798441
    ## step: 1, hamming: 0.257033404947771
    ## step: 2, hamming: 0.17139873712350664
    ## step: 3, hamming: 0.1282583489230674
    ## step: 4, hamming: 0.10102220714518086
    ## step: 5, hamming: 0.08184810126027559
    ## step: 6, hamming: 0.0674596401234137
    ## step: 7, hamming: 0.056182687991830536
    ## step: 8, hamming: 0.04707525788309875
    ## step: 9, hamming: 0.03957464272840278
    ## step: 10, hamming: 0.033316796195330296
    ## step: 11, hamming: 0.028055447562043624
    ## step: 12, hamming: 0.023612482563953208
    ## step: 13, hamming: 0.01985256095369903
    ## step: 14, hamming: 0.016669225579456128
    ## step: 15, hamming: 0.013975818610294557
    ## step: 16, hamming: 0.011699640635788766
    ## step: 17, hamming: 0.009779041239098129
    ## step: 18, hamming: 0.008161250070140612
    ## step: 19, hamming: 0.006801094601711909
    ## step: 20, hamming: 0.0056597015581502114
    ## step: 21, hamming: 0.004703636342363671
    ## step: 22, hamming: 0.0039042318371791734
    ## step: 23, hamming: 0.0032369405782725785
    ## step: 24, hamming: 0.0026808134716607905
    ## step: 25, hamming: 0.002218024420080533
    ## step: 26, hamming: 0.001833439532283374
    ## step: 27, hamming: 0.001514253067693878
    ## step: 28, hamming: 0.0012496594935049205
    ## step: 29, hamming: 0.0010305622999451712
    ## step: 30, hamming: 0.0008493209427050497
    ##   Elapsed time: 1.58 sec.
    ## Running LIONESS for sample 52:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5692521036196545
    ## step: 1, hamming: 0.2570198102048242
    ## step: 2, hamming: 0.17147459273488225
    ## step: 3, hamming: 0.12831653064747084
    ## step: 4, hamming: 0.10104890712720005
    ## step: 5, hamming: 0.08184782128507982
    ## step: 6, hamming: 0.06744218427755197
    ## step: 7, hamming: 0.056154956204033754
    ## step: 8, hamming: 0.047041345555800085
    ## step: 9, hamming: 0.03953818644022292
    ## step: 10, hamming: 0.03328042160780359
    ## step: 11, hamming: 0.02802047132714791
    ## step: 12, hamming: 0.023579633013824368
    ## step: 13, hamming: 0.019822447059248724
    ## step: 14, hamming: 0.016642192596607566
    ## step: 15, hamming: 0.013951841379221027
    ## step: 16, hamming: 0.01167855233750631
    ## step: 17, hamming: 0.009760658722936938
    ## step: 18, hamming: 0.008145357270395706
    ## step: 19, hamming: 0.006787454920977683
    ## step: 20, hamming: 0.005648054052921051
    ## step: 21, hamming: 0.004693738350680265
    ## step: 22, hamming: 0.0038958472777327305
    ## step: 23, hamming: 0.003229872034112212
    ## step: 24, hamming: 0.00267487161424214
    ## step: 25, hamming: 0.0022130421134730306
    ## step: 26, hamming: 0.001829269788021971
    ## step: 27, hamming: 0.001510770139789251
    ## step: 28, hamming: 0.0012467557163035044
    ## step: 29, hamming: 0.0010281453319278466
    ## step: 30, hamming: 0.0008473122890817678
    ##   Elapsed time: 1.57 sec.
    ## Running LIONESS for sample 53:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.06 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5689723491706463
    ## step: 1, hamming: 0.25686211218185756
    ## step: 2, hamming: 0.17136634066999326
    ## step: 3, hamming: 0.12824322426361554
    ## step: 4, hamming: 0.10100225116651139
    ## step: 5, hamming: 0.08181743747933899
    ## step: 6, hamming: 0.06742320044203262
    ## step: 7, hamming: 0.05614231298996748
    ## step: 8, hamming: 0.04703409944242968
    ## step: 9, hamming: 0.03953440182136463
    ## step: 10, hamming: 0.03327887072921577
    ## step: 11, hamming: 0.02802050746591962
    ## step: 12, hamming: 0.023580450974351047
    ## step: 13, hamming: 0.019823904665976895
    ## step: 14, hamming: 0.01664384052560436
    ## step: 15, hamming: 0.01395349715764583
    ## step: 16, hamming: 0.011680190075861954
    ## step: 17, hamming: 0.009762230966608321
    ## step: 18, hamming: 0.008146843982404808
    ## step: 19, hamming: 0.006788795692336968
    ## step: 20, hamming: 0.00564924032704955
    ## step: 21, hamming: 0.004694781592801189
    ## step: 22, hamming: 0.003896764665696745
    ## step: 23, hamming: 0.0032306670028835684
    ## step: 24, hamming: 0.002675559880353851
    ## step: 25, hamming: 0.002213632381971068
    ## step: 26, hamming: 0.0018297736459965896
    ## step: 27, hamming: 0.0015111997622029474
    ## step: 28, hamming: 0.0012471204913540922
    ## step: 29, hamming: 0.0010284532532420288
    ## step: 30, hamming: 0.0008475713482588507
    ##   Elapsed time: 1.66 sec.
    ## Running LIONESS for sample 54:
    ## Computing coexpression network:
    ##   Elapsed time: 0.01 sec.
    ## Normalizing networks:
    ##   Elapsed time: 0.07 sec.
    ## Inferring LIONESS network:
    ## step: 0, hamming: 0.5690288259786744
    ## step: 1, hamming: 0.2569698956798134
    ## step: 2, hamming: 0.17144494068502075
    ## step: 3, hamming: 0.12829705926547505
    ## step: 4, hamming: 0.10104279047430417
    ## step: 5, hamming: 0.08185000504925406
    ## step: 6, hamming: 0.06745010457260062
    ## step: 7, hamming: 0.05616481349016388
    ## step: 8, hamming: 0.047053837763068936
    ## step: 9, hamming: 0.039551366460499414
    ## step: 10, hamming: 0.03329348230970998
    ## step: 11, hamming: 0.028033153874911017
    ## step: 12, hamming: 0.023591427712468322
    ## step: 13, hamming: 0.019833349411515343
    ## step: 14, hamming: 0.016652116954226318
    ## step: 15, hamming: 0.013960704896383335
    ## step: 16, hamming: 0.011686429441365255
    ## step: 17, hamming: 0.009767566386643174
    ## step: 18, hamming: 0.008151365691216269
    ## step: 19, hamming: 0.006792630212949
    ## step: 20, hamming: 0.005652487054357302
    ## step: 21, hamming: 0.004697527978267058
    ## step: 22, hamming: 0.0038990791925339425
    ## step: 23, hamming: 0.003232607033381219
    ## step: 24, hamming: 0.002677182960926012
    ## step: 25, hamming: 0.0022149891895108546
    ## step: 26, hamming: 0.001830907671379209
    ## step: 27, hamming: 0.0015121463000610058
    ## step: 28, hamming: 0.0012479087491845276
    ## step: 29, hamming: 0.001029108762177182
    ## step: 30, hamming: 0.0008481150026936276
    ##   Elapsed time: 1.65 sec.

``` r
  saveRDS(lion, lioness_rds)
lion <- readRDS(lioness_rds)

# one column per sample (in expression-file order) + `tf` and `gene`
edge_id <- tibble(
  TF = sub("^reg_", "", as.character(lion$tf)),
  Gene = sub("^tar_", "", as.character(lion$gene))
)
lion_mat <- lion %>%
  select(-tf, -gene) %>%
  mutate(across(everything(), ~ as.numeric(unlist(.x)))) %>%
  as.matrix()
colnames(lion_mat) <- sample_info$sample
rownames(lion_mat) <- paste(edge_id$TF, edge_id$Gene, sep = "|")

# Sample-level TF targeting (out-degree) and gene targeting (in-degree)
tf_score <- rowsum(lion_mat, edge_id$TF)     # TF x sample
gene_score <- rowsum(lion_mat, edge_id$Gene) # gene x sample

group <- sample_info$group
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

contr <- makeContrasts(
  h12 = Inhibitor_12h - Control_12h,
  h24 = Inhibitor_24h - Control_24h,
  h48 = Inhibitor_48h - Control_48h,
  overall = (Inhibitor_12h + Inhibitor_24h + Inhibitor_48h -
             Control_12h - Control_24h - Control_48h) / 3,
  levels = design
)
contrast_label <- c(h12 = "12h", h24 = "24h", h48 = "48h", overall = "overall")
contrast_levels <- unname(contrast_label)

run_limma <- function(mat, id_name) {
  fit <- eBayes(contrasts.fit(lmFit(mat, design), contr))
  map_dfr(colnames(contr), function(cn) {
    topTable(fit, coef = cn, number = Inf, sort.by = "none") %>%
      rownames_to_column(id_name) %>%
      mutate(contrast = factor(contrast_label[[cn]], levels = contrast_levels))
  })
}

tf_de <- run_limma(tf_score, "TF") %>%
  rename(delta_score = logFC) %>%
  mutate(
    direction = if_else(delta_score > 0, "Higher in Inhibitor", "Higher in Control"),
    significant = adj.P.Val < FDR_CUT
  ) %>%
  arrange(contrast, P.Value)
save_result(tf_de, "differential_TF_targeting")

tf_de %>% filter(significant) %>% count(contrast, direction)
```

    ##   contrast           direction n
    ## 1      48h   Higher in Control 3
    ## 2      48h Higher in Inhibitor 1

``` r
tf_volcano <- tf_de %>%
  filter(contrast != "overall") %>%
  mutate(time = factor(contrast, 
                       levels = c("12h", "24h", "48h")),
         status = case_when(significant & delta_score > 0 ~ "Up",
                            significant & delta_score < 0 ~ "Down",
                            TRUE ~ "NS"),
         status = factor(status, 
                         levels = c("Up", "NS", "Down")))

p_volcano <- ggplot(tf_volcano, 
       aes(delta_score, 
           -log10(adj.P.Val), 
           colour = status)) +
  geom_point(size = 1.5, 
             alpha = 0.8) +
  geom_text_repel(data = filter(tf_volcano, status != "NS"),
                  aes(label = TF),
                  colour = "black",
                  size = 3,
                  max.overlaps = Inf) +
  geom_hline(yintercept = -log10(FDR_CUT), 
             linetype = "dashed", 
             colour = "grey50") +
  geom_vline(xintercept = 0, 
             colour = "black") +
  facet_wrap(~ time) +
  scale_colour_manual(values = c(Up = "firebrick", 
                                 NS = "grey70", 
                                 Down = "steelblue")) +
  labs(x = "Δ TF targeting score", y = "-log10(FDR)", colour = NULL) +
  theme_classic() +
  theme(strip.background = element_rect(colour = "black"))

p_volcano
```

![](03_NetworkAnalysis_files/figure-gfm/lioness-1.png)<!-- -->

``` r
ggsave(here("02_figures", "step3_diffTF_volcano.png"), p_volcano,
       width = 10, 
       height = 4)

tf_hits <- tf_de %>%
  filter(significant)

tf_hits %>%
  select(contrast, TF, delta_score, adj.P.Val, direction)
```

    ##   contrast      TF delta_score    adj.P.Val           direction
    ## 1      48h Rv2282c    35.87663 0.0001202503 Higher in Inhibitor
    ## 2      48h Rv3597c   -75.35033 0.0160994243   Higher in Control
    ## 3      48h Rv1985c  -101.38856 0.0216099032   Higher in Control
    ## 4      48h  Rv2359   -37.11292 0.0355792239   Higher in Control

``` r
# Edge-level differential test, restricted to edges from the differential TFs
hit_rows <- edge_id$TF %in% tf_hits$TF
edge_de <- run_limma(lion_mat[hit_rows, , drop = FALSE], "edge") %>%
  separate(edge, 
           into = c("TF", "Gene"), 
           sep = "\\|") %>%
  semi_join(tf_hits, 
            by = c("contrast", "TF")) %>%
  group_by(contrast, TF) %>%
  mutate(edge_FDR = p.adjust(P.Value, method = "BH")) %>%
  ungroup() %>%
  rename(delta_edge = logFC)
save_result(edge_de, "hitTF_edge_statistics")

# Target gene sets: edges significantly stronger (gained) or weaker (lost) in inhibitor
tf_target_sets <- edge_de %>%
  filter(edge_FDR < FDR_CUT) %>%
  mutate(edge_change = if_else(delta_edge > 0, 
                               "gained_in_Inhibitor", 
                               "lost_in_Inhibitor")) %>%
  select(contrast, TF, Gene, edge_change, delta_edge, t, P.Value, edge_FDR) %>%
  arrange(contrast, TF, edge_change, edge_FDR)
save_result(tf_target_sets, "TF_target_gene_sets")

# Summary: one row per TF x contrast, with numbers of gained/lost targets and the 10 most strongly changed targets in each direction
tf_target_summary <- tf_target_sets %>%
  group_by(contrast, TF, edge_change) %>%
  summarise(n_targets = n(),
            top_targets = paste(head(Gene[order(-abs(t))], TOP_TARGETS), collapse = ", "),
            .groups = "drop") %>%
  pivot_wider(names_from = edge_change,
              values_from = c(n_targets, top_targets),
              values_fill = list(n_targets = 0L, top_targets = "")) %>%
  right_join(tf_hits %>% 
               select(contrast, TF, delta_score, direction, adj.P.Val),
             by = c("contrast", "TF")) %>%
  arrange(contrast, adj.P.Val)

save_result(tf_target_summary, "TF_target_gene_sets_summary")
knitr::kable(tf_target_summary, digits = 3)
```

| contrast | TF | n_targets_gained_in_Inhibitor | n_targets_lost_in_Inhibitor | top_targets_gained_in_Inhibitor | top_targets_lost_in_Inhibitor | delta_score | direction | adj.P.Val |
|:---|:---|---:|---:|:---|:---|---:|:---|---:|
| 48h | Rv2282c | 656 | 499 | Rv1477, Rv1835c, Rv0317c, Rv2770c, Rv3783, Rv1504c, Rv1830, Rv3749c, Rv2594c, Rv2567 | Rv0211, Rv1386, Rv1352, Rv3087, Rv2729c, Rv0916c, Rv3532, Rv3248c, Rv1635c, Rv0045c | 35.877 | Higher in Inhibitor | 0.000 |
| 48h | Rv3597c | 999 | 1050 | Rv2493, Rv0997, Rv3248c, Rv0821c, Rv0608, Rv1326c, Rv3245c, Rv3568c, Rv2500c, Rv1043c | Rv3045, Rv1590, Rv3584, Rv3400, Rv2287, Rv3303c, Rv1024, Rv0523c, Rv0317c, Rv1484 | -75.350 | Higher in Control | 0.016 |
| 48h | Rv1985c | 965 | 1034 | Rv2706c, Rv1128c, Rv1148c, Rv3785, Rv1635c, Rv0997, Rv2865, Rv1326c, Rv0711, Rv2323c | Rv3479, Rv0104, Rv0165c, Rv3478, Rv1904, Rv1096, Rv0167, Rv1552, Rv3726, Rv0356c | -101.389 | Higher in Control | 0.022 |
| 48h | Rv2359 | 869 | 947 | Rv2705c, Rv1052, Rv3863, Rv3864, Rv1730c, Rv3870, Rv2326c, Rv2470, Rv0826, Rv1128c | Rv1477, Rv3500c, Rv1478, Rv3892c, Rv2187, Rv3803c, Rv0502, Rv0310c, Rv2357c, Rv3558 | -37.113 | Higher in Control | 0.036 |

``` r
# Differential network: hit TFs and their most strongly changed targets
# Squares = TFs (red = higher targeting in inhibitor, blue = higher in control)
# Edges: red = gained in inhibitor, blue = lost in inhibitor; width = |change in edge weight|
for (ctr in unique(as.character(tf_hits$contrast))) {
  tfs <- tf_hits %>%
    filter(contrast == ctr) %>%
    slice_min(P.Value, 
              n = TOP_TF, 
              with_ties = FALSE)

  edges <- edge_de %>%
    filter(contrast == ctr, 
           TF %in% tfs$TF, 
           edge_FDR < FDR_CUT) %>%
    group_by(TF) %>%
    slice_max(abs(t), 
              n = TOP_TARGETS, 
              with_ties = FALSE) %>%
    ungroup() %>%
    transmute(from = paste0("TF:", TF),
              to = paste0("Gene:", Gene),
              delta = delta_edge)

  if (nrow(edges) == 0) next

  g <- graph_from_data_frame(edges, directed = TRUE)
  V(g)$type <- startsWith(V(g)$name, "TF:")
  tf_up <- setNames(tfs$delta_score > 0, paste0("TF:", tfs$TF))
  V(g)$color <- "lightgrey"
  V(g)$color[V(g)$type] <- ifelse(tf_up[V(g)$name[V(g)$type]], "firebrick", "steelblue")
  V(g)$label <- sub("^(TF:|Gene:)", "", V(g)$name)

  set.seed(280)
  network_layout <- layout_with_fr(g, 
                                   weights = NA, 
                                   niter = 2000)

  png(here("02_figures", paste0("step3_diff_network_", ctr, ".png")),
      width = 2400, 
      height = 2000, 
      res = 300)
  par(mfrow = c(1, 1), mar = c(2, 2, 3, 2))
  plot(
    g,
    layout = network_layout,
    vertex.shape = ifelse(V(g)$type, "square", "circle"),
    vertex.size = ifelse(V(g)$type, 12, 4),
    vertex.label.cex = ifelse(V(g)$type, 0.9, 0.7),
    vertex.label.color = "black",
    vertex.label.dist = ifelse(V(g)$type, 0, 1.5),
    vertex.frame.color = NA,
    edge.color = adjustcolor(ifelse(E(g)$delta > 0, "firebrick", "steelblue"), 
                             alpha.f = 0.6),
    edge.width = 0.5 + 3 * abs(E(g)$delta) / max(abs(E(g)$delta)),
    edge.arrow.size = 0.15,
    margin = 0.15,
    main = paste(ctr, "- Differentially active TFs and their changed targets")
  )
  legend(
    "topleft",
    legend = c("TF higher in Inhibitor", "TF higher in Control", "Target gene",
               "Edge gained in Inhibitor", "Edge lost in Inhibitor"),
    col = c("firebrick", "steelblue", "lightgrey", "firebrick", "steelblue"),
    pch = c(15, 15, 19, NA, NA),
    lty = c(NA, NA, NA, 1, 1),
    lwd = 2,
    bty = "n",
    cex = 0.7
  )
  dev.off()
}
  
diff_network_files <- file.path("..", "02_figures",
                                paste0("step3_diff_network_",
                                       unique(as.character(tf_hits$contrast)), ".png"))
knitr::include_graphics(diff_network_files)
```

<img src="../02_figures/step3_diff_network_48h.png" width="768" /> Of
the 143 TFs in the network, none showed differential targeting at 12h or
24h. At 48h, four TFs were differentially active at FDR \< 0.05:
Rv2282c, Rv1985c, Rv3597c and Rv2359. At the edge level, each TF had
many significantly changed targets (edge FDR \< 0.05). The most strongly
upregulated DE genes (Rv0076c, Rv0077c, Rv1772, Rv1773c, Rv2710) gained
edges from Rv1985c, Rv3597c and Rv2359 and lost edges from Rv2282c.

##### 5. GSEA of genes regulated by differentially active TFs

``` r
kegg <- readRDS(kegg_file)

pathways_net <- kegg$gene.pathway %>%             
  left_join(kegg$pathway.names, by = "PathwayID") %>%     
  filter(GeneID %in% common_genes) %>%                   
  group_by(Description) %>%                                  
  summarise(genes = list(GeneID)) %>%                   
  filter(lengths(genes) >= 10) %>%                      
  deframe()                                             

# Run GSEA separately for each differentially active TF
# Ranking: moderated t of the edge from that TF to each gene (Inhibitor - Control)
tf_gsea <- edge_de %>%
  group_by(contrast, TF) %>%  
  group_modify(function(d, key) {
    stats <- d %>%
      select(Gene, t) %>%
      deframe()                                       
    fgsea(pathways_net, stats, minSize = 10, maxSize = 500) %>%  # test whether each pathway's genes sit near the top or bottom
      as_tibble() %>%
      mutate(leadingEdge = map_chr(leadingEdge, paste, collapse = ";"))
  }) %>%
  ungroup() %>%
  arrange(contrast, TF, padj)
write_csv(tf_gsea, here("03_results", "step3_GSEA_KEGG_TF_specific.csv"))

# Significant TF-pathway associations
tf_gsea %>%
  filter(padj < 0.05) %>%
  select(contrast, TF, pathway, NES, padj, size)
```

    ## # A tibble: 37 × 6
    ##    contrast TF      pathway                                    NES    padj  size
    ##    <fct>    <chr>   <chr>                                    <dbl>   <dbl> <int>
    ##  1 48h      Rv1985c Ribosome                                 -2.78 2.95e-8    45
    ##  2 48h      Rv1985c Oxidative phosphorylation                -2.32 3.06e-4    30
    ##  3 48h      Rv1985c Mycolic acid biosynthesis                -2.10 1.11e-2    29
    ##  4 48h      Rv1985c Valine, leucine and isoleucine degradat…  2.01 1.87e-2    28
    ##  5 48h      Rv1985c ABC transporters                         -1.77 2.37e-2    48
    ##  6 48h      Rv2282c Ribosome                                  2.54 5.52e-7    45
    ##  7 48h      Rv2282c Microbial metabolism in diverse environ… -1.97 3.81e-5   135
    ##  8 48h      Rv2282c Valine, leucine and isoleucine degradat… -2.29 6.42e-4    28
    ##  9 48h      Rv2282c Propanoate metabolism                    -2.19 3.88e-3    19
    ## 10 48h      Rv2282c Benzoate degradation                     -2.12 1.04e-2    18
    ## # ℹ 27 more rows

``` r
top_paths_tf <- tf_gsea %>%
  filter(padj < 0.05) %>%
  distinct(pathway) %>% 
  pull(pathway)

# Order pathways by their mean NES across TFs, from most lost (bottom) to most gained (top)
path_order_tf <- tf_gsea %>%
  filter(pathway %in% top_paths_tf) %>%
  group_by(pathway) %>%
  summarise(mean_NES = mean(NES)) %>%
  arrange(mean_NES) %>%
  pull(pathway)

# Plot data: all differentially active TFs for each significant pathway
gp_tf <- tf_gsea %>%
    filter(pathway %in% top_paths_tf) %>% 
    mutate(pathway = factor(pathway, levels = path_order_tf)) 

p_gsea_tf <- ggplot(gp_tf, aes(TF, 
                                 pathway, 
                                 color = NES, 
                                 size = -log10(padj))) +
    geom_point() + 
    geom_point(data = filter(gp_tf, padj < 0.05),
               shape = 1, 
               color = "black", 
               stroke = 0.6) +
    facet_wrap(~ contrast) +
    scale_color_gradient2(low = "steelblue", 
                          mid = "grey90", 
                          high = "firebrick",
                          midpoint = 0) +
    labs(title = "KEGG GSEA of TF target rankings: inhibitor vs. control", subtitle = "Black ring = padj < 0.05",
         x = NULL, y = NULL, size = "-log10 padj") +
    theme_bw()
  p_gsea_tf 
```

![](03_NetworkAnalysis_files/figure-gfm/pathways-1.png)<!-- -->

``` r
ggsave(here("02_figures", "step3_GSEA_TF_specific_dotplot.png"), p_gsea_tf,
         width = 8, 
         height = max(4, 0.3 * length(top_paths_tf) + 2), 
         dpi = 300)
```

We found significant pathways (padj \< 0.05) for all four TFs: 13 for
Rv2282c, 10 for Rv2359, 9 for Rv3597c and 5 for Rv1985c. The strongest
result for every TF was the ribosome. The three TFs with lower targeting
in the inhibitor condition (Rv1985c, Rv3597c, Rv2359) shared a common
pattern: they lost regulation of ribosome, oxidative phosphorylation and
ABC transporter genes (and mycolic acid biosynthesis for Rv1985c and
Rv3597c), and they gained regulation of catabolic pathways, most
consistently valine, leucine and isoleucine degradation, and sulfur
metabolism for Rv3597c and Rv2359. Rv2282c, the only TF with higher
targeting, showed the opposite: it gained regulation of ribosome,
oxidative phosphorylation, peptidoglycan biosynthesis and
glycerophospholipid metabolism, and lost regulation of several
degradation pathways (amino acid, fatty acid, propanoate, benzoate and
steroid degradation).

##### 6. Concordance between expression and network results

``` r
pathway_concord <- tf_gsea %>%
  filter(contrast %in% times) %>%
  transmute(time = as.character(contrast),
            TF,
            pathway,
            NES_network = NES,
            padj_network = padj) %>%
  inner_join(expression_gsea %>%
               select(time, pathway, NES_expression = NES, padj_expression = padj),
             by = c("time", "pathway")) %>%
  mutate(category = case_when(
           padj_expression < 0.05 & padj_network < 0.05 ~ "Both",
           padj_network < 0.05 ~ "Network only",
           padj_expression < 0.05 ~ "Expression only",
           TRUE ~ "NS"),
         category = factor(category,
                           levels = c("Both", "Network only", "Expression only", "NS")))
write_csv(pathway_concord, here("03_results", "step3_concordance_pathway.csv"))

pathway_concord_stats <- pathway_concord %>%
  group_by(time, TF) %>%
  summarise(n_pathways = n(), 
            spearman_rho = cor(NES_expression, NES_network, method = "spearman"),
            spearman_p = cor.test(NES_expression, NES_network,
                                  method = "spearman", exact = FALSE)$p.value,
            n_both = sum(category == "Both"),
            n_network_only = sum(category == "Network only"),
            n_expression_only = sum(category == "Expression only"),
            .groups = "drop")
write_csv(pathway_concord_stats, here("03_results", "step3_concordance_pathway_stats.csv"))
pathway_concord_stats
```

    ## # A tibble: 4 × 8
    ##   time  TF      n_pathways spearman_rho spearman_p n_both n_network_only
    ##   <chr> <chr>        <int>        <dbl>      <dbl>  <int>          <int>
    ## 1 48h   Rv1985c         63        0.825   1.01e-16      4              1
    ## 2 48h   Rv2282c         63       -0.641   1.51e- 8      2             11
    ## 3 48h   Rv2359          63        0.717   3.83e-11      3              7
    ## 4 48h   Rv3597c         63        0.823   1.26e-16      5              4
    ## # ℹ 1 more variable: n_expression_only <int>

``` r
p_concord <- ggplot(pathway_concord, aes(NES_expression,
                                         NES_network,
                                         color = category)) +
  geom_hline(yintercept = 0,
             color = "grey70") +
  geom_vline(xintercept = 0,
             color = "grey70") +
  geom_point(size = 2,
             alpha = 0.8) +
  facet_wrap(~ TF) +                                         # one panel per differentially active TF
  scale_color_manual(values = c("Both" = "purple3",
                                "Network only" = "firebrick",
                                "Expression only" = "steelblue",
                                "NS" = "grey75"),
                     drop = FALSE) +
  labs(title = "KEGG pathway enrichment: gene expression vs. TF regulatory network (48h)",
       x = "NES (gene expression)", y = "NES (TF-specific GSEA)", color = NULL) +
  theme_bw()
p_concord
```

![](03_NetworkAnalysis_files/figure-gfm/pathway-concordance-1.png)<!-- -->

``` r
ggsave(here("02_figures", "step3_concordance_pathway.png"), p_concord,
       width = 8,
       height = 6,
       dpi = 300)

# Do the differentially active TFs regulate DE genes?
TOP_N_TARGETS <- 100
universe <- intersect(common_genes, unique(res_all$gene)) #genes in both the network and the DE table

res_all <- res_all %>%
  mutate(time = if_else(str_ends(as.character(time), "h"),   # make time match "48h"
                        as.character(time), 
                        paste0(time, "h")),
         is_DE = adj.P.Val < FDR_CUT & abs(logFC) >= LFC_MIN)  # same DE definition as Step 2

# DE genes per time point
de_by_time <- res_all %>%
  filter(is_DE, gene %in% universe) %>%
  group_by(time) %>%
  summarise(de = list(unique(gene)), .groups = "drop") %>%
  deframe()

# Changed targets: the TOP_N_TARGETS edges with the largest |t| for each TF
# (edge FDR < 0.05 kept 46-82% of all genes, too broad for an overlap test)
changed_targets <- edge_de %>%
  filter(Gene %in% universe) %>%
  group_by(contrast, TF) %>%
  slice_max(abs(t), n = TOP_N_TARGETS, with_ties = FALSE) %>%  # strongest changes for each TF
  ungroup()

tf_de_overlap <- tf_hits %>%
  distinct(contrast, TF, direction) %>%
  mutate(time = as.character(contrast),
         targets = map2(contrast, TF, function(ctr, tf) {
           changed_targets$Gene[changed_targets$contrast == ctr & changed_targets$TF == tf]
         }),
         de = map(time, ~ de_by_time[[.x]]),                 # DE genes at the same time point
         n_targets = lengths(targets),                       # number of changed targets
         n_DE_targets = map2_int(targets, de, ~ length(intersect(.x, .y))),  # targets that are DE
         pct_DE_targets = 100 * n_DE_targets / n_targets,
         pct_DE_background = 100 * lengths(de) / length(universe),          # % DE among all network genes
         p_value = pmap_dbl(list(n_DE_targets, n_targets, lengths(de)), function(a, n, k) {
           fisher.test(matrix(c(a, n - a, k - a, length(universe) - n - k + a), nrow = 2),
                       alternative = "greater")$p.value     # are DE genes over-represented among the targets?
         }),
         padj = p.adjust(p_value, method = "BH"),            # correct across TFs
         DE_targets = map2_chr(targets, de, ~ paste(intersect(.x, .y), collapse = ";"))) %>%
  select(-targets, -de)
write_csv(tf_de_overlap, here("03_results", "step3_concordance_TF_targets_DE.csv"))
tf_de_overlap %>% select(-DE_targets)
```

    ##   contrast      TF           direction time n_targets n_DE_targets
    ## 1      48h Rv2282c Higher in Inhibitor  48h       100           36
    ## 2      48h Rv3597c   Higher in Control  48h       100           75
    ## 3      48h Rv1985c   Higher in Control  48h       100           89
    ## 4      48h  Rv2359   Higher in Control  48h       100           57
    ##   pct_DE_targets pct_DE_background      p_value         padj
    ## 1             36          35.98561 5.374790e-01 5.374790e-01
    ## 2             75          35.98561 5.548038e-16 1.109608e-15
    ## 3             89          35.98561 2.784935e-29 1.113974e-28
    ## 4             57          35.98561 1.006673e-05 1.342230e-05

``` r
# Bar plot: % of each TF's changed targets that are DE, vs. background (dashed line)
p_tf_de <- ggplot(tf_de_overlap, aes(TF,
                                     pct_DE_targets,
                                     fill = direction)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = tf_de_overlap$pct_DE_background[1],
             linetype = "dashed",
             color = "grey40") +
  geom_text(aes(label = paste0(n_DE_targets, "/", n_targets)),
            vjust = -0.4,
            size = 3) +
  scale_fill_manual(values = c("Higher in Inhibitor" = "firebrick",
                               "Higher in Control" = "steelblue")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "DE genes among the top 100 changed targets of differentially active TFs (48h)",
       subtitle = "Dashed line = % DE among all network genes",
       x = NULL, y = "% of targets that are DE", fill = NULL) +
  theme_bw()
p_tf_de
```

![](03_NetworkAnalysis_files/figure-gfm/pathway-concordance-2.png)<!-- -->

``` r
ggsave(here("02_figures", "step3_concordance_TF_targets_DE.png"), p_tf_de,
       width = 7,
       height = 4,
       dpi = 300)
```

At the pathway level, the TF-specific network GSEA was strongly
correlated with the expression GSEA at 48h across 63 KEGG pathways.
Ribosome and oxidative phosphorylation were significant in both analyses
for all four TFs, and mycolic acid biosynthesis and ABC transporters for
most of them. Each TF also had pathways that were significant only in
the network analysis. These were mostly catabolic: valine, leucine and
isoleucine degradation for all four TFs, and propanoate, benzoate and
lysine degradation, sulfur metabolism and glycerophospholipid metabolism
for several of them. In the other direction, DNA replication, mismatch
repair, the TCA cycle and carbon metabolism were significant only in the
expression analysis. At the gene level, the 100 most strongly changed
targets of three TFs were strongly enriched for 48h DE genes compared
with the 36% background: Rv1985c , Rv3597c and Rv2359. These targets
included the top upregulated genes Rv1772, Rv1773c and Rv2710. Overall,
the network largely captures the expression response and links three of
the four differentially active TFs to DE genes. It also adds information
that expression alone did not detect: changes in the regulation of
catabolic pathways whose expression did not change significantly.
