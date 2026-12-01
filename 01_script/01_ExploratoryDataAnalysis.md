01_ExploratoryDataAnalysis
================
Chenhan
2026-11-28

## 1. PCA

``` r
## setup: load data and build metadata
library(here); library(ggplot2); library(pheatmap); library(patchwork); library(limma)
```

    ## here() starts at /home/chenhan9/BST280_GP/BST-280

``` r
d <- here("data")                                   
read_mat <- function(f) as.matrix(read.delim(file.path(d, f), row.names = 1, check.names = FALSE))
lcpm_rb <- read_mat("tb_expression_log2cpm.txt")      

lcpm    <- read_mat("tb_expression_log2cpm_raw.txt")  

lcpm    <- lcpm[rownames(lcpm_rb), colnames(lcpm_rb)] 

stopifnot(identical(dimnames(lcpm), dimnames(lcpm_rb)))

s <- read.delim(file.path(d, "tb_samples.txt"))       

s <- s[match(colnames(lcpm), s$sample), ]             

stopifnot(identical(s$sample, colnames(lcpm)))
meta <- data.frame(sample = s$sample)
meta$treatment  <- factor(s$compound, levels = c("DMSO", "T4", "T10"))
meta$time       <- factor(paste0(s$time_hr, "hr"), levels = c("0hr","12hr","24hr","48hr"))
meta$experiment <- factor(s$experiment)

dir.create(here("02_figures"), showWarnings = FALSE)  
```

**Note on the batch-corrected matrix (`log2CPM.rm.batch`)**

`log2CPM.RData` from Young et al. (2021; Zenodo 3960874) contains two
matrices: `log2CPM` (uncorrected) and `log2CPM.rm.batch`
(batch-corrected; the same 3,974 genes x 69 samples in the same order).

The RNA-seq data come from Carette et al. (2018, *mBio* 9:e02333-17; GEO
GSE110508). *M. tuberculosis* H37Rv was treated with either an active
PknA/PknB kinase inhibitor or an inactive analogue (differing by one
N-methyl group, with no kinase or growth inhibition) at 20 µM, and
harvested at 12, 24 and 48 h, in 3 independent experiments x 3
replicates. In the sample names, T4 and T10 are these two compounds, and
DMSO samples are the 0 h vehicle baseline.

**Check 1: identifying the active compound (T4 vs. T10)**

``` r
# identify the active compound from the instructors' files (no dge.rdata)
inh  <- colnames(read_mat("tb_expression_inhibitor.txt"))
ctrl <- colnames(read_mat("tb_expression_control.txt"))
table(sub("_.*", "", inh)); table(sub("_.*", "", ctrl))   # inhibitor = all T4, control = all T10
```

    ## 
    ## T4 
    ## 27

    ## 
    ## T10 
    ##  27

``` r
unique(s[, c("compound", "treatment")])                   # how tb_samples labels each compound
```

    ##    compound treatment
    ## 1      DMSO      DMSO
    ## 16      T10   Control
    ## 43       T4 Inhibitor

**Check 2: reproducing the batch correction** We tried to rebuild the
matrix with limma’s `removeBatchEffect()`, removing experiment as batch,
in three ways: (A) protecting treatment x time, (B) with no design, and
(C) correcting each compound separately. We compared each adjustment
(corrected − raw) with the authors’ adjustment:

| Variant | r with authors’ adjustment | max abs. difference |
|----|----|----|
| A: experiment, protect treatment x time | 0.943 | 2.74 |
| B: experiment, no design | 0.940 | 2.75 |
| C: per compound | 0.881 | 2.87 |

Variant A fits best. Its median absolute difference from the authors’
matrix is 0.07 log2 units (75% of values \< 0.11), with rare values up
to 2.7. The authors’ correction is therefore the same kind (experiment
batch removed from all samples together), but with settings we could not
recover exactly. **We use the authors’ matrix as provided.**

**Our use:** We analyze both matrices: `log2CPM` to show the batch
effect in the raw data, and `log2CPM.rm.batch` to match the authors’
downstream input and to check that the correction removes batch
structure while keeping time and treatment effects.

``` r
library(limma)
group <- factor(paste(meta$treatment, meta$time, sep = "_"))   # biology to protect

# Variant A: remove experiment, protecting treatment x time
rbA <- removeBatchEffect(lcpm, batch = meta$experiment,
                         design = model.matrix(~ group))
# Variant B: remove experiment with no design
rbB <- removeBatchEffect(lcpm, batch = meta$experiment)

for (x in list(A = rbA, B = rbB)) {
  print(c(max_abs_diff = max(abs(x - lcpm_rb)),
          cor = cor(as.vector(x), as.vector(lcpm_rb))))
}
```

    ## max_abs_diff          cor 
    ##    2.7351064    0.9987833 
    ## max_abs_diff          cor 
    ##     2.750639     0.998672

``` r
adj_theirs <- lcpm_rb - lcpm
adj_A <- rbA - lcpm
adj_B <- rbB - lcpm

# Variant C: correct each compound separately (DMSO with T4)
rbC <- lcpm
for (g in list(meta$treatment != "T10", meta$treatment == "T10")) {
  rbC[, g] <- removeBatchEffect(lcpm[, g], batch = droplevels(meta$experiment[g]),
                                design = model.matrix(~ droplevels(group[g])))
}
adj_C <- rbC - lcpm

sapply(list(A = adj_A, B = adj_B, C = adj_C), function(a)
  c(cor_adjustment = cor(as.vector(a), as.vector(adj_theirs)),
    max_abs_diff   = max(abs(a - adj_theirs))))
```

    ##                        A        B         C
    ## cor_adjustment 0.9434639 0.940400 0.8805373
    ## max_abs_diff   2.7351064 2.750639 2.8677257

``` r
summary(as.vector(abs(rbA - lcpm_rb)))    # is 2.7 a rare outlier or typical?
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ## 0.00000 0.03100 0.06621 0.08146 0.11399 2.73511

#### 1.1. run PCA

``` r
## Colors (shared with the heatmap)
col_time <- c("0hr" = "#B8D8B0", "12hr" = "#8FD07A", "24hr" = "#5B9E3B", "48hr" = "#2F6A1F")
col_exp  <- c(exp6 = "#C8A2C8", exp8 = "#8E97C9", exp9 = "#5E4E6E")
shp_trt  <- c(DMSO = 16, T4 = 17, T10 = 15)   # circle, triangle, square

## PCA: raw vs batch-corrected
run_pca <- function(mat) {
  p <- prcomp(t(mat), center = TRUE, scale. = FALSE)  # samples as rows
  list(scores = cbind(meta, p$x[, 1:5]),
       varexp = round(100 * p$sdev^2 / sum(p$sdev^2), 1))
}
pca_raw <- run_pca(lcpm)
pca_rb  <- run_pca(lcpm_rb)

plot_pca <- function(pca, color, title) {
  pal <- if (color == "time") col_time else col_exp
  ggplot(pca$scores, aes(PC1, PC2, color = .data[[color]], shape = treatment)) +
    geom_point(size = 2.8, alpha = 0.9) +
    scale_color_manual(values = pal) +
    scale_shape_manual(values = shp_trt) +
    labs(title = title,
         x = paste0("PC1 (", pca$varexp[1], "%)"),
         y = paste0("PC2 (", pca$varexp[2], "%)")) +
    theme_bw()
}

# color by time
p_time <- (plot_pca(pca_raw, "time", "Raw: by time") +
           plot_pca(pca_rb,  "time", "Batch-corrected: by time")) +
          plot_layout(guides = "collect")
# color by experiment (batch)
p_batch <- (plot_pca(pca_raw, "experiment", "Raw: by experiment") +
            plot_pca(pca_rb,  "experiment", "Batch-corrected: by experiment")) +
           plot_layout(guides = "collect")
p_time; p_batch
```

![](01_ExploratoryDataAnalysis_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->![](01_ExploratoryDataAnalysis_files/figure-gfm/unnamed-chunk-5-2.png)<!-- -->

``` r
ggsave(here("02_figures", "step1_PCA_by_time.png"),  p_time,  width = 11, height = 4.5)
ggsave(here("02_figures", "step1_PCA_by_batch.png"), p_batch, width = 11, height = 4.5)
```

#### 1.2. get the numbers

``` r
## batch check: how much of each PC is explained by experiment, time, treatment
r2 <- function(pc, var, scores) summary(lm(scores[[pc]] ~ scores[[var]]))$r.squared

batch_tab <- do.call(rbind, lapply(1:5, function(i) {
  pc <- paste0("PC", i)
  data.frame(
    PC             = pc,
    varexp_raw     = pca_raw$varexp[i],
    varexp_corr    = pca_rb$varexp[i],
    R2_batch_raw   = r2(pc, "experiment", pca_raw$scores),
    R2_batch_corr  = r2(pc, "experiment", pca_rb$scores),
    R2_time_raw    = r2(pc, "time",       pca_raw$scores),
    R2_time_corr   = r2(pc, "time",       pca_rb$scores),
    R2_trt_raw     = r2(pc, "treatment",  pca_raw$scores),
    R2_trt_corr    = r2(pc, "treatment",  pca_rb$scores))
}))
batch_tab[, -1] <- round(batch_tab[, -1], 2)
batch_tab
```

    ##    PC varexp_raw varexp_corr R2_batch_raw R2_batch_corr R2_time_raw
    ## 1 PC1       48.9        38.1         0.61          0.01        0.34
    ## 2 PC2       22.7        29.6         0.04          0.00        0.31
    ## 3 PC3        6.5         7.4         0.28          0.00        0.24
    ## 4 PC4        4.9         4.8         0.13          0.00        0.12
    ## 5 PC5        3.0         3.2         0.26          0.00        0.18
    ##   R2_time_corr R2_trt_raw R2_trt_corr
    ## 1         0.74       0.35        0.79
    ## 2         0.19       0.68        0.61
    ## 3         0.06       0.20        0.07
    ## 4         0.55       0.16        0.21
    ## 5         0.02       0.16        0.01

``` r
dir.create(here("03_results"), showWarnings = FALSE)
write.csv(batch_tab, here("03_results", "step1_batch_check_R2.csv"), row.names = FALSE)
```

#### 1.3. what drives PC1 and PC2: gene loadings (batch-corrected)

``` r
## What drives PC1 and PC2: gene loadings (batch-corrected)
library(ggplot2); library(patchwork); library(limma)

p_rb <- prcomp(t(lcpm_rb), center = TRUE, scale. = FALSE)
loadings <- p_rb$rotation[, 1:2]
ve <- round(100 * p_rb$sdev^2 / sum(p_rb$sdev^2))          # CHANGED: % variance, used in titles

## top 50 DE genes at 48 h (T4 vs T10), computed by us with limma
## (the authors' dge.rdata is not in data/)
grp_tt <- factor(paste(meta$treatment, meta$time, sep = "_"))
des    <- model.matrix(~ 0 + grp_tt); colnames(des) <- levels(grp_tt)
fit    <- eBayes(contrasts.fit(lmFit(lcpm_rb, des),
                               makeContrasts(T4_48hr - T10_48hr, levels = des)))
tt      <- topTable(fit, number = Inf)
top_dge <- head(rownames(tt)[order(-abs(tt$logFC))], 50)

## top genes table for one PC
top_genes <- function(pc, n) {
  o <- order(-abs(loadings[, pc]))[1:n]
  data.frame(gene        = rownames(loadings)[o],
             loading     = round(loadings[o, pc], 3),
             direction   = ifelse(loadings[o, pc] > 0, "up", "down"),
             in_top50_DE = rownames(loadings)[o] %in% top_dge)
}
top_pc1 <- top_genes("PC1", 15); top_pc1
```

    ##            gene loading direction in_top50_DE
    ## Rv0077c Rv0077c   0.147        up        TRUE
    ## Rv2031c Rv2031c   0.135        up       FALSE
    ## Rv2030c Rv2030c   0.123        up       FALSE
    ## Rv3130c Rv3130c   0.120        up       FALSE
    ## Rv2624c Rv2624c   0.118        up       FALSE
    ## Rv2626c Rv2626c   0.114        up       FALSE
    ## Rv1738   Rv1738   0.109        up       FALSE
    ## Rv2029c Rv2029c   0.106        up       FALSE
    ## Rv2623   Rv2623   0.104        up       FALSE
    ## Rv2625c Rv2625c   0.095        up       FALSE
    ## Rv2032   Rv2032   0.095        up       FALSE
    ## Rv3131   Rv3131   0.093        up       FALSE
    ## Rv1806   Rv1806   0.089        up        TRUE
    ## Rv2034   Rv2034   0.088        up        TRUE
    ## Rv0251c Rv0251c   0.088        up        TRUE

``` r
top_pc2 <- top_genes("PC2", 15); top_pc2
```

    ##            gene loading direction in_top50_DE
    ## Rv1057   Rv1057   0.090        up        TRUE
    ## Rv0077c Rv0077c   0.080        up        TRUE
    ## Rv3161c Rv3161c   0.075        up        TRUE
    ## Rv0841   Rv0841   0.065        up        TRUE
    ## Rv3160c Rv3160c   0.062        up       FALSE
    ## Rv3861   Rv3861   0.062        up        TRUE
    ## Rv0440   Rv0440  -0.057      down       FALSE
    ## Rv000X2 Rv000X2   0.057        up        TRUE
    ## Rv0967   Rv0967   0.057        up        TRUE
    ## Rv2031c Rv2031c  -0.056      down       FALSE
    ## Rv0969   Rv0969   0.056        up        TRUE
    ## Rv0847   Rv0847   0.055        up        TRUE
    ## Rv000X1 Rv000X1   0.054        up        TRUE
    ## Rv3862c Rv3862c   0.054        up        TRUE
    ## Rv3173c Rv3173c   0.054        up       FALSE

``` r
## overlap of PC2's top 50 genes with our top 50 DE genes        # CHANGED: was "authors'"
top50_pc2 <- top_genes("PC2", 50)$gene
overlap   <- intersect(top50_pc2, top_dge)
expected  <- 50 * 50 / nrow(loadings)
cat("Overlap:", length(overlap), "of 50 (expected by chance:", round(expected, 1), ")\n")
```

    ## Overlap: 27 of 50 (expected by chance: 0.6 )

``` r
## save tables
dir.create(here("03_results"), showWarnings = FALSE)
write.csv(top_pc1, here("03_results", "step1_top15_loadings_PC1.csv"), row.names = FALSE)
write.csv(top_pc2, here("03_results", "step1_top15_loadings_PC2.csv"), row.names = FALSE)
write.csv(data.frame(gene = overlap),
          here("03_results", "step1_PC2_top50_overlap_DE.csv"),    # CHANGED: file name
          row.names = FALSE)

## slide figure: top 15 loadings for PC1 and PC2
plot_load <- function(df, title, subtitle) {
  ggplot(df, aes(x = loading, y = reorder(gene, abs(loading)), fill = in_top50_DE)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = c(`TRUE` = "#C2601F", `FALSE` = "grey70"),
                      labels = c(`TRUE`  = "In top 50 DE (limma, T4 vs T10, 48 h)",  # CHANGED
                                 `FALSE` = "Not in top 50 DE"),                      # CHANGED
                      name = NULL) +
    labs(title = title, subtitle = subtitle, x = "Loading", y = NULL) +
    theme_minimal(base_size = 16) +
    theme(plot.title = element_text(face = "bold"),
          legend.position = "bottom", panel.grid.major.y = element_blank())
}

p_load <- plot_load(top_pc1, paste0("PC1 (", ve[1], "%): baseline vs. treated"),  # CHANGED: % auto
                    "DosR stress genes, up in both T4 and T10") +
          plot_load(top_pc2, paste0("PC2 (", ve[2], "%): T4 vs. T10"),            # CHANGED: % auto
                    paste0("Drug response: ", length(overlap),
                           "/50 top genes are also top 50 DE (~",                  # CHANGED: wording
                           round(expected, 1), " expected by chance)")) +
          plot_layout(guides = "collect") & theme(legend.position = "bottom")
p_load
```

![](01_ExploratoryDataAnalysis_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->

``` r
ggsave(here("02_figures", "step1_PC_loadings_top15.png"), p_load,
       width = 18, height = 7.5, dpi = 300, bg = "white")
```

## 2. heatmap

``` r
## Heatmap: top 500 most variable genes
top500 <- names(sort(apply(lcpm, 1, var), decreasing = TRUE))[1:500]
mat <- lcpm[top500, ]
mat <- mat - rowMeans(mat)                   # center each gene

ann <- meta[, c("treatment", "time", "experiment")]
rownames(ann) <- meta$sample
ord <- order(meta$treatment, meta$time, meta$experiment)
```

``` r
library(pheatmap)

# column annotations and colors
ann <- data.frame(treatment = meta$treatment, time = meta$time,
                  experiment = meta$experiment, row.names = meta$sample)
ann_colors <- list(
  treatment  = c(DMSO = "grey60", T4 = "#D55E00", T10 = "#593010"),
  time       = c("0hr" = "#ecf5eb", "12hr" = "#ade6a3", "24hr" = "#359e23", "48hr" = "#176b08"),
  experiment = c(exp6 = "#cfa1c9", exp8 = "#a1abcf", exp9 = "#634f70"))


library(grid)

make_heatmap <- function(m, title, file, shift_cm = 1) {
  top <- names(sort(apply(m, 1, var), decreasing = TRUE))[1:500]
  z <- m[top, ] - rowMeans(m[top, ])
  ord <- order(meta$treatment, meta$time, meta$experiment)

  p <- pheatmap(z[, ord], annotation_col = ann[ord, ], annotation_colors = ann_colors,
                cluster_cols = FALSE, cluster_rows = TRUE,
                clustering_method = "ward.D2",
                show_rownames = FALSE, show_colnames = FALSE,
                color = colorRampPalette(c("navy", "white", "firebrick"))(100),
                breaks = seq(-3, 3, length.out = 101),
                gaps_col = cumsum(table(meta$treatment)),
                main = title, silent = TRUE)          # build it, don't draw yet

  # move the color-scale legend down by shift_cm
  i <- which(p$gtable$layout$name == "legend")
  p$gtable$grobs[[i]] <- grobTree(p$gtable$grobs[[i]],
    vp = viewport(y = unit(0.5, "npc") - unit(shift_cm, "cm")))

  grid.newpage(); grid.draw(p$gtable)                 # show in HTML
  png(file, width = 9, height = 9, units = "in", res = 300)
  grid.draw(p$gtable); dev.off()                      # save PNG
}

make_heatmap(lcpm,    "Top 500 variable genes: raw log2CPM",
             here("02_figures", "step1_heatmap_top500_raw.png"))
```

![](01_ExploratoryDataAnalysis_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

    ## png 
    ##   2

``` r
make_heatmap(lcpm_rb, "Top 500 variable genes: batch-corrected log2CPM",
             here("02_figures", "step1_heatmap_top500_corrected.png"))
```

![](01_ExploratoryDataAnalysis_files/figure-gfm/unnamed-chunk-9-2.png)<!-- -->

    ## png 
    ##   2

## 3. clustering analysis - lab codes - not used

``` r
# 
# set.seed(2807)
# 
# ## helper: top 500 variable genes, centered, samples as rows
# prep_X <- function(m) {
#   top <- names(sort(apply(m, 1, var), decreasing = TRUE))[1:500]
#   t(m[top, ] - rowMeans(m[top, ]))
# }
# X_raw <- prep_X(lcpm)
# X_rb  <- prep_X(lcpm_rb)
# 
# ## Ward hierarchical clustering: raw vs corrected, side by side
# labs <- paste(meta$treatment, meta$time, meta$experiment)
# par(mfrow = c(1, 2))
# hc_raw <- hclust(dist(X_raw), method = "ward.D2")
# plot(hc_raw, labels = labs, cex = 0.4, main = "Ward: raw", xlab = "", sub = "")
# rect.hclust(hc_raw, k = 4, border = "red")
# hc_rb <- hclust(dist(X_rb), method = "ward.D2")
# plot(hc_rb, labels = labs, cex = 0.4, main = "Ward: batch-corrected", xlab = "", sub = "")
# rect.hclust(hc_rb, k = 4, border = "red")
# par(mfrow = c(1, 1))
# 
# grp_raw <- cutree(hc_raw, k = 4)
# grp_rb  <- cutree(hc_rb,  k = 4)
# 
# ## does it cluster by batch or biology?
# table(cluster = grp_raw, batch = meta$experiment)
# table(cluster = grp_rb,  batch = meta$experiment)
# table(cluster = grp_rb,  treatment = meta$treatment)
# table(cluster = grp_rb,  time = meta$time)
# 
# ## K-means: elbow plots on the first 10 PCs, raw vs corrected
# elbow <- function(X) {
#   pcs <- prcomp(X)$x[, 1:10]
#   sapply(1:10, function(k) kmeans(pcs, k, nstart = 25)$tot.withinss)
# }
# wss_raw <- elbow(X_raw)
# wss_rb  <- elbow(X_rb)
# par(mfrow = c(1, 2))
# plot(1:10, wss_raw, type = "b", main = "Elbow: raw",
#      xlab = "Number of clusters", ylab = "Within-groups SS")
# plot(1:10, wss_rb, type = "b", main = "Elbow: batch-corrected",
#      xlab = "Number of clusters", ylab = "Within-groups SS")
# par(mfrow = c(1, 1))
# 
# ## k-means with 4 clusters on corrected data
# km_rb <- kmeans(prcomp(X_rb)$x[, 1:10], centers = 4, nstart = 25)
# table(kmeans = km_rb$cluster, treatment = meta$treatment)
# table(kmeans = km_rb$cluster, batch     = meta$experiment)
# 
# ## do Ward and k-means agree?
# table(ward = grp_rb, kmeans = km_rb$cluster)
```

#### 3.1. adapting from lab codes

``` r
library(dendextend)
```

    ## 
    ## ---------------------
    ## Welcome to dendextend version 1.19.0
    ## Type citation('dendextend') for how to cite the package.
    ## 
    ## Type browseVignettes(package = 'dendextend') for the package vignette.
    ## The github page is: https://github.com/talgalili/dendextend/
    ## 
    ## Suggestions and bug-reports can be submitted at: https://github.com/talgalili/dendextend/issues
    ## You may ask questions at stackoverflow, use the r and dendextend tags: 
    ##   https://stackoverflow.com/questions/tagged/dendextend
    ## 
    ##  To suppress this message use:  suppressPackageStartupMessages(library(dendextend))
    ## ---------------------

    ## 
    ## Attaching package: 'dendextend'

    ## The following object is masked from 'package:stats':
    ## 
    ##     cutree

``` r
cols <- list(
  treatment  = c(DMSO = "grey60", T4 = "#C2601F", T10 = "#4E2C12"),
  time       = c("0hr" = "#EEF5EC", "12hr" = "#BDE3A8", "24hr" = "#5B9E3B", "48hr" = "#2F6A1F"),
  experiment = c(exp6 = "#C8A2C8", exp8 = "#A5ACD3", exp9 = "#5E4E6E"))

## one dendrogram with colored annotation bars
plot_dend <- function(m, title, k = 4, ymax = 190) {
  top <- names(sort(apply(m, 1, var), decreasing = TRUE))[1:500]
  X <- t(m[top, ] - rowMeans(m[top, ]))
  hc <- hclust(dist(X), method = "ward.D2")
  dend <- as.dendrogram(hc) |>
    set("labels", rep("", nrow(X))) |>
    color_branches(k = k)
  bars <- data.frame(treatment  = cols$treatment[as.character(meta$treatment)],
                     time       = cols$time[as.character(meta$time)],
                     experiment = cols$experiment[as.character(meta$experiment)])
  par(mar = c(8, 6, 3, 1))
  plot(dend, main = title, ylab = "Height", ylim = c(0, ymax), yaxt = "n")
  axis(2, at = c(0, 50, 100, 150, 190), las = 1)          # same ticks on both
  colored_bars(colors = bars, dend = dend, rowLabels = colnames(bars),
               y_shift = -0.04 * ymax,                    # gap below the tree
               y_scale =  0.15 * ymax,                    # height of the 3 bars
               cex.rowLabels = 0.9)                       # same label size
  invisible(cutree(hc, k = k))
}

## both trees side by side, same axis; returns cluster assignments
draw_both <- function(ymax = 190) {
  par(mfrow = c(1, 2))
  par(mfg = c(1, 1))
  g_raw <- plot_dend(lcpm,    "Raw log2CPM",             ymax = ymax)
  par(mfg = c(1, 2))
  g_rb  <- plot_dend(lcpm_rb, "Batch-corrected log2CPM", ymax = ymax)
  par(mfrow = c(1, 1))
  invisible(list(raw = g_raw, rb = g_rb))
}

grp <- draw_both()                                      # show in HTML
```

![](01_ExploratoryDataAnalysis_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

``` r
png(here("02_figures", "step1_cluster_raw_vs_corrected.png"),
    width = 14, height = 7, units = "in", res = 300)
draw_both()                                             # save PNG
dev.off()
```

    ## png 
    ##   2

``` r
grp_raw <- grp$raw
grp_rb  <- grp$rb

# how the 4 clusters line up with biology vs batch
table(cluster = grp_raw, experiment = meta$experiment)
```

    ##        experiment
    ## cluster exp6 exp8 exp9
    ##       1   12    9    0
    ##       2    0    6    8
    ##       3    0    0   16
    ##       4    9    9    0

``` r
table(cluster = grp_rb,  treatment  = meta$treatment)
```

    ##        treatment
    ## cluster DMSO T4 T10
    ##       1    3  0  27
    ##       2   12  0   0
    ##       3    0 18   0
    ##       4    0  9   0

``` r
table(cluster = grp_rb,  experiment = meta$experiment)
```

    ##        experiment
    ## cluster exp6 exp8 exp9
    ##       1   12    9    9
    ##       2    0    6    6
    ##       3    6    6    6
    ##       4    3    3    3
