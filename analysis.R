###############################################################################
# Project 1 - single-cell RNA-seq analysis of PBMC (Wilk et al. 2020, Seq-Well)
# Samples: COVID556, COVID557, COVID558 (COVID-19), HIP043 (healthy)
#
# Run from ~/scb-project1 inside the conda environment "single-cell"
#
# Structure:  Week 1 (Tasks 1-4)  - loading, metadata, raw-data summary
#             Week 2 (Tasks 5-6)  - QC, normalisation, doublets, merge/integration,
#                                   clustering, bonus (intronic fraction)
#             Week 3 (Tasks 7-8)  - SingleR, manual annotation, proportions,
#                                   differential expression
#             Week 4 (Tasks 9-11) - B-cell and monocyte sub-clustering and
#                                   trajectories, cell-cell communication
###############################################################################
setwd("~/scb-project1")
set.seed(42)   # fixed seed so that UMAP, clustering and doublet calls can be reproduced

###############################################################################
# WEEK 1
###############################################################################
# Week 1
dir <- "data/scratch/icbb/igunduz/SCB2526/project_1/final_data"
files <- list.files(dir, full.names = TRUE)
x <- readRDS(files[1])
class(x); names(x)
sapply(x, class)
sapply(x, dim)
x[[1]][1:3, 1:3]
library(Seurat); library(dplyr); library(ggplot2)

dir <- "data/scratch/icbb/igunduz/SCB2526/project_1/final_data"
sample_ids <- c("GSM4557329" = "COVID556",
                "GSM4557330" = "COVID557",
                "GSM4557331" = "COVID558",
                "GSM4557337" = "HIP043")

# raw matrices (exon, intron, spanning) per sample
raw_list <- lapply(names(sample_ids), function(gsm)
  readRDS(list.files(dir, pattern = gsm, full.names = TRUE)))
names(raw_list) <- sample_ids

# Seurat object per sample from the exonic matrix
seurat_list <- lapply(names(raw_list), function(s)
  CreateSeuratObject(counts = raw_list[[s]]$exon, project = s))
names(seurat_list) <- names(raw_list)

# Task 2: metadata from Table 1
sample_info <- data.frame(
  Sample    = c("COVID556", "COVID557", "COVID558", "HIP043"),
  Donor     = c("C2", "C3", "C4", "H4"),
  Sex       = "M",
  Condition = c("COVID", "COVID", "COVID", "Healthy"))

for (s in names(seurat_list)) {
  info <- sample_info[sample_info$Sample == s, ]
  seurat_list[[s]]$Sample    <- info$Sample
  seurat_list[[s]]$Donor     <- info$Donor
  seurat_list[[s]]$Sex       <- info$Sex
  seurat_list[[s]]$Condition <- info$Condition
}
head(seurat_list[[1]]@meta.data)
# UMIs per matrix, cells, genes, per sample
raw_summary <- do.call(rbind, lapply(names(raw_list), function(s) {
  data.frame(Sample = s,
             UMIs_exon     = sum(raw_list[[s]]$exon),
             UMIs_intron   = sum(raw_list[[s]]$intron),
             UMIs_spanning = sum(raw_list[[s]]$spanning),
             Cells = ncol(raw_list[[s]]$exon),
             Genes_exon = nrow(raw_list[[s]]$exon),
             Genes_intron = nrow(raw_list[[s]]$intron),
             Genes_spanning = nrow(raw_list[[s]]$spanning))
}))
print(raw_summary)

# metadata columns
colnames(seurat_list[[1]]@meta.data)

# histograms of UMIs per cell (log x axis)
meta_all <- do.call(rbind, lapply(seurat_list, function(o) o@meta.data))
p <- ggplot(meta_all, aes(nCount_RNA)) +
  geom_histogram(bins = 100) + scale_x_log10() +
  facet_wrap(~Sample) + labs(x = "UMIs per cell (log10)", y = "Cells")
ggsave("hist_umis.pdf", p, width = 8, height = 6)
p

saveRDS(seurat_list, "week1_objects.rds")

# ============================================================
###############################################################################
# Project 1 - Week 2, Task 5 (5.1 - 5.4): consolidated script
# Only the versions that worked are kept. Run from ~/scb-project1 inside the
# conda env "single-cell" (Seurat v4, DoubletFinder with *_v3 functions).
#
# MEMORY NOTE: on an 8 GB laptop the heavy sections (5.3 sweep/doublet run for
# COVID558 and 5.4 integration) were run as separate background jobs
# (Rscript ... &). The code below is identical, just in one file. Close other
# programs before running those sections.
###############################################################################
library(Seurat)
library(DoubletFinder)
library(ggplot2)
library(patchwork)

samples <- c("COVID556", "COVID557", "COVID558", "HIP043")

# ============================ 5.1 QC and filtering ===========================
seurat_list <- readRDS("week1_objects.rds")     # named list from Week 1

# 5.1.1 mitochondrial percentage (+ complexity used as an extra QC metric)
for (s in samples) {
  seurat_list[[s]][["percent.mt"]] <-
    PercentageFeatureSet(seurat_list[[s]], pattern = "^MT-")
  m <- seurat_list[[s]]@meta.data
  seurat_list[[s]]$complexity <- log10(m$nFeature_RNA) / log10(m$nCount_RNA)
}
cells_before <- sapply(seurat_list[samples], ncol)

# 5.1.2 QC plots
# (a) violins, log scale for genes and UMIs
pdf("qc_violins.pdf", width = 10, height = 4)
for (s in samples) {
  p1 <- VlnPlot(seurat_list[[s]], features = c("nFeature_RNA", "nCount_RNA"),
                log = TRUE, pt.size = 0, group.by = "Sample", ncol = 2)
  p2 <- VlnPlot(seurat_list[[s]], features = "percent.mt",
                pt.size = 0, group.by = "Sample")
  print(p1 | p2)
}
dev.off()

# (b) genes vs UMIs coloured by mt% (shows the low-complexity / high-mt cloud)
pdf("qc_scatter.pdf", width = 12, height = 3.5)
sc <- lapply(samples, function(s)
  ggplot(seurat_list[[s]]@meta.data, aes(nCount_RNA, nFeature_RNA, colour = percent.mt)) +
    geom_point(size = 0.2) + scale_x_log10() + scale_y_log10() +
    scale_colour_viridis_c() + ggtitle(s) + theme_classic())
print(wrap_plots(sc, nrow = 1))
dev.off()

# 5.1.3 cut-offs per sample (COVID558 min UMI = 250, see note at the end)
cutoffs <- data.frame(
  Sample   = samples,
  min_umi  = c(150, 300, 250, 300),
  min_gene = c(100, 200, 100, 200),
  max_gene = c(3500, 4000, 3500, 3500),
  max_mt   = c(20, 20, 20, 20),
  min_cplx = c(0.85, 0.85, 0.85, 0.88)
)
write.csv(cutoffs, "cutoffs_week2.csv", row.names = FALSE)

# histograms with cut-off lines (figure for the report)
pdf("qc_distributions.pdf", width = 12, height = 4)
for (i in seq_len(nrow(cutoffs))) {
  s <- cutoffs$Sample[i]; md <- seurat_list[[s]]@meta.data
  p1 <- ggplot(md, aes(nFeature_RNA)) + geom_histogram(bins = 80) + scale_x_log10() +
    geom_vline(xintercept = c(cutoffs$min_gene[i], cutoffs$max_gene[i]), linetype = "dashed") +
    ggtitle(paste(s, "genes"))
  p2 <- ggplot(md, aes(nCount_RNA)) + geom_histogram(bins = 80) + scale_x_log10() +
    geom_vline(xintercept = cutoffs$min_umi[i], linetype = "dashed") + ggtitle(paste(s, "UMIs"))
  p3 <- ggplot(md, aes(percent.mt)) + geom_histogram(bins = 80) +
    geom_vline(xintercept = cutoffs$max_mt[i], linetype = "dashed") + ggtitle(paste(s, "% mito"))
  print(p1 | p2 | p3)
}
dev.off()

# cells failing each criterion (for "which cells does each cut-off remove")
crit <- do.call(rbind, lapply(seq_len(nrow(cutoffs)), function(i) {
  s <- cutoffs$Sample[i]; m <- seurat_list[[s]]@meta.data
  data.frame(Sample = s,
    UMI_floor   = sum(m$nCount_RNA   <  cutoffs$min_umi[i]),
    gene_floor  = sum(m$nFeature_RNA <  cutoffs$min_gene[i]),
    gene_cap    = sum(m$nFeature_RNA >  cutoffs$max_gene[i]),
    mt_cap      = sum(m$percent.mt   >  cutoffs$max_mt[i]),
    complexity  = sum(m$complexity   <  cutoffs$min_cplx[i]))
}))
print(crit)   # criteria overlap, so rows do not sum to the removed total
write.csv(crit, "qc_cells_per_criterion.csv", row.names = FALSE)

# apply the filters
for (i in seq_len(nrow(cutoffs))) {
  s <- cutoffs$Sample[i]; o <- seurat_list[[s]]
  keep <- o$nCount_RNA   >= cutoffs$min_umi[i]  &
          o$nFeature_RNA >= cutoffs$min_gene[i] &
          o$nFeature_RNA <= cutoffs$max_gene[i] &
          o$percent.mt   <= cutoffs$max_mt[i]   &
          o$complexity   >= cutoffs$min_cplx[i]
  seurat_list[[s]] <- subset(o, cells = colnames(o)[keep])
}
qc_table <- data.frame(Sample = samples, Before_QC = cells_before,
                       After_QC = sapply(seurat_list[samples], ncol), row.names = NULL)
print(qc_table)   # expected After_QC: 6079 / 9561 / 13859 / 8143
write.csv(qc_table, "qc_table.csv", row.names = FALSE)

# ================= 5.2 Normalization and feature selection ===================
for (s in samples) {
  o <- seurat_list[[s]]
  o <- NormalizeData(o, normalization.method = "LogNormalize", scale.factor = 1e4)
  o <- FindVariableFeatures(o, selection.method = "vst", nfeatures = 2000)
  o <- ScaleData(o)
  o <- RunPCA(o, npcs = 30, verbose = FALSE)
  o <- FindNeighbors(o, dims = 1:20, verbose = FALSE)
  o <- FindClusters(o, resolution = 0.5, verbose = FALSE)  # for homotypic adjustment
  saveRDS(o, paste0("pca_", s, ".rds"))
  seurat_list[[s]] <- o
}
top10 <- head(VariableFeatures(seurat_list[["HIP043"]]), 10)
print(top10)   # S100A9 IGJ IGHA1 VCAN S100A8 IGHA2 LYZ MKI67 FCN1 IGLC3
p <- LabelPoints(plot = VariableFeaturePlot(seurat_list[["HIP043"]]),
                 points = top10, repel = TRUE)
ggsave("variable_features_HIP043.pdf", p, width = 7, height = 5)
rm(seurat_list); gc()

# ========================== 5.3 Doublet removal ==============================
sweep_fun <- if (exists("paramSweep")) paramSweep else paramSweep_v3
df_fun    <- if (exists("doubletFinder")) doubletFinder else doubletFinder_v3

# 5.3.1 pK sweep per sample -> bcmvn_<sample>.csv / .pdf
for (s in samples) {
  obj <- readRDS(paste0("pca_", s, ".rds"))
  sw  <- sweep_fun(obj, PCs = 1:20, sct = FALSE)
  st  <- summarizeSweep(sw, GT = FALSE)
  pdf(paste0("bcmvn_", s, ".pdf"), width = 6, height = 4)
  bcmvn <- find.pK(st)
  dev.off()
  write.csv(bcmvn, paste0("bcmvn_", s, ".csv"), row.names = FALSE)
  rm(obj, sw, st, bcmvn); gc()
}

# Chosen pK: highest INTERIOR peak. For COVID556, COVID558 and HIP043 the global
# maximum lies at pK = 0.3 (edge of the tested range) and was rejected.
pk_choice    <- c(COVID556 = 0.005, COVID557 = 0.24, COVID558 = 0.005, HIP043 = 0.15)
doublet_rate <- 0.04     # nExp = rate * cells, then reduced by homotypic proportion

# figure: BCmvn vs pK with chosen pK marked
d <- do.call(rbind, lapply(samples, function(s) {
  b <- read.csv(paste0("bcmvn_", s, ".csv")); b$Sample <- s; b }))
p <- ggplot(d, aes(pK, BCmetric)) + geom_line() + geom_point(size = 1) +
  geom_vline(data = data.frame(Sample = samples, x = pk_choice[samples]),
             aes(xintercept = x), colour = "red", linetype = "dashed") +
  facet_wrap(~Sample, scales = "free_y") + labs(y = "BCmvn") + theme_classic()
ggsave("bcmvn_plots.pdf", p, width = 8, height = 6)

# 5.3.2 doublet detection, whole sample (no splitting)
for (s in samples) {
  obj <- readRDS(paste0("pca_", s, ".rds"))
  homotypic <- modelHomotypic(obj$seurat_clusters)
  nExp_adj  <- round(round(doublet_rate * ncol(obj)) * (1 - homotypic))
  obj <- df_fun(obj, PCs = 1:20, pN = 0.25, pK = pk_choice[[s]],
                nExp = nExp_adj, reuse.pANN = FALSE, sct = FALSE)
  col <- grep("^DF.classifications", colnames(obj@meta.data), value = TRUE)
  obj$doublet_status <- obj@meta.data[[col[length(col)]]]
  print(table(obj$doublet_status))
  saveRDS(obj, paste0("df_", s, ".rds"))
  rm(obj); gc()
}

# remove doublets, final table (5.1.4 + 5.3.2), save singlets
singlets <- list(); tab <- data.frame()
for (s in samples) {
  obj <- readRDS(paste0("df_", s, ".rds"))
  n_after_qc <- ncol(obj)
  n_dbl <- sum(obj$doublet_status == "Doublet")
  obj <- subset(obj, subset = doublet_status == "Singlet")
  obj <- DietSeurat(obj, counts = TRUE, data = TRUE, scale.data = FALSE,
                    dimreducs = NULL, graphs = NULL)
  singlets[[s]] <- obj
  tab <- rbind(tab, data.frame(Sample = s, Before_QC = cells_before[[s]],
                               After_QC = n_after_qc, Doublets = n_dbl,
                               Remaining = ncol(obj)))
  rm(obj); gc()
}
print(tab)   # expected: 5885 / 9241 / 13412 / 7862 remaining = 36400 total
write.csv(tab, "qc_table_final.csv", row.names = FALSE)
saveRDS(singlets, "week2_singlets.rds")

# ====================== 5.4 Merging and batch correction =====================
# prefix cell names with the sample (barcodes can repeat across samples)
for (s in names(singlets)) singlets[[s]] <- RenameCells(singlets[[s]], add.cell.id = s)

# (A) merge without batch correction
A <- merge(singlets[[1]], y = singlets[-1])
A <- NormalizeData(A)
A <- FindVariableFeatures(A, nfeatures = 2000)
A <- ScaleData(A, verbose = FALSE)
A <- RunPCA(A, npcs = 50, verbose = FALSE)
A <- RunUMAP(A, dims = 1:20, verbose = FALSE)
saveRDS(A, "data_A_merged.rds")
cat("A done:", ncol(A), "cells\n")
rm(A); gc()

# (B) Seurat integration (rpca anchors, chosen for memory reasons)
options(future.globals.maxSize = 4 * 1024^3)
singlets <- lapply(singlets, function(x) {
  x <- NormalizeData(x)
  FindVariableFeatures(x, nfeatures = 2000)
})
feats <- SelectIntegrationFeatures(singlets, nfeatures = 2000)
singlets <- lapply(singlets, function(x) {
  x <- ScaleData(x, features = feats, verbose = FALSE)
  RunPCA(x, features = feats, npcs = 30, verbose = FALSE)
})
anchors <- FindIntegrationAnchors(singlets, anchor.features = feats,
                                  reduction = "rpca", dims = 1:20)
B <- IntegrateData(anchorset = anchors, dims = 1:20)
DefaultAssay(B) <- "integrated"
B <- ScaleData(B, verbose = FALSE)
B <- RunPCA(B, npcs = 50, verbose = FALSE)
B <- RunUMAP(B, dims = 1:20, verbose = FALSE)
saveRDS(B, "data_B_integrated.rds")
cat("B done:", ncol(B), "cells\n")
rm(B, anchors, singlets); gc()

# 5.4.2 UMAPs coloured by sample and condition (final plotting version:
# unrastered points, shuffled order, PNG output)
cols_s <- c(COVID556 = "#C0392B", COVID557 = "#E67E22", COVID558 = "#8E44AD", HIP043 = "#2E86AB")
cols_c <- c(COVID = "#C0392B", Healthy = "#2E86AB")
mk <- function(obj, title) {
  p1 <- DimPlot(obj, group.by = "Sample", cols = cols_s, pt.size = 0.3,
                shuffle = TRUE, seed = 1, raster = FALSE) + ggtitle(paste(title, "- sample"))
  p2 <- DimPlot(obj, group.by = "Condition", cols = cols_c, pt.size = 0.3,
                shuffle = TRUE, seed = 1, raster = FALSE) + ggtitle(paste(title, "- condition"))
  p1 | p2
}
A <- readRDS("data_A_merged.rds"); pA <- mk(A, "A merged"); rm(A); gc()
B <- readRDS("data_B_integrated.rds"); pB <- mk(B, "B integrated"); rm(B); gc()
ggsave("umap_A_B.png", pA / pB, width = 11, height = 9, dpi = 200)


# ---- 5.4 BONUS: fraction of intronic UMIs, cells kept versus removed -------------
# Fraction = intronic UMIs / (exonic + intronic UMIs) per cell of the raw data.
# "kept" = cell is in the final data set (after QC, doublet removal and removal of
# the low-quality cluster of Task 6.2.4); "removed" = all other cells.
# The final data set is produced further down (end of Task 6), so this block is
# run after Task 6.

# Project 1 - Week 2, Task 6: dimensionality reduction and clustering
# Consolidated from the versions that worked. Input: files from the Task 5
# script (data_A_merged.rds, data_B_integrated.rds, week2_singlets.rds).
#
# Flow: first pass (A, B)  ->  6.2.4 check of a sample-dominated cluster
#       -> remove it  ->  rebuild A and B  ->  second pass on the clean cells.
# Both passes use the same functions, only file names / resolution differ.
#
# MEMORY NOTE: on an 8 GB laptop each section was run as its own background
# Rscript job (one data set loaded at a time). Close other programs.
###############################################################################
library(Seurat)
library(ggplot2)
library(patchwork)

# ------------------------------------------------------------------ helpers --
# 6.1 + 6.2.1 (scan): elbow data, UMAP with 20 PCs, neighbour graph, and the
# number of Louvain clusters for resolutions 0.1 - 1.2
elbow_umap_scan <- function(inA, inB, outA, outB, scan_csv, elbow_png, npc = 20) {
  res <- seq(0.1, 1.2, by = 0.1)
  tab <- data.frame(Resolution = res)
  sds <- list()
  for (nm in c("A", "B")) {
    obj <- readRDS(if (nm == "A") inA else inB)
    if (nm == "B") DefaultAssay(obj) <- "integrated"
    sds[[nm]] <- Stdev(obj[["pca"]])[1:40]
    obj <- RunUMAP(obj, dims = 1:npc, verbose = FALSE)
    obj <- FindNeighbors(obj, dims = 1:npc, verbose = FALSE)
    n <- c()
    for (r in res) {
      obj <- FindClusters(obj, resolution = r, verbose = FALSE)
      n <- c(n, length(unique(obj$seurat_clusters)))
    }
    tab[[paste0("Clusters_", nm)]] <- n
    saveRDS(obj, if (nm == "A") outA else outB)   # keeps the graph for 6.2
    rm(obj); gc()
  }
  print(tab); write.csv(tab, scan_csv, row.names = FALSE)
  d <- rbind(data.frame(PC = 1:40, SD = sds$A, Data = "A merged"),
             data.frame(PC = 1:40, SD = sds$B, Data = "B integrated"))
  p <- ggplot(d, aes(PC, SD)) + geom_point() +
    geom_vline(xintercept = npc, colour = "red", linetype = "dashed") +
    facet_wrap(~Data, scales = "free_y") + labs(y = "Standard deviation") + theme_classic()
  ggsave(elbow_png, p, width = 9, height = 4, dpi = 200)
  print(round(sds$A[1:25], 2)); print(round(sds$B[1:25], 2))
  invisible(tab)
}

share_table <- function(obj) {
  t <- table(Cluster = obj$seurat_clusters, Sample = obj$Sample)
  d <- as.data.frame.matrix(t); d$Total <- rowSums(d)
  d$Largest_share <- paste0(colnames(t)[max.col(t)], " ",
                            round(100 * apply(t, 1, max) / d$Total), "%")
  d
}

# 6.2.1 - 6.2.3: Louvain for A and B, Leiden + cross-table for A, tables
cluster_pass <- function(nnA, nnB, res, outA, outB, prefix, plot_png) {
  # A (merged)
  A <- readRDS(nnA)
  A <- FindClusters(A, resolution = res, verbose = FALSE)        # Louvain
  A$louvain <- A$seurat_clusters
  pA <- DimPlot(A, group.by = "louvain", label = TRUE, pt.size = 0.3, raster = FALSE) +
    ggtitle(paste("A merged - Louvain, resolution", res))
  tabA <- share_table(A); print(tabA)
  write.csv(tabA, paste0(prefix, "clusters_by_sample_A.csv"))

  # Leiden on the shared nearest neighbour graph of A (no python needed)
  snn <- A@graphs[[grep("_snn$", names(A@graphs))[1]]]
  g <- igraph::graph_from_adjacency_matrix(snn, mode = "undirected",
                                           weighted = TRUE, diag = FALSE)
  leiden <- igraph::cluster_leiden(g, objective_function = "modularity",
                                   weights = igraph::E(g)$weight,
                                   resolution_parameter = res)
  A$leiden <- factor(igraph::membership(leiden))
  cat("Louvain clusters:", nlevels(A$louvain), " Leiden communities:", nlevels(A$leiden), "\n")
  xt <- table(Louvain = A$louvain, Leiden = A$leiden); print(xt)
  write.csv(as.data.frame.matrix(xt), paste0(prefix, "cross_table_louvain_leiden.csv"))
  cat("Agreement:", round(100 * sum(apply(xt, 1, max)) / sum(xt)), "%\n")
  saveRDS(A, outA); rm(A, snn, g, leiden); gc()

  # B (integrated)
  B <- readRDS(nnB)
  DefaultAssay(B) <- "integrated"
  B <- FindClusters(B, resolution = res, verbose = FALSE)
  B$louvain <- B$seurat_clusters
  pB <- DimPlot(B, group.by = "louvain", label = TRUE, pt.size = 0.3, raster = FALSE) +
    ggtitle(paste("B integrated - Louvain, resolution", res))
  tabB <- share_table(B); print(tabB)
  write.csv(tabB, paste0(prefix, "clusters_by_sample_B.csv"))
  saveRDS(B, outB)
  ggsave(plot_png, pA | pB, width = 13, height = 5.5, dpi = 200)
}

# Merge (A) and integrate (B, rpca) from a list of singlet objects
build_A_B <- function(singlets_file, outA, outB) {
  singlets <- readRDS(singlets_file)
  for (s in names(singlets)) singlets[[s]] <- RenameCells(singlets[[s]], add.cell.id = s)
  A <- merge(singlets[[1]], y = singlets[-1])
  A <- NormalizeData(A)
  A <- FindVariableFeatures(A, nfeatures = 2000)
  A <- ScaleData(A, verbose = FALSE)
  A <- RunPCA(A, npcs = 50, verbose = FALSE)
  A <- RunUMAP(A, dims = 1:20, verbose = FALSE)
  saveRDS(A, outA); cat("A done:", ncol(A), "cells\n"); rm(A); gc()

  options(future.globals.maxSize = 4 * 1024^3)
  singlets <- lapply(singlets, function(x) FindVariableFeatures(NormalizeData(x), nfeatures = 2000))
  feats <- SelectIntegrationFeatures(singlets, nfeatures = 2000)
  singlets <- lapply(singlets, function(x) {
    x <- ScaleData(x, features = feats, verbose = FALSE)
    RunPCA(x, features = feats, npcs = 30, verbose = FALSE)
  })
  anchors <- FindIntegrationAnchors(singlets, anchor.features = feats,
                                    reduction = "rpca", dims = 1:20)
  B <- IntegrateData(anchorset = anchors, dims = 1:20)
  DefaultAssay(B) <- "integrated"
  B <- ScaleData(B, verbose = FALSE)
  B <- RunPCA(B, npcs = 50, verbose = FALSE)
  B <- RunUMAP(B, dims = 1:20, verbose = FALSE)
  saveRDS(B, outB); cat("B done:", ncol(B), "cells\n")
}

# ======================== FIRST PASS (all 36,400 singlets) ===================
# 6.1: elbow, UMAP, resolution scan. Result: 20 PCs; resolution 0.2 gave
# 11 clusters in A and 13 in B (inside 7-15).
# (The original 6.1 step ran the UMAP separately; the function merges the two.)
elbow_umap_scan("data_A_merged.rds", "data_B_integrated.rds",
                "data_A_nn.rds", "data_B_nn.rds",
                "cluster_scan.csv", "elbow.png")

# 6.2.1 - 6.2.3 at resolution 0.2
cluster_pass("data_A_nn.rds", "data_B_nn.rds", res = 0.2,
             outA = "data_A_clustered.rds", outB = "data_B_clustered.rds",
             prefix = "", plot_png = "louvain_A_B.png")

# ============ 6.2.4 examine a sample-dominated cluster of A (cluster 0) ======
# cluster 0: 11,520 cells, 76% COVID558; median 389 UMIs / 234 genes vs
# 1,301 / 747 in all other cells; mt% normal (6.5 vs 6.1); also its own
# cluster in B (7,846 of its cells in B cluster 0, 83% COVID558).
check_cluster <- function(cl, fileA = "data_A_clustered.rds", fileB = "data_B_clustered.rds") {
  A <- readRDS(fileA); Idents(A) <- "louvain"
  if (!"percent.mt" %in% colnames(A@meta.data))
    A[["percent.mt"]] <- PercentageFeatureSet(A, pattern = "^MT-")
  m <- A@meta.data
  m$grp <- ifelse(m$louvain == cl, paste("Cluster", cl), "All other cells")
  q <- aggregate(cbind(nCount_RNA, nFeature_RNA, percent.mt) ~ grp, m, median)
  q$Cells <- as.vector(table(m$grp)[q$grp]); print(q)
  mc <- m[m$louvain == cl, ]
  qs <- aggregate(cbind(nCount_RNA, nFeature_RNA, percent.mt) ~ Sample, mc, median)
  qs$Cells <- as.vector(table(mc$Sample)[qs$Sample]); print(qs)
  mk <- FindMarkers(A, ident.1 = cl, only.pos = TRUE, min.pct = 0.25,
                    logfc.threshold = 0.25, max.cells.per.ident = 3000)
  mk <- mk[order(-mk$avg_log2FC), ]            # many p-values are 0: sort by fold change
  write.csv(mk, paste0("markers_A_cluster", cl, ".csv")); print(head(mk, 20))
  m$hl <- m$louvain == cl
  vp <- function(y, lab, lg = FALSE) {
    p <- ggplot(m, aes(louvain, .data[[y]], fill = hl)) + geom_violin(scale = "width") +
      scale_fill_manual(values = c("grey70", "#C0392B"), guide = "none") +
      labs(x = "Cluster (A)", y = lab) + theme_classic()
    if (lg) p + scale_y_log10() else p
  }
  ggsave(paste0("quality_A_cluster", cl, ".png"),
         vp("nCount_RNA", "UMIs", TRUE) | vp("nFeature_RNA", "Genes", TRUE) | vp("percent.mt", "% mito"),
         width = 13, height = 4, dpi = 200)
  ids <- colnames(A)[m$louvain == cl]; rm(A); gc()
  print(table(B_cluster = readRDS(fileB)$louvain[ids]))
}
check_cluster("0")
# Evidence for removal: low counts with normal mt%, mixed immunoglobulin +
# monocyte markers without one coherent identity. NOTE: immunoglobulin genes
# detected together is consistent with ambient RNA but is not proof by itself
# (real plasmablasts show the same pattern, see cluster 6 below).

# ---- remove cluster 0 (cell names matched per sample prefix) ----
A <- readRDS("data_A_clustered.rds")
drop <- colnames(A)[A$louvain == "0"]; rm(A); gc()
singlets <- readRDS("week2_singlets.rds")
for (s in names(singlets)) {
  pre  <- paste0(s, "_")
  ids  <- sub(paste0("^", pre), "", drop[startsWith(drop, pre)])
  singlets[[s]] <- subset(singlets[[s]], cells = setdiff(colnames(singlets[[s]]), ids))
}
print(sapply(singlets, ncol))   # expected 3617 / 8787 / 4691 / 7785 = 24,880
saveRDS(singlets, "week2_singlets_clean.rds"); rm(singlets); gc()

# ---- rebuild A and B on the clean cells ----
build_A_B("week2_singlets_clean.rds", "data_A_clean.rds", "data_B_clean.rds")

# ====================== SECOND PASS (24,880 clean cells) =====================
# Elbow again: bend at PC 7-8, plateau from ~15 -> 20 PCs kept.
# Scan: resolution 0.3 -> 12 clusters in A, 14 in B.
elbow_umap_scan("data_A_clean.rds", "data_B_clean.rds",
                "data_A_clean_nn.rds", "data_B_clean_nn.rds",
                "cluster_scan_clean.csv", "elbow_clean.png")

cluster_pass("data_A_clean_nn.rds", "data_B_clean_nn.rds", res = 0.3,
             outA = "data_A_final.rds", outB = "data_B_final.rds",
             prefix = "final_", plot_png = "louvain_final_A_B.png")
# data_A_final.rds / data_B_final.rds = the two data sets needed in Week 3

# ---- check the remaining COVID558-dominated clusters of A ----
A <- readRDS("data_A_final.rds"); Idents(A) <- "louvain"
if (!"percent.mt" %in% colnames(A@meta.data))
  A[["percent.mt"]] <- PercentageFeatureSet(A, pattern = "^MT-")
print(aggregate(cbind(nCount_RNA, nFeature_RNA, percent.mt) ~ louvain, A@meta.data, median))
for (cl in c("5", "6")) {
  mk <- FindMarkers(A, ident.1 = cl, only.pos = TRUE, min.pct = 0.25,
                    logfc.threshold = 0.25, max.cells.per.ident = 2000)
  mk <- mk[order(-mk$avg_log2FC), ]
  write.csv(mk, paste0("final_markers_A_cluster", cl, ".csv"))
  cat("\nA cluster", cl, "\n"); print(head(mk, 12))
}
la <- A$louvain; rm(A); gc()
print(table(A = la, B = readRDS("data_B_final.rds")$louvain[names(la)]))
# cluster 5 (932 cells, 87% COVID558): LYZ, VCAN, FCN1, IFI27 -> classical
#   monocytes, normal counts and mt% -> kept
# cluster 6 (765 cells, 82% COVID558): IGJ, MZB1, immunoglobulins, highest
#   counts -> plasmablasts (needed for Week 4) -> kept

# ---- 5.4 BONUS (run after the final data sets exist) -----------------------------
if (!exists("raw_list")) {
  raw_list <- lapply(names(sample_ids), function(gsm)
    readRDS(list.files(dir, pattern = gsm, full.names = TRUE)))
  names(raw_list) <- sample_ids
}
kept <- colnames(readRDS("data_A_final.rds"))
intron_df <- do.call(rbind, lapply(names(raw_list), function(s) {
  r <- raw_list[[s]]; cells <- colnames(r$exon)
  fr <- colSums(r$intron[, cells]) / (colSums(r$exon[, cells]) + colSums(r$intron[, cells]))
  k  <- paste0(s, "_", cells) %in% kept          # merged object has the sample as prefix
  data.frame(Sample = s, frac = fr, status = ifelse(k, "kept", "removed"))
}))
intron_tab <- do.call(rbind, lapply(split(intron_df, intron_df$Sample), function(d) data.frame(
  Sample = d$Sample[1], cells_kept = sum(d$status == "kept"), cells_removed = sum(d$status == "removed"),
  median_kept = round(median(d$frac[d$status == "kept"]), 2),
  median_removed = round(median(d$frac[d$status == "removed"]), 2))))
print(intron_tab); write.csv(intron_tab, "t_intronic_fraction.csv", row.names = FALSE)
p <- ggplot(intron_df, aes(status, frac, fill = status)) + geom_violin() +
  geom_boxplot(width = .1, outlier.size = .2, fill = "white") + facet_wrap(~Sample, nrow = 1) +
  labs(y = "intronic UMIs / (exonic + intronic UMIs)", x = NULL) + theme_bw() + theme(legend.position = "none")
ggsave("f_intronic_fraction.png", p, width = 10, height = 4, dpi = 300)

# genes per matrix and intron / spanning UMIs relative to exon (extends raw_summary of Week 1)
raw_summary$Intron_over_exon   <- round(raw_summary$UMIs_intron   / raw_summary$UMIs_exon, 3)
raw_summary$Spanning_over_exon <- round(raw_summary$UMIs_spanning / raw_summary$UMIs_exon, 3)
print(raw_summary); write.csv(raw_summary, "t_raw_summary.csv", row.names = FALSE)

###############################################################################
# WEEK 3
###############################################################################
# ---- Task 7.1 / 7.2: SingleR (Human Primary Cell Atlas) on data sets A and B -------
library(Seurat); library(SingleR); library(celldex); library(ggplot2); library(patchwork)
ref <- HumanPrimaryCellAtlasData()      # needs internet the first time (cached afterwards)
dom <- list(A = c("1", "5", "6"), B = c("7"))   # clusters dominated by one sample (>=80%)

top_labels <- function(obj, cl) {
  t <- sort(table(obj$singler[obj$louvain == cl]), decreasing = TRUE)
  paste0(names(t)[1:min(3, length(t))], " ", round(100 * t[1:min(3, length(t))] / sum(t)), "%", collapse = "; ")
}

plots <- list()
for (nm in c("A", "B")) {
  obj <- readRDS(paste0("data_", nm, "_final.rds"))
  DefaultAssay(obj) <- "RNA"
  if (sum(GetAssayData(obj, slot = "data")[, 1:200]) == 0) obj <- NormalizeData(obj, verbose = FALSE)

  pred <- SingleR(test = GetAssayData(obj, slot = "data"), ref = ref,
                  labels = ref$label.main, BPPARAM = BiocParallel::SerialParam())
  obj$singler <- pred$labels

  cat("\n=====", nm, "=====\nCells per label:\n"); print(sort(table(obj$singler), decreasing = TRUE))
  cat("\nLabel by sample (% of each sample):\n")
  print(round(100 * prop.table(table(obj$singler, obj$Sample), 2), 1))
  cat("\nDominated clusters, top labels:\n")
  for (cl in dom[[nm]]) cat(" cluster", cl, ":", top_labels(obj, cl), "\n")

  if (nm == "B") DefaultAssay(obj) <- "integrated"
  plots[[nm]] <- DimPlot(obj, group.by = "singler", pt.size = 0.3, shuffle = TRUE,
                         seed = 1, raster = FALSE) + ggtitle(paste(nm, "- SingleR (HPCA)"))
  if (nm == "A") {
    ggsave("singler_A_by_sample.png",
           DimPlot(obj, group.by = "singler", split.by = "Sample", ncol = 2, pt.size = 0.3,
                   raster = FALSE) + NoLegend(), width = 9, height = 8, dpi = 200)
  }
  saveRDS(obj, paste0("data_", nm, "_w3.rds")); rm(obj, pred); gc()
}
ggsave("singler_A_B.png", plots$A | plots$B, width = 15, height = 6, dpi = 200)
cat("DONE\n")


# ---- Task 7.3.1 / 7.3.2: marker genes per cluster of data set B and dot plot -----
library(Seurat); library(ggplot2); library(dplyr)
nm <- "B"
obj <- readRDS(paste0("data_", nm, "_w3.rds"))
DefaultAssay(obj) <- "RNA"
if (sum(GetAssayData(obj, slot = "data")[, 1:200]) == 0) obj <- NormalizeData(obj, verbose = FALSE)
Idents(obj) <- "louvain"

# 7.3.1 markers of each cluster vs all other cells (downsampled for memory)
mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,
                     max.cells.per.ident = 1000, verbose = FALSE)
write.csv(mk, paste0("markers_all_", nm, ".csv"), row.names = FALSE)
top5 <- mk %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>%
  slice_max(avg_log2FC, n = 5) %>% ungroup()
write.csv(top5, paste0("markers_top5_", nm, ".csv"), row.names = FALSE)
print(as.data.frame(top5 %>% group_by(cluster) %>% summarise(top5 = paste(gene, collapse = ", "))))

# 7.3.2 Table 2 markers
g <- unique(c("CD3D","CD3E","IL7R","CD4","CD8A","CD8B","TRDC","TRGC2","GNLY","NKG7","KLRD1","KLRF1",
  "MS4A1","CD79A","CD19","IGJ","MZB1","XBP1","CD14","LYZ","S100A8","S100A9","FCGR3A","MS4A7","LST1",
  "CD1C","FCER1A","CLEC10A","LILRA4","CLEC4C","IL3RA","FCGR3B","CXCR2","CSF3R","PPBP","PF4",
  "HBB","HBA1","HBA2","MKI67","TOP2A","CD34"))
cat("Missing genes:", setdiff(g, rownames(obj)), "\n")
g <- intersect(g, rownames(obj))
p <- DotPlot(obj, features = g, group.by = "louvain") + RotatedAxis() + coord_flip() +
  labs(x = NULL, y = "Cluster")
ggsave(paste0("dotplot_", nm, ".png"), p, width = 8, height = 11, dpi = 200)

cat("\nCluster sizes:\n"); print(table(obj$louvain))
cat("DONE\n")


# ---- Task 7.3.3 / 7.3.4: manual annotation, comparison with SingleR, three marker genes ---
library(Seurat); library(ggplot2); library(patchwork)
obj <- readRDS("data_B_w3.rds"); DefaultAssay(obj) <- "RNA"
if (sum(GetAssayData(obj, slot = "data")[, 1:200]) == 0) obj <- NormalizeData(obj, verbose = FALSE)

type <- c("0"="T","1"="CD8","2"="NK","3"="CD14","4"="B","5"="T/NK","6"="CD4","7"="PB",
          "8"="Prolif","9"="Plt","10"="pDC","11"="HSPC","12"="Neu","13"="CD16")
cl <- as.character(obj$louvain)
obj$celltype <- unname(type[cl])                       # merged groups
obj$cluster_label <- paste0(cl, " (", type[cl], ")")   # e.g. "3 (CD14)"

p1 <- DimPlot(obj, group.by = "cluster_label", label = TRUE, repel = TRUE, pt.size = 0.3,
              raster = FALSE) + ggtitle("Manual annotation (B)")
ggsave("manual_annotation_B.png", p1, width = 9, height = 6, dpi = 200)

xt <- table(Manual = obj$celltype, SingleR = obj$singler); print(xt)       # 7.3.3
write.csv(as.data.frame.matrix(xt), "manual_vs_singler.csv")

g3 <- c("CD3D", "MS4A1", "LYZ")                                              # 7.3.4
ggsave("violin_3genes.png", VlnPlot(obj, g3, group.by = "cluster_label", pt.size = 0, ncol = 3),
       width = 15, height = 4.5, dpi = 200)
ggsave("umap_3genes.png", FeaturePlot(obj, g3, ncol = 3, pt.size = 0.2, raster = FALSE),
       width = 15, height = 4.5, dpi = 200)
saveRDS(obj, "data_B_annotated.rds")
cat("DONE\n")


# ---- Task 7.4: cell-type proportions per sample and CD4 detection --------------------
B <- readRDS("data_B_annotated.rds"); DefaultAssay(B) <- "RNA"
prop <- round(100 * prop.table(table(B$celltype, B$Sample), 2), 1)
print(prop); write.csv(as.data.frame.matrix(prop), "celltype_proportions.csv")
pp <- ggplot(as.data.frame(prop), aes(Var2, Freq, fill = Var1)) + geom_col() +
  labs(x = NULL, y = "% of the cells of the sample", fill = "Cell type") + theme_classic()
ggsave("proportions.png", pp, width = 7, height = 5, dpi = 200)
cd4_counts <- GetAssayData(B, slot = "counts")["CD4", ]
cd4_det <- round(100 * tapply(cd4_counts > 0, list(B$celltype, B$Condition), mean), 1)
print(cd4_det); write.csv(cd4_det, "t_CD4_detection.csv"); rm(B); gc()

# ---- Task 8: differential expression COVID vs healthy -------------------------------
library(Seurat); library(ggplot2); library(dplyr)
o <- readRDS("data_B_annotated.rds"); DefaultAssay(o) <- "RNA"
Idents(o) <- "celltype"

de <- function(ct) {
  r <- FindMarkers(o, ident.1 = "COVID", ident.2 = "Healthy", group.by = "Condition",
                   subset.ident = ct, logfc.threshold = 0.25, min.pct = 0.1)
  r$gene <- rownames(r); r
}
res <- lapply(c(CD14 = "CD14", CD4 = "CD4", CD8 = "CD8", NK = "NK", B = "B"), de)
for (n in names(res)) write.csv(res[[n]], paste0("de_", n, ".csv"), row.names = FALSE)

# 8.1 CD14 volcano and top 10
r <- res$CD14; r$padj <- pmax(r$p_val_adj, 1e-300)
r$sig <- ifelse(r$p_val_adj < 0.05 & abs(r$avg_log2FC) > 0.5, ifelse(r$avg_log2FC > 0, "Up", "Down"), "ns")
lab <- r %>% filter(sig != "ns") %>% group_by(sig) %>% slice_max(abs(avg_log2FC), n = 8)
v <- ggplot(r, aes(avg_log2FC, -log10(padj), colour = sig)) + geom_point(size = 0.8) +
  geom_text(data = lab, aes(label = gene), size = 3, vjust = -0.5, show.legend = FALSE) +
  scale_colour_manual(values = c(Up = "#C0392B", Down = "#2E86AB", ns = "grey70")) +
  labs(x = "log2 fold change (COVID vs healthy)", y = "-log10 adj. p") + theme_classic()
ggsave("volcano_CD14.png", v, width = 7, height = 5, dpi = 200)
sg <- r %>% filter(p_val_adj < 0.05)
cat("\nTop 10 up:\n");   print(head(sg[order(-sg$avg_log2FC), c("gene","avg_log2FC")], 10))
cat("\nTop 10 down:\n"); print(head(sg[order(sg$avg_log2FC), c("gene","avg_log2FC")], 10))

# 8.2 counts per cell type, genes up in more than one
cnt <- sapply(res, function(x) c(Up = sum(x$p_val_adj < 0.05 & x$avg_log2FC > 0),
                                 Down = sum(x$p_val_adj < 0.05 & x$avg_log2FC < 0)))
cat("\nSignificant genes per cell type:\n"); print(cnt)
upl <- lapply(res, function(x) x$gene[x$p_val_adj < 0.05 & x$avg_log2FC > 0])
tt <- sort(table(unlist(upl)), decreasing = TRUE)
cat("\nUp in >1 cell type:\n"); print(head(tt[tt > 1], 30))

# 8.3 dot plot in CD14 monocytes per sample
g <- c("ISG15","IFI6","IFI27","IFITM3","MX1","IFI44L","HLA-DRA","HLA-DRB1","HLA-DPA1",
       "HLA-DPB1","HLA-DQA1","CD74","TNF","IL6","IL1B","CCL3","CCL4","CXCL2","CXCL8")
if (!"CXCL8" %in% rownames(o) && "IL8" %in% rownames(o)) g[g == "CXCL8"] <- "IL8"
cat("\nMissing:", setdiff(g, rownames(o)), "\n"); g <- intersect(g, rownames(o))
m <- subset(o, subset = celltype == "CD14")
ggsave("dotplot_CD14_genes.png", DotPlot(m, features = g, group.by = "Sample") + RotatedAxis(),
       width = 10, height = 4, dpi = 200)
# mean log-normalised expression (and % of cells expressing) per gene and sample
expr <- FetchData(m, c(g, "Sample"))
tab25 <- do.call(rbind, lapply(g, function(x) {
  data.frame(gene = x, sample = levels(factor(expr$Sample)),
             mean = round(tapply(expr[[x]], expr$Sample, mean), 2),
             pct  = round(100 * tapply(expr[[x]] > 0, expr$Sample, mean)))
}))
print(tab25); write.csv(tab25, "t_dotplot_genes.csv", row.names = FALSE)
cat("DONE\n")


# ---- Task 9: GO enrichment (Enrichr, needs internet) of the genes that differ in CD14 monocytes ----
# Genes higher in COVID (up) and higher in healthy (down), GO Biological Process 2021.
library(Seurat); library(enrichR); library(ggplot2)
o <- readRDS("data_B_annotated.rds"); DefaultAssay(o) <- "RNA"
m <- subset(o, subset = celltype == "CD14"); Idents(m) <- "Condition"
db <- "GO_Biological_Process_2021"
p_up <- DEenrichRPlot(m, ident.1 = "COVID", ident.2 = "Healthy", balanced = FALSE,
                      max.genes = 500, enrich.database = db, num.pathway = 10)
p_dn <- DEenrichRPlot(m, ident.1 = "Healthy", ident.2 = "COVID", balanced = FALSE,
                      max.genes = 500, enrich.database = db, num.pathway = 10)
ggsave("go_up.png", p_up, width = 9, height = 5, dpi = 200)
ggsave("go_down.png", p_dn, width = 9, height = 5, dpi = 200)
rm(o, m); gc()

###############################################################################
# WEEK 4
###############################################################################
# ---- Task 10.2: B cells and plasmablasts: sub-clustering ---------------------------
library(Seurat); library(ggplot2); library(patchwork); library(dplyr)
o <- readRDS("data_B_annotated.rds"); DefaultAssay(o) <- "RNA"
b <- subset(o, subset = celltype %in% c("B", "PB")); rm(o); gc()
cat("Cells:", ncol(b), "\n"); print(table(b$celltype, b$Sample))

b <- FindVariableFeatures(b, nfeatures = 2000, verbose = FALSE)
b <- ScaleData(b, verbose = FALSE)
b <- RunPCA(b, npcs = 30, verbose = FALSE)
print(round(Stdev(b[["pca"]])[1:20], 2))
npc <- 15
b <- RunUMAP(b, dims = 1:npc, verbose = FALSE)
b <- FindNeighbors(b, dims = 1:npc, verbose = FALSE)
b <- FindClusters(b, resolution = 0.3, verbose = FALSE)
b$sub <- b$seurat_clusters

cat("\nSub-cluster sizes and sample composition:\n"); print(table(b$sub, b$Sample))
cat("\nOriginal annotation:\n"); print(table(b$sub, b$celltype))
cat("\nMedian UMIs and genes:\n")
print(aggregate(cbind(nCount_RNA, nFeature_RNA) ~ sub, b@meta.data, median))

Idents(b) <- "sub"
mk <- FindAllMarkers(b, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
write.csv(mk, "markers_bsub.csv", row.names = FALSE)
cat("\nTop 8 markers per sub-cluster:\n")
print(as.data.frame(mk %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>%
      slice_max(avg_log2FC, n = 8) %>% summarise(top = paste(gene, collapse = ", "))))

g <- c("TCL1A","IGHD","MS4A1","CD79A","CD27","IGHM","IGHA1","IGHG1","MKI67","PRDM1","XBP1","MZB1","IGJ",
       "CD3D","LYZ","NKG7","PPBP","HBB")
g <- intersect(g, rownames(b))
ae <- AverageExpression(b, features = g, group.by = "sub", assays = "RNA", slot = "data")$RNA
cat("\nMean expression of key genes:\n"); print(round(ae, 1))

ggsave("bsub_umap.png",
       DimPlot(b, group.by = "sub", label = TRUE, pt.size = 0.5, raster = FALSE) |
       DimPlot(b, group.by = "celltype", pt.size = 0.5, raster = FALSE), width = 12, height = 5, dpi = 200)
saveRDS(b, "bcells_sub.rds"); cat("DONE\n")


# ---- Task 10.2: trajectory of the B cells (run for all 3,209 cells and for the B lineage only) ---
library(Seurat); library(SeuratWrappers); library(monocle3); library(ggplot2); library(patchwork)
for (mode in c("all", "lineage")) {   # trajectory on all cells, then on the B lineage only


b <- readRDS("bcells_sub.rds"); DefaultAssay(b) <- "RNA"
nm <- c("0"="naive B","1"="memory-like B","2"="plasmablast","3"="prolif. plasmablast","4"="NK-like","5"="T-like")
b$subname <- factor(unname(nm[as.character(b$sub)]), levels = unname(nm))
if (mode == "lineage") {
  b <- subset(b, subset = sub %in% c("0","1","2","3"))
  b <- FindVariableFeatures(b, nfeatures = 2000, verbose = FALSE)
  b <- ScaleData(b, verbose = FALSE)
  b <- RunPCA(b, npcs = 30, verbose = FALSE)
  b <- RunUMAP(b, dims = 1:15, verbose = FALSE)
}
cds <- as.cell_data_set(b)
rowData(cds)$gene_short_name <- rownames(cds)
cds <- cluster_cells(cds, reduction_method = "UMAP")
cds <- learn_graph(cds, use_partition = FALSE)

# root: the graph node closest to the naive B cells
cells <- which(as.character(colData(cds)$subname) == "naive B")
cv <- as.matrix(cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex[colnames(cds), ])
root <- igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(cv[cells, ]))))]
cds <- order_cells(cds, root_pr_nodes = root)

p1 <- plot_cells(cds, color_cells_by = "subname", label_groups_by_cluster = FALSE,
                 label_leaves = FALSE, label_branch_points = FALSE, cell_size = 0.6) + ggtitle("Sub-cluster")
p2 <- plot_cells(cds, color_cells_by = "pseudotime", label_cell_groups = FALSE,
                 label_leaves = FALSE, label_branch_points = FALSE, cell_size = 0.6) + ggtitle("Pseudotime")
ggsave(paste0("btraj_", mode, ".png"), p1 | p2, width = 13, height = 5, dpi = 200)

cat("\nPseudotime per sub-cluster (median):\n")
print(round(tapply(pseudotime(cds), colData(cds)$subname, median), 2))
cat("Partitions:", length(unique(partitions(cds))), "\n")

if (mode == "lineage") {
  g <- c("TCL1A", "MS4A1", "MKI67", "PRDM1", "XBP1", "MZB1")
  ggsave("btraj_genes.png", plot_genes_in_pseudotime(cds[g, ], color_cells_by = "subname",
         min_expr = 0.5, ncol = 3), width = 13, height = 6, dpi = 200)
}
saveRDS(cds, paste0("cds_b_", mode, ".rds")); cat("DONE\n")
}   # end of loop over mode


# ---- Task 10.1: monocle3 partitions on all cells of data set B -------------------------
library(Seurat); library(SeuratWrappers); library(monocle3); library(ggplot2); library(patchwork)
o <- readRDS("data_B_annotated.rds")
DefaultAssay(o) <- "RNA"
cat("RNA counts dims:", dim(GetAssayData(o, slot = "counts")), "\n")
print(Reductions(o))

cds <- as.cell_data_set(o)
rowData(cds)$gene_short_name <- rownames(cds)   # needed for plot_genes_in_pseudotime
rm(o); gc()

cds <- cluster_cells(cds, reduction_method = "UMAP")
cds <- learn_graph(cds, use_partition = TRUE)

cat("\nPartitions:", length(unique(partitions(cds))), "\n")
print(table(Partition = partitions(cds), CellType = colData(cds)$celltype))

p1 <- plot_cells(cds, color_cells_by = "partition", label_groups_by_cluster = FALSE,
                 group_label_size = 4, cell_size = 0.3) + ggtitle("monocle3 partitions")
p2 <- plot_cells(cds, color_cells_by = "celltype", label_groups_by_cluster = FALSE,
                 group_label_size = 3, cell_size = 0.3) + ggtitle("Cell types")
ggsave("monocle_all_cells.png", p1 | p2, width = 15, height = 6, dpi = 200)
cat("DONE\n")


# ---- Task 10.3.1: monocytes (CD14 and CD16): sub-clustering and check for other cell types ----
library(Seurat); library(ggplot2); library(dplyr)
o <- readRDS("data_B_annotated.rds"); DefaultAssay(o) <- "RNA"
m <- subset(o, subset = celltype %in% c("CD14", "CD16")); rm(o); gc()
cat("Cells:", ncol(m), "\n"); print(table(m$celltype, m$Sample))
m <- FindVariableFeatures(m, nfeatures = 2000, verbose = FALSE)
m <- ScaleData(m, verbose = FALSE)
m <- RunPCA(m, npcs = 30, verbose = FALSE)
print(round(Stdev(m[["pca"]])[1:20], 2))
npc <- 15
m <- RunUMAP(m, dims = 1:npc, verbose = FALSE)
m <- FindNeighbors(m, dims = 1:npc, verbose = FALSE)
m <- FindClusters(m, resolution = 0.3, verbose = FALSE)
m$sub <- m$seurat_clusters

cat("\nSub-clusters by sample:\n"); print(table(m$sub, m$Sample))
cat("\nOriginal annotation:\n"); print(table(m$sub, m$celltype))
print(aggregate(cbind(nCount_RNA, nFeature_RNA) ~ sub, m@meta.data, median))
Idents(m) <- "sub"
mk <- FindAllMarkers(m, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
write.csv(mk, "markers_msub.csv", row.names = FALSE)
print(as.data.frame(mk %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>%
      slice_max(avg_log2FC, n = 8) %>% summarise(top = paste(gene, collapse = ", "))))
g <- c("CD14","S100A8","VCAN","HLA-DRA","FCGR3A","CDKN1C","IFI27","MS4A7","LST1","CD3D","NKG7",
       "PPBP","HBB","MS4A1","IGJ","LILRA4","CD1C","FCER1A","CLEC10A","PF4","FCGR3B","CD34")
g <- intersect(g, rownames(m))
print(round(AverageExpression(m, features = g, group.by = "sub", assays = "RNA", slot = "data")$RNA, 1))
ggsave("msub_umap.png", DimPlot(m, group.by = "sub", label = TRUE, pt.size = 0.5, raster = FALSE) |
       DimPlot(m, group.by = "celltype", pt.size = 0.5, raster = FALSE), width = 12, height = 5, dpi = 200)
saveRDS(m, "mono_sub.rds"); rm(m); gc()

# ---- Task 10.3.2 / 10.3.3: trajectory of the monocytes with two different roots ------------
# Sub-clusters kept: 0 classical CD14, 1 ISG-high CD14, 5 non-classical CD16, 6 HLA-DR-high.
# Removed: 2 low quality, 3 NK/cytotoxic T, 4 T cells, 7 platelets, 8 B cells.
library(Seurat); library(SeuratWrappers); library(monocle3); library(patchwork); library(tidyr); library(ggplot2)
for (root_sub in c("classical CD14", "non-classical CD16")) {
  tag <- ifelse(root_sub == "classical CD14", "root_CD14", "root_CD16")

  m <- readRDS("mono_sub.rds"); DefaultAssay(m) <- "RNA"
  m <- subset(m, subset = sub %in% c("0", "1", "5", "6"))
  nm <- c("0" = "classical CD14", "1" = "ISG-high CD14", "5" = "non-classical CD16", "6" = "HLA-DR-high")
  m$subname <- factor(unname(nm[as.character(m$sub)]), levels = unname(nm))
  m <- FindVariableFeatures(m, nfeatures = 2000, verbose = FALSE)
  m <- ScaleData(m, verbose = FALSE)
  m <- RunPCA(m, npcs = 30, verbose = FALSE)
  m <- RunUMAP(m, dims = 1:15, verbose = FALSE)

  cds <- as.cell_data_set(m)
  rowData(cds)$gene_short_name <- rownames(cds)
  cds <- cluster_cells(cds, reduction_method = "UMAP")
  cds <- learn_graph(cds, use_partition = FALSE)

  # root: the graph node closest to the cells of the chosen sub-cluster
  cells <- which(as.character(colData(cds)$subname) == root_sub)
  cv <- as.matrix(cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex[colnames(cds), ])
  root <- igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(cv[cells, ]))))]
  cds <- order_cells(cds, root_pr_nodes = root)

  lab <- function(by) plot_cells(cds, color_cells_by = by, label_groups_by_cluster = FALSE,
          label_leaves = FALSE, label_branch_points = FALSE, cell_size = 0.7)
  p <- lab("subname") | lab("pseudotime") | lab("Sample")
  ggsave(paste0("mtraj_", tag, ".png"), p, width = 18, height = 5, dpi = 200)

  cat("\nCells per sub-cluster and sample (", tag, "):\n"); print(table(colData(cds)$subname, colData(cds)$Sample))
  cat("\nMedian pseudotime per sub-cluster (", tag, "):\n")
  print(round(tapply(pseudotime(cds), colData(cds)$subname, median), 2))

  g <- c("S100A8", "VCAN", "HLA-DRA", "FCGR3A", "CDKN1C", "IFI27")
  expr <- as.matrix(GetAssayData(m, slot = "data")[g, colnames(cds)])
  d <- data.frame(pseudotime = pseudotime(cds), subname = as.character(colData(cds)$subname)) %>%
    cbind(t(expr)) %>% pivot_longer(all_of(g), names_to = "gene", values_to = "expr")
  d$gene <- factor(d$gene, levels = g)
  pg <- ggplot(d, aes(pseudotime, expr)) + geom_point(aes(colour = subname), size = 0.4, alpha = 0.4) +
    geom_smooth(method = "gam", formula = y ~ s(x, k = 6), colour = "black", se = FALSE) +
    facet_wrap(~gene, scales = "free_y") + labs(y = "log-normalised expression") + theme_classic()
  ggsave(paste0("mtraj_genes_", tag, ".png"), pg, width = 13, height = 6, dpi = 200)
  saveRDS(cds, paste0("cds_m_", tag, ".rds")); rm(m, cds); gc()
}

# ---- Task 11: cell-cell communication (CellChat) ----------------------------------------
library(Seurat); library(CellChat); library(patchwork); library(ggplot2)
o <- readRDS("data_B_annotated.rds"); DefaultAssay(o) <- "RNA"
cat("Cell types:\n"); print(table(o$celltype, o$Condition))   # no red blood cell cluster exists

run_cc <- function(obj) {
  cc <- createCellChat(object = GetAssayData(obj, slot = "data"),
                       meta = data.frame(labels = as.character(obj$celltype), row.names = colnames(obj)),
                       group.by = "labels")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  aggregateNet(cc)
}
cc_c <- run_cc(subset(o, subset = Condition == "COVID")); saveRDS(cc_c, "cc_covid.rds"); gc()
cc_h <- run_cc(subset(o, subset = Condition == "Healthy")); saveRDS(cc_h, "cc_healthy.rds")
rm(o); gc()

grp <- union(levels(cc_c@idents), levels(cc_h@idents))
cc_c <- liftCellChat(cc_c, grp); cc_h <- liftCellChat(cc_h, grp)
cellchat <- mergeCellChat(list(Healthy = cc_h, COVID = cc_c), add.names = c("Healthy", "COVID"))
saveRDS(cellchat, "cellchat_merged.rds")

png("cc_numbers.png", 900, 400, res = 120)
print(compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2)) +
      compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2), measure = "weight"))
dev.off()
png("cc_diff.png", 1400, 700, res = 120); par(mfrow = c(1, 2))
netVisual_diffInteraction(cellchat, weight.scale = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "weight"); dev.off()
png("cc_ranknet.png", 900, 1100, res = 120)
print(rankNet(cellchat, mode = "comparison", stacked = TRUE, do.stat = TRUE)); dev.off()
cat("Pathways in the merged object:\n"); print(cellchat@netP$Healthy$pathways); print(cellchat@netP$COVID$pathways)
cat("DONE\n")


# ---- Task 11.2: differential circle plots, who sends and receives more in COVID ------------
cc_c <- readRDS("cc_covid.rds"); cc_h <- readRDS("cc_healthy.rds")
grp <- union(levels(cc_c@idents), levels(cc_h@idents))
cat("Groups missing in healthy:", setdiff(grp, rownames(cc_h@net$weight)), "\n")
cat("Groups missing in COVID:", setdiff(grp, rownames(cc_c@net$weight)), "\n")
cc_c <- liftCellChat(cc_c, grp); cc_h <- liftCellChat(cc_h, grp)
cellchat <- mergeCellChat(list(Healthy = cc_h, COVID = cc_c), add.names = c("Healthy", "COVID"))
png("cc_diff_count.png", 700, 700, res = 120); netVisual_diffInteraction(cellchat, weight.scale = TRUE); dev.off()
png("cc_diff_weight.png", 700, 700, res = 120); netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "weight"); dev.off()
wH <- cc_h@net$weight; wC <- cc_c@net$weight
sr <- data.frame(sent_H = rowSums(wH), sent_C = rowSums(wC), recv_H = colSums(wH), recv_C = colSums(wC))
sr$d_sent <- sr$sent_C - sr$sent_H; sr$d_recv <- sr$recv_C - sr$recv_H
print(round(sr, 2)); write.csv(round(sr, 2), "t_cellchat_sent_received.csv")

# ---- Task 11.3: MHC-II pairs, senders and receivers; drivers of the CCL and CXCL pathways ----
for (nm in c("healthy", "covid")) {
  df <- subsetCommunication(readRDS(paste0("cc_", nm, ".rds")), signaling = "MHC-II")
  cat("\n=====", nm, "=====\nPairs:\n"); print(table(df$interaction_name_2))
  cat("Summed probability by source and target:\n")
  agg <- aggregate(prob ~ source + target, df, sum); print(head(agg[order(-agg$prob), ], 15))
}
for (p in c("CCL", "CXCL")) {
  df <- subsetCommunication(readRDS("cc_covid.rds"), signaling = p)
  cat("\n", p, "\n"); agg <- aggregate(prob ~ source + interaction_name_2, df, sum); print(head(agg[order(-agg$prob), ], 10))
}

# ---- MHC-II signalling in the two conditions -------------------------------------------
suppressMessages(library(CellChat))
for (f in c("cc_healthy", "cc_covid")) {
  cc <- readRDS(paste0(f, ".rds")); d <- subsetCommunication(cc, signaling = "MHC-II")
  cat("\n", f, ": interactions =", nrow(d), " summed probability =", round(sum(d$prob), 2), "\n")
  x <- d[d$target == "CD4", ]
  cat("received by CD4 T cells: n =", nrow(x), " summed prob =", round(sum(x$prob), 2),
      " share =", round(100 * sum(x$prob) / sum(d$prob), 1), "%\n")
  print(head(aggregate(prob ~ source + target, d, sum)[order(-aggregate(prob ~ source + target, d, sum)$prob), ], 8))
}
cat("ALL DONE\n")