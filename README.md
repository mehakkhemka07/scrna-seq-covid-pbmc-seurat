# COVID-19 vs Healthy PBMCs: Single-Cell RNA-seq Analysis

A single-cell RNA-seq analysis of peripheral blood mononuclear cells (PBMCs) from three COVID-19 patients and one healthy donor (Wilk et al. 2020, Seq-Well). The pipeline covers QC, doublet removal, merge vs integration, clustering, cell-type annotation, differential expression, trajectory analysis and cell-cell communication, all in R with Seurat.

## Repository Structure
```
scrna-covid-pbmc-seurat/
├── analysis.R      # Full pipeline, Weeks 1-4 (Tasks 1-11), run in sections
├── report.pdf      # Write-up of methods, figures, tables and answers
├── .gitignore      # keeps data and large .rds objects out of git
└── README.md
```

## File Notes
- **Data are not committed.** They are public (Wilk et al. 2020). The script expects the four samples (COVID556, COVID557, COVID558, HIP043) as Seq-Well count matrices, and the first section loads them.
- **`analysis.R` is one long script**, built from the per-week scripts. It uses a single `set.seed(42)`, saves checkpoints (`.rds`) between sections, and frees memory between them.
- **Memory:** the early sections (QC, doublets, integration, clustering) are heavy. Run the sections in separate R sessions, loading the saved `.rds` checkpoint at the start of each later section. The later sections (Task 8 onwards) run from the checkpoints alone.
- **Enrichr (GO) needs an internet connection.**

## Datasets
| Sample | Condition |
|---|---|
| COVID556 | COVID-19 |
| COVID557 | COVID-19 |
| COVID558 | COVID-19 |
| HIP043 | Healthy |

After QC and doublet removal, 36,400 cells remained. After removing one sample-dominated low-quality cluster, 24,880 cells (17,095 COVID, 7,785 healthy) were used for annotation and downstream analysis.

## Pipeline
| Step | Tool | Output |
|---|---|---|
| 1. Import, QC | Seurat 4.4.0 | per-sample cut-offs on UMIs, genes, mitochondrial % |
| 2. Normalisation | LogNormalize, 2,000 variable genes (vst) | normalised data |
| 3. Doublets | DoubletFinder (paramSweep, pK from BCmvn, 4% expected rate) | 1,242 doublets removed |
| 4. Merge vs integrate | merge (A) and rpca integration (B) | two data sets |
| 5. Clustering | 20 PCs, SNN graph, Louvain and Leiden (igraph), resolution 0.2 then 0.3 | 12 clusters (A), 14 clusters (B) |
| 6. Annotation | SingleR (HumanPrimaryCellAtlas) and marker-based manual annotation of B | 14 cell types |
| 7. Differential expression | COVID vs healthy within cell types (FindMarkers) and GO enrichment (Enrichr) | gene lists, pathways |
| 8. Trajectories | monocle3 on all cells, B cells and monocytes | pseudotime, partitions |
| 9. Cell-cell communication | CellChat, healthy vs COVID | interaction counts and strengths |

## Key Results
- **Integration:** data set B (rpca) mixes the samples within cell types and was used for annotation. Annotated types: T, CD8 T, NK, CD14 and CD16 monocytes, B cells, plasmablasts, CD4 T, proliferating cells, platelets, pDC, HSPC and neutrophils.
- **Differential expression (CD14 monocytes, COVID vs healthy):** 176 genes up and 72 down. Top up genes: IFI27, CLU, S100A8, S100A12. Top down genes: HLA-DPB1, HLA-DRA, HLA-DPA1.
- **Interferon signature:** clearly higher only in COVID558, not in all three patients.
- **HLA class II:** lower in the patients' monocytes than in the healthy donor.
- **Cytokines:** TNF, IL6, IL1B, CCL3, CCL4 and CXCL2 stay low. CXCL8 (called IL8 in this annotation) is moderately higher in COVID (37-39% of CD14 cells vs 22%).
- **Cell types:** plasmablasts are 13.3% of COVID558 but 0.2-2.3% in the others.
- **Trajectories:** B cells and plasmablasts form a differentiation axis. In the monocytes, the CD14 and CD16 pseudotime orderings differ with the root chosen.
- **Cell-cell communication:** 613 interactions (strength 22.1) in the healthy donor vs 761 (41.6) in COVID, but the groups are unbalanced (7,785 vs 17,095 cells). MHC-II interactions drop from 208 to 135, and CD14 monocytes stop receiving MHC-II signals in COVID.

## Tools
R 4.2.3 · Seurat 4.4.0 · DoubletFinder · SingleR / celldex · monocle3 / SeuratWrappers · CellChat · enrichR · ggplot2 / patchwork / dplyr / tidyr

## Limitations
- Only one healthy donor: there is no donor-level replication, so DE and CellChat differences cannot be separated from donor effects.
- The doublet rate and pK were chosen by heuristic.
- Seq-Well data are sparse, so low-expressed genes (e.g. HLA-DR genes) are under-detected.
- The full script was not run top to bottom in one session because of memory limits. The sections were run separately from saved checkpoints.

## Reference
Wilk AJ et al. (2020). A single-cell atlas of the peripheral immune response in patients with severe COVID-19. *Nature Medicine*.
