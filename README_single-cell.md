# NEUROG2 – single-cell expression analysis

Scripts for the single-cell part of the NEUROG2 bHLH project (Principles of Genome Bioinformatics).

## 1. `neurog2_seurat.R` – single-donor analysis (Seurat)

- **Data:** Braun et al. (2023), first-trimester human brain atlas (CELLxGENE dataset `13149914-ea03-4f01-8bf6-b793b667127b`), donor XDD:358 (12 pcw), frontal cortex + basal forebrain (29,140 cells).
- **Steps:**
  1. Quality control (500–7,000 genes, <10% mitochondrial reads), which leaves 27,540 cells.
  2. Normalisation, 2,000 variable genes, PCA (30 PCs).
  3. Louvain clustering (resolution 0.5, 32 clusters) and UMAP.
  4. Annotation with marker genes, giving 17 cell types.
  5. NEUROG2 expression per cell type.
  6. NEUROG/NEUROD paralogs along the cortical lineage.
  7. Module score of the NEUROG2 ChIP-seq target genes (section 9).
- **Input** (in `data/`): `matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`, `metadata.csv.gz`, `annotation_reference.csv`, and `Neurog2_ChIP_target_genes.csv` for section 9.
- **Output:** figures and tables in `out/`.
- **Tested with:** R 4.6.1, Seurat 6.0.0.

## 2. `05_pseudobulk_NEUROG2.R` – validation in 11 donors (pseudobulk)

- **Data:** CELLxGENE "Telencephalon" dataset from the same study (`675873e1-3f1d-4bd5-9fad-3ce8a5ad98e1`, 377,022 cells).
- **How:** counts were summed per donor × region (dorsal/ventral) × cell type, keeping groups with ≥50 cells. This gives 71 samples from 11 donors.
- **Analysis:** adapted from the class script `04_process_counts.R`: library sizes, CPM, PCA, NEUROG2 boxplots, marker heatmap, and a Wilcoxon test of dorsal vs ventral progenitors.
- **Input:** `telencephalon_pseudobulk_counts.txt`, in the same folder as the script.

## Data not included
The count matrices are too large for GitHub (about 420 MB). They can be downloaded from CELLxGENE with `cellxgene-census`.
