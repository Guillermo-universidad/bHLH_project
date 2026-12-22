## =====================================================================
##  NEUROG2: cell-type-specific expression in single-cell RNA-seq
##  Dataset: Braun et al. 2023 (Science) - first-trimester developing human
##  brain atlas, Human Cell Atlas / CELLxGENE
##  Subset: donor XDD:358, 12 post-conception weeks,
##          frontal cortex + basal forebrain (29,140 cells)
##  Input: data/matrix.mtx.gz, data/features.tsv.gz,
##           data/barcodes.tsv.gz, data/metadata.csv.gz
## =====================================================================
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(ggplot2); library(patchwork); library(dplyr)
})
set.seed(42)
dir.create("out", showWarnings = FALSE)
gene <- "NEUROG2"

## 1. Read counts + metadata ------------------------------------------
counts <- ReadMtx(mtx = "data/matrix.mtx.gz", features = "data/features.tsv.gz",
                  cells = "data/barcodes.tsv.gz", feature.column = 2)  # gene symbol
meta <- read.csv("data/metadata.csv.gz", row.names = 1)
meta <- meta[colnames(counts), c("donor_id","tissue","development_stage","cell_type","assay")]

## 2. Create the Seurat object -------------------------------------------
##    min.cells = 3: removes genes detected in <3 cells
##    min.features = 200: removes "cells" with <200 genes (empty droplets)
seu <- CreateSeuratObject(counts = counts, meta.data = meta, project = "NEUROG2",
                          min.cells = 3, min.features = 200)
rm(counts); invisible(gc())   # free memory: the matrix is now inside the object
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
cat("Initial cells x genes:", ncol(seu), "x", nrow(seu), "\n")

## 3. Quality control -------------------------------------------------
p <- VlnPlot(seu, c("nFeature_RNA","nCount_RNA","percent.mt"), group.by = "tissue",
             pt.size = 0, ncol = 3)
ggsave("out/01_QC_violin.png", p, width = 11, height = 4, dpi = 150)
seu <- subset(seu, subset = nFeature_RNA > 500 & nFeature_RNA < 7000 & percent.mt < 10)
cat("Cells after QC:", ncol(seu), "\n"); invisible(gc())

## 4. Normalisation, variable genes, scaling and PCA -------------------------
seu <- NormalizeData(seu)                       # log(counts/total x 10,000 + 1)
seu <- FindVariableFeatures(seu, nfeatures = 2000)
seu <- ScaleData(seu)
seu <- RunPCA(seu, npcs = 50, verbose = FALSE)
ggsave("out/02_elbow.png", ElbowPlot(seu, ndims = 50), width = 6, height = 4, dpi = 150)

## 5. Clustering (neighbour graph + Louvain) and UMAP ---------------------------
dims <- 1:30
seu <- FindNeighbors(seu, dims = dims)
seu <- FindClusters(seu, resolution = 0.5)
seu <- RunUMAP(seu, dims = dims)
saveRDS(seu, "out/seu_clustered.rds")   # checkpoint

## 6. Cluster annotation with known marker genes -----------------
markers_known <- list(
  "Radial glia (RG)"            = c("SOX2","PAX6","HES1","VIM","FABP7"),
  "Cell cycle"                  = c("MKI67","TOP2A"),
  "Intermediate progenitor (IPC)" = c("EOMES","NEUROG2","NEUROD4","PPP1R17"),
  "Excitatory neuron"           = c("NEUROD2","NEUROD6","SLA","TBR1","SATB2"),
  "Ventral progenitor (MGE/LGE)"= c("ASCL1","DLX2","GSX2","NKX2-1"),
  "Interneuron/GABA"            = c("GAD1","GAD2","DLX5","SST","LHX6"),
  "Glia (OPC/astro)"            = c("OLIG2","PDGFRA","AQP4"),
  "Non-neural"                  = c("PECAM1","CLDN5","COL1A1","AIF1","HBB"))
p <- DotPlot(seu, features = markers_known, cluster.idents = TRUE) +
  RotatedAxis() + theme(axis.text.x = element_text(size = 7),
                        strip.text = element_text(size = 7, angle = 90))
ggsave("out/03_markers_dotplot_clusters.png", p, width = 16, height = 7, dpi = 150)

## De novo markers per cluster (for the report's supplementary material)
##  (300 cells per cluster to save memory and time)
seu_small <- subset(DietSeurat(seu, layers = c("counts","data")), downsample = 300)
all_mk <- FindAllMarkers(seu_small, only.pos = TRUE, min.pct = 0.25,
                         logfc.threshold = 0.5, verbose = FALSE)
rm(seu_small); gc()
write.csv(all_mk, "out/cluster_markers.csv", row.names = FALSE)
top5 <- all_mk %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 5)
write.csv(top5, "out/cluster_markers_top5.csv", row.names = FALSE)

## Gene list for EnrichR: markers of the cluster with most NEUROG2+ cells
## (genes co-expressed with NEUROG2; EnrichR needs a list, not a single gene)
pct_ngn2 <- tapply(FetchData(seu, gene)[, 1] > 0, seu$seurat_clusters, mean)
clu_ngn2 <- names(which.max(pct_ngn2))
cat("Cluster with most NEUROG2:", clu_ngn2, "(", round(100 * max(pct_ngn2), 1), "% of cells )\n")
enrich <- all_mk %>%
  filter(cluster == clu_ngn2, p_val_adj < 0.05, !grepl("^ENSG", gene)) %>%  # drop unnamed genes
  arrange(desc(avg_log2FC)) %>% head(100)
writeLines(enrich$gene, "out/enrichr_genelist.txt")

## Manual annotation: each cluster gets a label based on its markers
## (dotplot 03 + cluster_markers.csv). E.g. cl.19 = PAX6+, NEUROG1/2+;
## cl.9 = EOMES+ MKI67+; cl.18 = CX3CR1, C1QB (microglia); cl.23 = CLDN5 (endothelium)...
## NOTE: if you change parameters (dims, resolution) the cluster numbers change
##       and this table must be revised!
annot <- c(
  "6"  = "Dorsal radial glia",          "12" = "Dorsal radial glia",
  "14" = "Dorsal radial glia",          "13" = "Dividing radial glia",
  "26" = "Dividing radial glia",      "29" = "Midline radial glia",
  "30" = "Midline radial glia", "19" = "NEUROG2+ progenitor (RG→IPC)",
  "9"  = "Dividing IPC",              "10" = "IPC (EOMES+)",
  "17" = "Immature excitatory neuron", "0"  = "Immature excitatory neuron",
  "4"  = "Cortical excitatory neuron", "5"  = "Cortical excitatory neuron",
  "8"  = "Cortical excitatory neuron", "22" = "Diencephalic excitatory neuron",
  "28" = "Diencephalic excitatory neuron",
  "1"  = "Ventral progenitor (ASCL1+/DLX+)", "3" = "Ventral progenitor (ASCL1+/DLX+)",
  "16" = "Ventral progenitor (ASCL1+/DLX+)",
  "2"  = "GABAergic neuron", "7" = "GABAergic neuron", "11" = "GABAergic neuron",
  "15" = "GABAergic neuron", "20" = "GABAergic neuron", "25" = "GABAergic neuron",
  "24" = "OPC", "18" = "Microglia", "23" = "Endothelium", "21" = "Mural cells",
  "27" = "Erythrocytes", "31" = "Neural crest / fibroblast")
ordre <- c("Dorsal radial glia","Dividing radial glia","Midline radial glia",
  "NEUROG2+ progenitor (RG→IPC)","Dividing IPC","IPC (EOMES+)",
  "Immature excitatory neuron","Cortical excitatory neuron","Diencephalic excitatory neuron",
  "Ventral progenitor (ASCL1+/DLX+)","GABAergic neuron","OPC","Microglia","Endothelium",
  "Mural cells","Erythrocytes","Neural crest / fibroblast")
seu$cell_annot <- factor(unname(annot[as.character(seu$seurat_clusters)]), levels = ordre)

## Safety check: with another Seurat version the cluster numbers may change.
## Each cell is compared with the reference annotation
## (data/annotation_reference.csv). If a cluster does not match, each cluster gets
## the majority label of the reference (no manual changes needed).
ref_file <- "data/annotation_reference.csv"
if (file.exists(ref_file)) {
  ref <- read.csv(ref_file)
  ref_lab <- ref$cell_annot[match(colnames(seu), ref$cell_id)]
  acord <- tapply(as.character(seu$cell_annot) == ref_lab, seu$seurat_clusters, mean, na.rm = TRUE)
  cat("Agreement with the reference per cluster (%):\n"); print(round(100 * acord))
  if (any(is.na(acord) | acord < 0.7)) {
    message("WARNING: clusters do not match the 'annot' table ",
            "(probably another Seurat version). Applying the majority label.")
    majoria <- tapply(ref_lab, seu$seurat_clusters,
                      function(x) names(which.max(table(x))))
    seu$cell_annot <- factor(unname(majoria[as.character(seu$seurat_clusters)]), levels = ordre)
  }
}
stopifnot(!any(is.na(seu$cell_annot)))
Idents(seu) <- "cell_annot"

## 7. Figures -----------------------------------------------------------
p1 <- DimPlot(seu, group.by = "seurat_clusters", label = TRUE, label.size = 3) + NoLegend() +
      ggtitle("Clusters (Louvain, res = 0.5)")
p2 <- DimPlot(seu, group.by = "cell_annot", label = TRUE, repel = TRUE, label.size = 3) +
      NoLegend() + ggtitle("Cell types (manual annotation)")
p3 <- DimPlot(seu, group.by = "tissue") + ggtitle("Brain region")
p4 <- DimPlot(seu, group.by = "cell_type") + ggtitle("Original annotation (authors, CELLxGENE)") +
      theme(legend.text = element_text(size = 7))
ggsave("out/04_UMAP_clusters_annotation.png", (p1 | p2) / (p3 | p4), width = 15, height = 12, dpi = 150)

p <- FeaturePlot(seu, gene, order = TRUE, pt.size = 0.3) +
     scale_colour_gradientn(colours = c("grey85","#fdbb84","#e34a33","#7f0000")) +
     ggtitle(paste(gene, "(log-normalised expression)"))
ggsave("out/05_UMAP_NEUROG2.png", p | p2, width = 15, height = 6.5, dpi = 150)

## NEUROG2 in the context of the cortical neurogenesis cascade
p <- FeaturePlot(seu, c("PAX6","NEUROG2","EOMES","NEUROD2"), order = TRUE,
                 pt.size = 0.2, ncol = 4)
ggsave("out/06_UMAP_cascade_PAX6_NEUROG2_EOMES_NEUROD2.png", p, width = 18, height = 4.5, dpi = 150)

p <- VlnPlot(seu, gene, pt.size = 0) + NoLegend() + xlab(NULL) +
     ggtitle(paste(gene, "by cell type"))
ggsave("out/07_Violin_NEUROG2.png", p, width = 10, height = 5.5, dpi = 150)

p <- DotPlot(seu, features = c("PAX6","HES1","MKI67","NEUROG1","NEUROG2","EOMES",
                               "NEUROD2","SATB2","ASCL1","DLX2","GAD2","PDGFRA","CX3CR1","CLDN5")) +
     RotatedAxis() + ylab(NULL) + xlab(NULL)
ggsave("out/08_DotPlot_NEUROG2_markers.png", p, width = 10, height = 6, dpi = 150)

## NEUROG2 paralogs found with BLAST (team's part): where are they expressed?
## Shows the order NEUROG1/2 (progenitors) -> NEUROD4 (IPC) -> NEUROD6/2 (neurons)
paralegs <- c("NEUROG1","NEUROG2","NEUROG3","NEUROD4","NEUROD1","NEUROD6","NEUROD2",
              "ATOH1","OLIG3","BHLHA15","SCX")
paralegs <- paralegs[paralegs %in% rownames(seu)]
llinatge <- c("Dorsal radial glia","Dividing radial glia","NEUROG2+ progenitor (RG→IPC)",
              "Dividing IPC","IPC (EOMES+)","Immature excitatory neuron",
              "Cortical excitatory neuron","Ventral progenitor (ASCL1+/DLX+)","GABAergic neuron")
sub <- subset(seu, idents = llinatge)
Idents(sub) <- factor(Idents(sub), levels = rev(llinatge))
p <- DotPlot(sub, features = paralegs) + RotatedAxis() + xlab(NULL) + ylab(NULL) +
     ggtitle("bHLH paralogs of NEUROG2 (BLAST) along the cortical lineage")
ggsave("out/09_DotPlot_paralogs_BLAST.png", p, width = 10, height = 5.5, dpi = 150)
d <- FetchData(sub, paralegs); d$tipus <- Idents(sub)
tab_par <- d %>% group_by(tipus) %>% summarise(across(all_of(paralegs), ~ round(100 * mean(.x > 0), 1)))
write.csv(tab_par, "out/paralogs_pct_by_celltype.csv", row.names = FALSE)
rm(sub, d); invisible(gc())

## 8. Summary table: % of cells expressing NEUROG2 and mean per cell type ----
expr <- FetchData(seu, gene)[, 1]
tab <- data.frame(cell_annot = seu$cell_annot, expr = expr) %>%
  group_by(cell_annot) %>%
  summarise(n_cells = n(), pct_expressing = round(100 * mean(expr > 0), 1),
            mean_lognorm = round(mean(expr), 3)) %>% arrange(desc(pct_expressing))
print(as.data.frame(tab)); write.csv(tab, "out/NEUROG2_per_cell_type.csv", row.names = FALSE)

## Comparison with the authors' annotation
write.csv(table(seu$cell_annot, seu$cell_type), "out/annotation_vs_authors.csv")

## Statistical test: NEUROG2 in NEUROG2+ progenitors/IPCs vs the rest
prog <- c("NEUROG2+ progenitor (RG→IPC)","Dividing IPC","IPC (EOMES+)")
seu$grup <- ifelse(seu$cell_annot %in% prog, "IPC/progenitor", "rest")
print(FindMarkers(seu, ident.1 = "IPC/progenitor", group.by = "grup", features = gene,
                  logfc.threshold = 0, min.pct = 0))

## 9. Link with ChIP-seq: module score of NEUROG2 target genes --------------
##    Target genes from the ChIP-seq part (ChIPseeker, E14.5 mouse cortex).
##    Mouse symbols are converted to human by upper case (Dll1 -> DLL1).
##    Requires data/Neurog2_ChIP_target_genes.csv
targets_file <- "data/Neurog2_ChIP_target_genes.csv"
if (file.exists(targets_file)) {
  targets <- read.csv(targets_file)
  all_t  <- intersect(toupper(unique(targets$SYMBOL)), rownames(seu))
  prom_t <- intersect(toupper(unique(targets$SYMBOL[targets$has_promoter_peak])), rownames(seu))
  cat("ChIP targets found:", length(all_t), "| with promoter peak:", length(prom_t), "\n")
  seu <- AddModuleScore(seu, features = list(all_t),  name = "ChIP_all",  seed = 42)
  seu <- AddModuleScore(seu, features = list(prom_t), name = "ChIP_prom", seed = 42)
  p1 <- FeaturePlot(seu, "ChIP_prom1", order = TRUE) + ggtitle("ChIP-seq targets (promoter peak)")
  p2 <- VlnPlot(seu, "ChIP_all1",  pt.size = 0) + NoLegend() + xlab(NULL) + ggtitle("All targets")
  p3 <- VlnPlot(seu, "ChIP_prom1", pt.size = 0) + NoLegend() + xlab(NULL) + ggtitle("Targets with promoter peak")
  ggsave("out/10_ChIP_targets_modulescore.png", p1 | (p2 / p3), width = 15, height = 8, dpi = 300)
  write.csv(aggregate(cbind(ChIP_all1, ChIP_prom1) ~ cell_annot, seu@meta.data, mean),
            "out/ChIP_target_score_by_celltype.csv", row.names = FALSE)
}

saveRDS(seu, "out/seu_annotated.rds")
sessionInfo()
