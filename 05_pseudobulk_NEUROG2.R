# ############ ############ ############
#  NEUROG2 - pseudobulk analysis of the Telencephalon dataset
#  Adapted from the class script 04_process_counts.R (PGB, RNA-seq session)
#
#  Dataset: Braun et al. (2023) Science, CELLxGENE "Telencephalon"
#           (dataset_id 675873e1-3f1d-4bd5-9fad-3ce8a5ad98e1, 377,022 cells)
#  Pseudobulk: the counts of all cells of the same donor x region x cell type
#              were summed (only groups with >= 50 cells; 346,877 cells,
#              11 donors, 71 pseudobulk samples, 45,287 genes), so each column is one "sample", like A_05, B_06...
#              in class. Column names: <donor>_<Region>-<CellType>
#              Region:   Dorsal (cortex) / Ventral (striatum)
#              CellType: RG (radial glia), IPC (neuronal IPC),
#                        Neuroblast, Neuron, Glioblast
# ############ ############ ############

# Install once if needed:
# install.packages(c("ggplot2", "matrixStats", "reshape2", "pheatmap"))

# Open this script in RStudio and use Session > Set Working Directory >
# To Source File Location (the counts file must be in the same folder).

# Read table of counts (same format as the featureCounts output used in class)
counts <- read.table(file = "telencephalon_pseudobulk_counts.txt", sep = "\t",
                     header = TRUE, dec = ".", stringsAsFactors = FALSE,
                     check.names = FALSE)

# Separate first columns with annotations
counts.m <- as.matrix(counts[, 7:ncol(counts)])
rownames(counts.m) <- counts$Geneid
Annot.RNAseq <- counts[, c(1:6)]
dim(counts.m)   # genes x pseudobulk samples

# Information about each sample, taken from its name
samples   <- colnames(counts.m)
donor     <- sub("_.*", "", samples)
group     <- sub(".*_", "", samples)            # e.g. "Dorsal-IPC"
region    <- factor(sub("-.*", "", group))      # Dorsal / Ventral
cell.type <- factor(sub(".*-", "", group),
                    levels = c("RG", "IPC", "Neuroblast", "Neuron", "Glioblast"))
cond      <- factor(group, levels = c(paste0("Dorsal-",  levels(cell.type)),
                                      paste0("Ventral-", levels(cell.type))))
table(cond)

# ############ ############ ############
#  Number of counts per sample (library sizes)
# ############ ############ ############
sample.totals <- colSums(counts.m)
sample.totals
par(mar = c(9, 4, 3, 1))
barplot(sample.totals / 1e6, las = 2, cex.names = 0.5,
        main = "Total counts per pseudobulk sample", ylab = "Millions of counts")

# ############ ############ ############
#  Normalization (CPM)
# ############ ############ ############
cpm.matrx <- t(t(counts.m) / sample.totals) * 1e6
colSums(cpm.matrx)   # every sample normalised to 1M counts

# ############
#  PCA plot
# ############
library(ggplot2)
library(matrixStats)

# As in class: top 100 most variable genes. CPM values span several orders of
# magnitude, so we use log2(CPM + 1) to stop a few huge genes dominating.
log.cpm <- log2(cpm.matrx + 1)
top100 <- head(order(rowVars(log.cpm), decreasing = TRUE), 100)
pca <- prcomp(t(log.cpm[top100, ]), center = TRUE, scale = TRUE)
summary(pca)

pca.df <- data.frame(pca$x[, 1:2], cell.type = cell.type, region = region)
p.pca <- ggplot(pca.df, aes(x = PC1, y = PC2, colour = cell.type, shape = region)) +
  geom_point(size = 3, alpha = 0.85) +
  xlab(paste0("PC1 (", round(summary(pca)$importance[2, "PC1"] * 100), "%)")) +
  ylab(paste0("PC2 (", round(summary(pca)$importance[2, "PC2"] * 100), "%)")) +
  labs(colour = "Cell type", shape = "Region") + theme_bw()
p.pca
ggsave("PB1_PCA.png", p.pca, width = 7, height = 5, dpi = 200)

# ############ ############ ############ ############
# Expression distribution of selected genes between groups
# ############ ############ ########################
# NEUROG2, its partners along the cortical lineage and ventral markers
markers <- c("PAX6", "HES1", "NEUROG2", "NEUROG1", "EOMES",
             "NEUROD4", "NEUROD2", "NEUROD6", "DLX2", "GAD2")
library(reshape2)
data.df <- as.data.frame(t(cpm.matrx[markers, ]))
data.df$Cond <- cond
n <- reshape2::melt(data.df, id.vars = "Cond")

# Boxplot of NEUROG2 alone
p.box1 <- ggplot(subset(n, variable == "NEUROG2"),
                 aes(x = Cond, y = value, fill = Cond)) +
  geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.15, size = 1) +
  ylab("NEUROG2 (CPM)") + xlab(NULL) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
p.box1
ggsave("PB2_boxplot_NEUROG2.png", p.box1, width = 7, height = 4.5, dpi = 200)

# Boxplot with facet by gene
p.box2 <- ggplot(n, aes(x = Cond, y = value, fill = Cond)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(. ~ variable, scales = "free_y", ncol = 5) +
  ylab("CPM") + xlab(NULL) + theme_bw() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
p.box2
ggsave("PB3_boxplots_markers.png", p.box2, width = 14, height = 6, dpi = 200)

# ############
#  Heatmap of marker genes
# ############
library(pheatmap)
ha_col <- data.frame(CellType = cell.type, Region = region, row.names = samples)
heatcol <- colorRampPalette(c("blue", "white", "red"), space = "rgb")
ord <- order(region, cell.type)   # columns ordered by region and cell type
pheatmap(log2(cpm.matrx[markers, ord] + 1), col = heatcol(256),
         cluster_rows = FALSE, cluster_cols = FALSE,
         scale = "row", show_rownames = TRUE, show_colnames = FALSE,
         annotation_col = ha_col, main = "Marker genes (log2 CPM, row-scaled)",
         filename = "PB4_heatmap_markers.png", width = 10, height = 4.5)

# ############
#  Summary table: mean NEUROG2 CPM per group and statistical test
# ############
ngn2 <- cpm.matrx["NEUROG2", ]
summary.tab <- aggregate(ngn2, by = list(Group = cond), FUN = function(x)
  c(n_samples = length(x), mean_CPM = round(mean(x), 1), sd_CPM = round(sd(x), 1)))
summary.tab <- do.call(data.frame, summary.tab)
colnames(summary.tab) <- c("Group", "n_samples", "mean_CPM", "sd_CPM")
summary.tab
write.csv(summary.tab, "PB_NEUROG2_by_group.csv", row.names = FALSE)

# Dorsal vs ventral progenitors (RG + IPC + neuroblasts):
# Wilcoxon rank-sum test on the pseudobulk samples (each sample = 1 value)
prog <- cell.type %in% c("RG", "IPC", "Neuroblast")
wilcox.test(ngn2[prog & region == "Dorsal"], ngn2[prog & region == "Ventral"])
