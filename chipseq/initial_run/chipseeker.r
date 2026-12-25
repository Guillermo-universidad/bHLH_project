library(ChIPseeker)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)
library(clusterProfiler)

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene

# 1. Cargar los picos robustos (usa RobustPeaks.bed)
peaks <- readPeakFile("RobustPeaks.bed")

# 2. Anotar los picos respecto a elementos genómicos (TSS +/- 3 kb)
peakAnno <- annotatePeak(peaks,
                         tssRegion = c(-3000, 3000),
                         TxDb = txdb,
                         annoDb = "org.Mm.eg.db")

# Guardar tabla completa de picos anotados y genes asociados
write.csv(as.data.frame(peakAnno), "RobustPeaks_annotated.csv", row.names = FALSE)

# 3. Figuras de preferencia de unión genómica (para insertar en el PPT)
png("chipseeker_anno_bar.png", width = 1600, height = 900, res = 200)
plotAnnoBar(peakAnno)
dev.off()

png("chipseeker_dist_tss.png", width = 1600, height = 900, res = 200)
plotDistToTSS(peakAnno, title = "Distribution of Neurog2 binding loci relative to TSS")
dev.off()

# 4. Análisis funcional (Gene Ontology - Biological Process)
genes <- unique(as.data.frame(peakAnno)$geneId)
ego <- enrichGO(gene = genes,
                OrgDb = org.Mm.eg.db,
                keyType = "ENTREZID",
                ont = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05,
                readable = TRUE)

png("chipseeker_go_dotplot.png", width = 1800, height = 1200, res = 200)
dotplot(ego, showCategory = 15)
dev.off()