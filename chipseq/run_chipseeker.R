library(ChIPseeker)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)
library(clusterProfiler)

peaks <- readPeakFile("../RobustPeaks.bed")
peakAnno <- annotatePeak(
  peaks,
  tssRegion = c(-3000, 3000),
  TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene,
  annoDb = "org.Mm.eg.db"
)

annotation <- as.data.frame(peakAnno)
write.csv(annotation, "RobustPeaks_annotated.csv", row.names = FALSE)

png("chipseeker_anno_bar.png", width = 1600, height = 900, res = 200)
plotAnnoBar(peakAnno)
dev.off()

png("chipseeker_dist_tss.png", width = 1600, height = 900, res = 200)
plotDistToTSS(peakAnno)
dev.off()

genes <- unique(annotation$geneId)
ego <- enrichGO(
  gene = genes,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  readable = TRUE
)

go <- as.data.frame(ego)
if (nrow(go) > 0) {
  write.csv(go, "GO_BP_enrichment.csv", row.names = FALSE)
  png("chipseeker_go_dotplot.png", width = 1800, height = 1200, res = 200)
  print(dotplot(ego, showCategory = 15))
  dev.off()
}
