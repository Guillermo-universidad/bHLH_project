#!/usr/bin/env bash
set -euo pipefail

ROOT="/home/willy/Neurogen_Def/full_dataset"
OUT="$ROOT/unfiltered_macs2"
MM10="/home/willy/Neurogen_Def/reference/mm10/mm10.fa"
JASPAR="$ROOT/databases/jaspar.meme"

mkdir -p "$OUT/chipseeker"
cp "$ROOT/05_peaks/IP_peaks.narrowPeak" "$OUT/IP_peaks.narrowPeak"

awk 'BEGIN{OFS="\t"} {
  mid=$2+int(($3-$2)/2)
  start=mid-250
  if(start<0) start=0
  print $1,start,mid+250
}' "$OUT/IP_peaks.narrowPeak" > "$OUT/IP_peaks_500bp.bed"

bedtools getfasta -fi "$MM10" \
  -bed "$OUT/IP_peaks_500bp.bed" \
  -fo "$OUT/IP_peaks_500bp.fa"

meme-chip -oc "$OUT/IP_meme" -meme-nmotifs 5 \
  --db "$JASPAR" "$OUT/IP_peaks_500bp.fa"

cp "$OUT/IP_peaks.narrowPeak" "$OUT/chipseeker/IP_peaks.narrowPeak"
cd "$OUT/chipseeker"
/usr/bin/Rscript - <<'RSCRIPT'
library(ChIPseeker)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)
library(clusterProfiler)

peaks <- readPeakFile("IP_peaks.narrowPeak")
peakAnno <- annotatePeak(
  peaks,
  tssRegion = c(-3000, 3000),
  TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene,
  annoDb = "org.Mm.eg.db"
)
write.csv(as.data.frame(peakAnno), "IP_peaks_annotated.csv", row.names = FALSE)

png("anno_bar.png", width = 1600, height = 900, res = 200)
plotAnnoBar(peakAnno)
dev.off()

png("dist_tss.png", width = 1600, height = 900, res = 200)
plotDistToTSS(peakAnno)
dev.off()

genes <- unique(as.data.frame(peakAnno)$geneId)
ego <- enrichGO(
  gene = genes,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  readable = TRUE
)
if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
  write.csv(as.data.frame(ego), "GO_BP_enrichment.csv", row.names = FALSE)
  png("go_dotplot.png", width = 1800, height = 1200, res = 200)
  print(dotplot(ego, showCategory = 15))
  dev.off()
}
RSCRIPT
