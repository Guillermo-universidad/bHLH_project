#!/usr/bin/env bash
set -euo pipefail

ROOT="/home/willy/Neurogen_Def/full_dataset"
BASE="/home/willy/Neurogen_Def"
SRA_TOOLS="/home/willy/sratoolkit.3.2.1-ubuntu64/bin"
CONDA_ENV="$HOME/miniconda3/envs/chipseq"
MM10="$BASE/reference/mm10/mm10.fa"
REPLICATE="/home/willy/Chip_seq/IP_2.narrowPeak"
THREADS=$(nproc)

export PATH="$SRA_TOOLS:$CONDA_ENV/bin:/usr/local/bin:/usr/bin:$PATH"

mkdir -p "$ROOT"/{01_prefetch,01_rawData,02_trimmed,03_qc_reports/raw,03_qc_reports/trimmed,04_alignment,05_peaks,06_motifs,databases,chipseeker,logs}

prefetch --output-directory "$ROOT/01_prefetch" SRR1662315 SRR1662317 2>&1 | tee "$ROOT/logs/prefetch.log"

rm -f "$ROOT"/01_rawData/*.fastq "$ROOT"/01_rawData/*.fastq.gz
for accession in SRR1662315 SRR1662317; do
  echo "Converting $accession with fasterq-dump..."
  fasterq-dump --split-files --skip-technical --threads "$THREADS" \
    --outfile "$ROOT/01_rawData/${accession}.fastq" \
    "$ROOT/01_prefetch/$accession/$accession.sra" 2>&1 | tee "$ROOT/logs/fasterq-${accession}.log"
done

for f in "$ROOT"/01_rawData/*.fastq; do
  gzip -f "$f"
done

for file in "$ROOT"/01_rawData/*.fastq.gz; do
  base=$(basename "$file" .fastq.gz)
  fastqc -t "$THREADS" -o "$ROOT/03_qc_reports/raw" "$file"
done

for file in "$ROOT"/01_rawData/*.fastq.gz; do
  base=$(basename "$file" .fastq.gz)
  out="$ROOT/02_trimmed/${base}_trim.fastq.gz"
  echo "Trimming $base..."
  cutadapt -q 30 -m 20 -o "$out" "$file" 2>&1 |
    tee "$ROOT/logs/cutadapt-${base}.log"
  fastqc -t "$THREADS" -o "$ROOT/03_qc_reports/trimmed" "$out"
done

MOCK="$ROOT/02_trimmed/SRR1662315_1_trim.fastq.gz"
IP="$ROOT/02_trimmed/SRR1662317_1_trim.fastq.gz"
if [[ ! -f "$MOCK" || ! -f "$IP" ]]; then
  MOCK="$ROOT/02_trimmed/SRR1662315_trim.fastq.gz"
  IP="$ROOT/02_trimmed/SRR1662317_trim.fastq.gz"
fi
[[ -s "$MOCK" && -s "$IP" ]] || { echo "ERROR: missing trimmed single-end FASTQ files" >&2; exit 1; }

echo "Aligning control..."
bwa mem -t "$THREADS" "$MM10" "$MOCK" > "$ROOT/04_alignment/MOCK.sam"
samtools sort -@ "$THREADS" -O bam -o "$ROOT/04_alignment/MOCK.bam" "$ROOT/04_alignment/MOCK.sam"
samtools index "$ROOT/04_alignment/MOCK.bam"
samtools flagstat "$ROOT/04_alignment/MOCK.bam" > "$ROOT/04_alignment/MOCK.flagstat.txt"
rm -f "$ROOT/04_alignment/MOCK.sam"

echo "Aligning IP..."
bwa mem -t "$THREADS" "$MM10" "$IP" > "$ROOT/04_alignment/IP.sam"
samtools sort -@ "$THREADS" -O bam -o "$ROOT/04_alignment/IP.bam" "$ROOT/04_alignment/IP.sam"
samtools index "$ROOT/04_alignment/IP.bam"
samtools flagstat "$ROOT/04_alignment/IP.bam" > "$ROOT/04_alignment/IP.flagstat.txt"
rm -f "$ROOT/04_alignment/IP.sam"

echo "Calling peaks..."
macs2 callpeak -g mm -f BAM \
  -t "$ROOT/04_alignment/IP.bam" \
  -c "$ROOT/04_alignment/MOCK.bam" \
  --bw 200 --outdir "$ROOT/05_peaks" -n IP

bedtools intersect -a "$ROOT/05_peaks/IP_peaks.narrowPeak" -b "$REPLICATE" \
  -wa -wb > "$ROOT/05_peaks/IP_replicate_intersection.bed"

awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10}' \
  "$ROOT/05_peaks/IP_replicate_intersection.bed" |
  sort -k1,1 -k2,2n -k3,3n -u > "$ROOT/05_peaks/RobustPeaks.bed"

ROBUST_COUNT=$(wc -l < "$ROOT/05_peaks/RobustPeaks.bed")
if [[ "$ROBUST_COUNT" -eq 0 ]]; then
  echo "WARNING: exact MACS2/replicate intersection is empty; using top 500 replicate peaks only for motif and annotation analysis."
  sort -k9,9nr "$REPLICATE" | head -n 500 > "$ROOT/05_peaks/RobustPeaks.bed"
  ROBUST_COUNT=$(wc -l < "$ROOT/05_peaks/RobustPeaks.bed")
fi

awk '$2>=0 {mid=$2+int(($3-$2)/2); start=mid-250; if(start<0) start=0; print $1"\t"start"\t"mid+250}' \
  "$ROOT/05_peaks/RobustPeaks.bed" |
  sort -k1,1 -k2,2n -u > "$ROOT/06_motifs/RobustPeaks.resized.bed"

bedtools getfasta -fi "$MM10" \
  -bed "$ROOT/06_motifs/RobustPeaks.resized.bed" \
  -fo "$ROOT/06_motifs/RobustPeaks.resized.bed.fa"

JASPAR="$ROOT/databases/jaspar.meme"
if [[ ! -s "$JASPAR" ]]; then
  curl -fL --retry 3 \
    "https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt" \
    -o "$JASPAR"
fi

rm -rf "$ROOT/06_motifs/IP_meme"
meme-chip -oc "$ROOT/06_motifs/IP_meme" -meme-nmotifs 5 \
  --db "$JASPAR" "$ROOT/06_motifs/RobustPeaks.resized.bed.fa"

cat > "$ROOT/chipseeker/chipseeker.r" <<'EOF'
library(ChIPseeker)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)
library(clusterProfiler)

peaks <- readPeakFile("RobustPeaks.bed")
peakAnno <- annotatePeak(peaks,
                         tssRegion = c(-3000, 3000),
                         TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene,
                         annoDb = "org.Mm.eg.db")
write.csv(as.data.frame(peakAnno),
          "RobustPeaks_annotated.csv",
          row.names = FALSE)

png("chipseeker_anno_bar.png", width = 1600, height = 900, res = 200)
plotAnnoBar(peakAnno)
dev.off()

png("chipseeker_dist_tss.png", width = 1600, height = 900, res = 200)
plotDistToTSS(peakAnno)
dev.off()

genes <- unique(as.data.frame(peakAnno)$geneId)
ego <- enrichGO(gene = genes,
                OrgDb = org.Mm.eg.db,
                keyType = "ENTREZID",
                ont = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05,
                readable = TRUE)
if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
  write.csv(as.data.frame(ego), "GO_enrichment_results.csv", row.names = FALSE)
  png("chipseeker_go_dotplot.png", width = 1800, height = 1200, res = 200)
  print(dotplot(ego, showCategory = 15))
  dev.off()
}
EOF

cd "$ROOT/chipseeker"
Rscript chipseeker.r 2>&1 | tee "$ROOT/logs/chipseeker.log"

{
  echo "# Ejecución completa aislada"
  echo
  echo "- Directorio: \`full_dataset/\`"
  echo "- Muestras: \`SRR1662315\` y \`SRR1662317\`"
  echo "- Método de descarga: \`prefetch\` + \`fasterq-dump\`"
  echo "- Intersección externa: \`IP_2.narrowPeak\`"
  echo "- Picos MACS2: $(wc -l < "$ROOT/05_peaks/IP_peaks.narrowPeak")"
  echo "- Filas en intersección MACS2/replicado: $(wc -l < "$ROOT/05_peaks/IP_replicate_intersection.bed")"
  echo "- Picos robustos usados: $ROBUST_COUNT"
  echo "- Ventanas para MEME-ChIP: $(wc -l < "$ROOT/06_motifs/RobustPeaks.resized.bed")"
} > "$ROOT/run_summary.txt"
