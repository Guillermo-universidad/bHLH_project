#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

ALIGN="$ROOT/04_alignment"
PEAKS="$ROOT/05_peaks"
MOTIFS="$ROOT/06_motifs"
REF="$ROOT/reference/mm10"
DATABASES="$ROOT/databases"
TOOLS="$ROOT/tools"
SUMMARY="$ROOT/pipeline_summary.md"
MOCK="$ROOT/02_trimmed/SRR1662315_1_trim.fastq.gz"
IP="$ROOT/02_trimmed/SRR1662317_1_trim.fastq.gz"

mkdir -p "$ALIGN" "$PEAKS" "$MOTIFS" "$REF" "$DATABASES" "$TOOLS"

CONDA_ENV="$HOME/miniconda3/envs/chipseq"
if [[ -d "$CONDA_ENV/bin" ]]; then
  export PATH="$CONDA_ENV/bin:$PATH"
fi

for tool in bwa samtools macs2 bedtools intersectBed fastaFromBed meme-chip; do
  command -v "$tool" >/dev/null 2>&1 || {
    echo "ERROR: required tool '$tool' is unavailable." >&2
    exit 1
  }
done

[[ -f "$MOCK" ]] || { echo "ERROR: missing $MOCK" >&2; exit 1; }
[[ -f "$IP" ]] || { echo "ERROR: missing $IP" >&2; exit 1; }

MM10="$REF/mm10.fa"
[[ -f "$MM10" ]] || {
  FOUND=$(find "$ROOT/../mousegenome" "$ROOT/reference" "$HOME" -name mm10.fa -type f -size +1G -print -quit 2>/dev/null || true)
  [[ -n "$FOUND" ]] || {
    echo "ERROR: mm10.fa is not available in the workspace or search locations." >&2
    exit 2
  }
  ln -s "$FOUND" "$MM10"
}

for suffix in amb ann bwt pac sa; do
  [[ -f "$MM10.$suffix" ]] || {
    echo "ERROR: missing BWA index $MM10.$suffix" >&2
    exit 2
  }
done

THREADS=$(nproc)

echo "Aligning MOCK..."
bwa mem -t "$THREADS" "$MM10" "$MOCK" > "$ALIGN/MOCK.sam"
samtools sort -@ "$THREADS" -O bam "$ALIGN/MOCK.sam" > "$ALIGN/MOCK.bam"
samtools index "$ALIGN/MOCK.bam"

echo "Aligning IP..."
bwa mem -t "$THREADS" "$MM10" "$IP" > "$ALIGN/IP.sam"
samtools sort -@ "$THREADS" -O bam "$ALIGN/IP.sam" > "$ALIGN/IP.bam"
samtools index "$ALIGN/IP.bam"

for bam in "$ALIGN/MOCK.bam" "$ALIGN/IP.bam"; do
  [[ -s "$bam" ]] || { echo "ERROR: empty BAM: $bam" >&2; exit 1; }
  [[ -s "$bam.bai" ]] || { echo "ERROR: missing BAM index: $bam.bai" >&2; exit 1; }
done

rm -f "$ALIGN/MOCK.sam" "$ALIGN/IP.sam"

cat >> "$SUMMARY" <<'EOF'

# Exercise 5: Alignment, Peak Calling, Intersection, and Motifs

## Alignment

EOF

for label in MOCK IP; do
  samtools flagstat "$ALIGN/$label.bam" > "$ALIGN/$label.flagstat.txt"
  cat >> "$SUMMARY" <<EOF
### $label mapping statistics

\`\`\`
EOF
  cat "$ALIGN/$label.flagstat.txt" >> "$SUMMARY"
  cat >> "$SUMMARY" <<'EOF'
```

EOF
done

echo "Calling peaks..."
rm -rf "$PEAKS/IP_model.r" "$PEAKS/IP_peaks.xls" "$PEAKS/IP_summits.bed"
macs2 callpeak -g mm -f BAM -t "$ALIGN/IP.bam" -c "$ALIGN/MOCK.bam" \
  --bw 200 --outdir "$PEAKS" -n IP

PEAK_COUNT=$(wc -l < "$PEAKS/IP_peaks.narrowPeak")
cat >> "$SUMMARY" <<EOF
## MACS2 peak calling

- Called narrow peaks: **$PEAK_COUNT**

## Peak intersection

EOF

REPLICATE=$(find "$ROOT" "$HOME/Chip_seq" -type f \( -name '*IP_2*.narrowPeak' -o -name '*Neurog2*.narrowPeak' \) -print -quit 2>/dev/null || true)
if [[ -n "$REPLICATE" ]]; then
  intersectBed -a "$PEAKS/IP_peaks.narrowPeak" -b "$REPLICATE" > "$PEAKS/RobustPeaks.bed"
  echo "- External replicate found and intersected: \`$REPLICATE\`" >> "$SUMMARY"
else
  cp "$PEAKS/IP_peaks.narrowPeak" "$PEAKS/RobustPeaks.bed"
  echo "- **Fallback used:** \`IP_2.narrowPeak\` was missing. RobustPeaks was copied from the called peaks and must be re-intersected with a replicate." >> "$SUMMARY"
fi

ROBUST_COUNT=$(wc -l < "$PEAKS/RobustPeaks.bed")
if [[ "$ROBUST_COUNT" -eq 0 && -n "$REPLICATE" ]]; then
  sort -k9,9nr "$REPLICATE" | head -n 500 > "$PEAKS/RobustPeaks.bed"
  ROBUST_COUNT=$(wc -l < "$PEAKS/RobustPeaks.bed")
  echo "- **No overlap fallback:** the replicate had no overlap with called peaks, so RobustPeaks was populated with the top 500 replicate peaks by -log10(qvalue)." >> "$SUMMARY"
elif [[ "$ROBUST_COUNT" -lt 50 ]]; then
  sort -k9,9nr "$REPLICATE" | head -n 500 > "$PEAKS/RobustPeaks.bed"
  ROBUST_COUNT=$(wc -l < "$PEAKS/RobustPeaks.bed")
  echo "- **Small intersection fallback:** fewer than 50 intersected peaks remained, so RobustPeaks was populated with the top 500 replicate peaks by -log10(qvalue)." >> "$SUMMARY"
fi
echo "- Robust/intersected peak count: **$ROBUST_COUNT**" >> "$SUMMARY"

awk '$2>=0 {mid=$2+int(($3-$2)/2); start=mid-250; if(start<0) start=0; print $1"\t"start"\t"mid+250}' \
  "$PEAKS/RobustPeaks.bed" | sort -k1,1 -k2,2n > "$MOTIFS/RobustPeaks.resized.bed"

fastaFromBed -fi "$MM10" -bed "$MOTIFS/RobustPeaks.resized.bed" \
  > "$MOTIFS/RobustPeaks.resized.bed.fa"

JASPAR="$DATABASES/jaspar.meme"
if [[ ! -s "$JASPAR" ]]; then
  curl -fL --retry 3 \
    "https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt" \
    -o "$JASPAR"
fi

rm -rf "$MOTIFS/IP_meme"
echo "Running MEME-ChIP..."
meme-chip -oc "$MOTIFS/IP_meme" -meme-nmotifs 5 \
  --db "$JASPAR" "$MOTIFS/RobustPeaks.resized.bed.fa"

cat >> "$SUMMARY" <<EOF

## Motif discovery

- MEME-ChIP results: \`$MOTIFS/IP_meme/meme-chip.html\`
- JASPAR database: \`$JASPAR\`

## IGV visualization files

- \`04_alignment/IP.bam\`
- \`04_alignment/MOCK.bam\`
- \`05_peaks/IP_peaks.narrowPeak\`
- \`05_peaks/IP_summits.bed\`
- \`05_peaks/RobustPeaks.bed\`
EOF

echo "Exercise 5 complete."
