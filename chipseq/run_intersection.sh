#!/usr/bin/env bash
set -euo pipefail

ROOT="/home/willy/Neurogen_Def/full_dataset"
OUT="$ROOT/replicate_intersection"
MACS2="$ROOT/05_peaks/IP_peaks.narrowPeak"
REPLICATE="$ROOT/IP_2/SRX16374389.05.bed"

[[ -s "$MACS2" ]] || { echo "ERROR: missing MACS2 peaks: $MACS2" >&2; exit 1; }
[[ -s "$REPLICATE" ]] || { echo "ERROR: missing replicate peaks: $REPLICATE" >&2; exit 1; }
mkdir -p "$OUT"

bedtools intersect -a "$MACS2" -b "$REPLICATE" -u > "$OUT/RobustPeaks.bed"
bedtools intersect -a "$MACS2" -b "$REPLICATE" -wa -wb \
  > "$OUT/IP_replicate_intersection.bed"

[[ -s "$OUT/RobustPeaks.bed" ]] || {
  echo "ERROR: no MACS2 peaks overlap the supplied replicate." >&2
  exit 1
}

echo "MACS2 peaks: $(wc -l < "$MACS2")"
echo "Replicate peaks: $(wc -l < "$REPLICATE")"
echo "Unique overlapping MACS2 peaks: $(wc -l < "$OUT/RobustPeaks.bed")"
echo "Overlap pairs: $(wc -l < "$OUT/IP_replicate_intersection.bed")"
