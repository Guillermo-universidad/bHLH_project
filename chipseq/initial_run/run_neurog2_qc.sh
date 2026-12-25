#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

RAW="$ROOT/01_rawData"
TRIM="$ROOT/02_trimmed"
RAW_QC="$ROOT/03_qc_reports/raw"
TRIM_QC="$ROOT/03_qc_reports/trimmed"
TOOLS="$ROOT/tools"
SUMMARY="$ROOT/pipeline_summary.md"

mkdir -p "$RAW" "$TRIM" "$RAW_QC" "$TRIM_QC" "$TOOLS"

# Remove only pipeline-generated files, preserving unrelated workspace content.
find "$TRIM" "$RAW_QC" "$TRIM_QC" -mindepth 1 -maxdepth 1 -type f -delete
find "$RAW" -mindepth 1 -maxdepth 1 -type f -name '*.fastq.gz' -delete

for candidate in \
  /home/willy/sratoolkit.3.2.1-ubuntu64/bin \
  /home/willy/Chip_Seq_Neurogen/FastQC \
  "$TOOLS/sratoolkit.3.2.1-ubuntu64/bin" \
  "$TOOLS/FastQC"; do
  if [[ -d "$candidate" ]]; then
    export PATH="$candidate:$PATH"
  fi
done

install_missing_tools() {
  if ! command -v fastq-dump >/dev/null 2>&1 && [[ ! -x "$TOOLS/sratoolkit.3.2.1-ubuntu64/bin/fastq-dump" ]]; then
    echo "Installing SRA Toolkit locally..."
    curl -fL --retry 3 \
      "https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.2.1/sratoolkit.3.2.1-ubuntu64.tar.gz" \
      -o "$TOOLS/sratoolkit.tar.gz"
    tar -xzf "$TOOLS/sratoolkit.tar.gz" -C "$TOOLS"
  fi

  if [[ -x "$TOOLS/sratoolkit.3.2.1-ubuntu64/bin/fastq-dump" ]]; then
    export PATH="$TOOLS/sratoolkit.3.2.1-ubuntu64/bin:$PATH"
  fi

  if ! command -v fastqc >/dev/null 2>&1 && [[ ! -x "$TOOLS/FastQC/fastqc" ]]; then
    echo "Installing FastQC locally..."
    curl -fL --retry 3 \
      "https://www.bioinformatics.babraham.ac.uk/projects/fastqc/fastqc_v0.12.1.zip" \
      -o "$TOOLS/fastqc.zip"
    unzip -q -o "$TOOLS/fastqc.zip" -d "$TOOLS"
    chmod -R 770 "$TOOLS/FastQC"
  fi

  if [[ -x "$TOOLS/FastQC/fastqc" ]]; then
    export PATH="$TOOLS/FastQC:$PATH"
  fi

  if ! command -v java >/dev/null 2>&1; then
    echo "Java is missing; attempting apt installation..."
    sudo -A apt-get update
    sudo -A apt-get install -y default-jre
  fi

  if ! command -v cutadapt >/dev/null 2>&1; then
    echo "Installing cutadapt in user space..."
    python3 -m pip install --user --break-system-packages cutadapt
  fi

  for tool in fastq-dump fastqc java cutadapt; do
    command -v "$tool" >/dev/null 2>&1 || {
      echo "ERROR: required tool '$tool' is unavailable after setup." >&2
      exit 1
    }
  done
}

install_missing_tools

download_sample() {
  local accession="$1"
  if compgen -G "$RAW/${accession}_*.fastq.gz" >/dev/null; then
    echo "Using existing downloaded $accession FASTQ files."
    return 0
  fi
  echo "Downloading $accession..."
  if timeout 300 fastq-dump --split-files -v --gzip --outdir "$RAW" "$accession"; then
    return 0
  fi
  echo "Download timed out or failed for $accession; retrying with -X 1000000."
  timeout 300 fastq-dump -X 1000000 --split-files -v --gzip --outdir "$RAW" "$accession"
}

download_sample SRR1662315
download_sample SRR1662317

: > "$SUMMARY"
cat >> "$SUMMARY" <<'EOF'
# Neurog2 ChIP-seq QC Pipeline Summary

Target: *Mus musculus* E14.5 cortex, Neurog2

## Source metadata
- Input control: `SRR1662315` (`GSM1553878`)
- ChIP peaks: `SRR1662317` (`GSM1553880`)

## Raw-read layout and counts

EOF

RAW_FILES=("$RAW"/*.fastq.gz)
if [[ ! -e "${RAW_FILES[0]}" ]]; then
  echo "ERROR: no FASTQ files downloaded into $RAW" >&2
  exit 1
fi

DETECTED_LAYOUT="single-end"
for file in "${RAW_FILES[@]}"; do
  [[ -f "$file" ]] || continue
  count=$(zcat "$file" | grep -c "^@" || true)
  length_stats=$(zcat "$file" | awk 'NR%4==2 { if (length($0)<min || min==0) min=length($0); if (length($0)>max) max=length($0); n++; if(n==1000) exit } END { print min "-" max }' || true)
  echo "### $(basename "$file")"
  zcat "$file" | sed -n '1,12p'
  echo "Read count: $count"
  echo "Observed length range (first 1000 reads): $length_stats"
  echo
done

if compgen -G "$RAW/*_2.fastq.gz" >/dev/null; then
  DETECTED_LAYOUT="paired-end"
fi

cat >> "$SUMMARY" <<EOF
| File | Layout | Read count | Observed length range |
|---|---|---:|---:|
EOF

for file in "${RAW_FILES[@]}"; do
  [[ -f "$file" ]] || continue
  count=$(zcat "$file" | grep -c "^@" || true)
  length_stats=$(zcat "$file" | awk 'NR%4==2 { if (length($0)<min || min==0) min=length($0); if (length($0)>max) max=length($0); n++; if(n==1000) exit } END { print min "-" max }' || true)
  printf '| `%s` | %s | %s | %s |\n' "$(basename "$file")" "$DETECTED_LAYOUT" "$count" "$length_stats" >> "$SUMMARY"
done

cat >> "$SUMMARY" <<EOF

**Detected layout:** $DETECTED_LAYOUT

## Raw FastQC findings

EOF

echo "Running raw FastQC..."
fastqc -t 2 -o "$RAW_QC" "${RAW_FILES[@]}"

mkdir -p "$ROOT/.fastqc_parse/raw"
for zip in "$RAW_QC"/*.zip; do
  [[ -f "$zip" ]] || continue
  base=$(basename "$zip" .zip)
  dir="$ROOT/.fastqc_parse/raw/$base"
  rm -rf "$dir"
  mkdir -p "$dir"
  unzip -q "$zip" -d "$dir"
  data=$(find "$dir" -name fastqc_data.txt -print -quit)
  cat >> "$SUMMARY" <<EOF
### $base

EOF

  awk '
    /^>>Per base sequence quality/ {section="pbq"; next}
    /^>>Overrepresented sequences/ {section="over"; next}
    /^>>Adapter Content/ {section="adapter"; next}
    /^>>END_MODULE/ {section=""; next}
    section=="pbq" && $1 !~ /^#/ && NF>=2 {
      mean=$2+0
      if (mean<30) {
        print "Per-base mean below 30 at position " $1 ": " mean
      }
    }
    section=="over" && $1 !~ /^#/ && NF>=3 {
      print "Overrepresented sequence: " $1 " (count=" $2 ", percentage=" $3 ")"
    }
    section=="adapter" && $1 !~ /^#/ && NF>=2 {
      max=0
      for(i=2;i<=NF;i++) if(($i+0)>max) max=$i+0
      if(max>0) print "Adapter-content position " $1 ": maximum=" max "%"
    }
  ' "$data" >> "$SUMMARY"
done

cat >> "$SUMMARY" <<'EOF'

## Trimming

EOF

TRUSEQ="GATCGGAAGAGCACACGTCTGAACTCCAGTCACGATCAGATCTCGTATGC"
ADAPTER=""

# Use TruSeq only when the FastQC Adapter Content module identifies Illumina universal content.
ADAPTER_DATA=$(find "$ROOT/.fastqc_parse/raw" -name fastqc_data.txt -path '*SRR1662315*' -print -quit)
UNIVERSAL_ADAPTER_MAX=$(awk '
  /^>>Adapter Content/ {section=1; next}
  /^>>END_MODULE/ {section=0}
  section && $1=="#Position" {for(i=2;i<=NF;i++) if($i=="Illumina Universal Adapter") col=i}
  section && $1 !~ /^#/ && col {if(($col+0)>1) found=$col+0}
  END {print found+0}
' "$ADAPTER_DATA")
if awk -v value="$UNIVERSAL_ADAPTER_MAX" 'BEGIN {exit !(value > 1)}'; then
  ADAPTER="$TRUSEQ"
fi

if [[ -n "$ADAPTER" ]]; then
  echo "Adapter selected for trimming: $ADAPTER"
else
  echo "No Illumina adapter content passed FastQC thresholds; trimming by quality and length only."
  echo "Adapter selection: no standard Illumina adapter detected; quality/length trimming only." >> "$SUMMARY"
fi

if [[ "$DETECTED_LAYOUT" == "paired-end" ]]; then
  pairs=()
  for r1 in "$RAW"/*_1.fastq.gz; do
    [[ -f "$r1" ]] || continue
    r2="${r1/_1.fastq.gz/_2.fastq.gz}"
    [[ -f "$r2" ]] || {
      echo "ERROR: missing mate for $r1" >&2
      exit 1
    }
    out1="$TRIM/$(basename "${r1/.fastq.gz/_trim.fastq.gz}")"
    out2="$TRIM/$(basename "${r2/.fastq.gz/_trim.fastq.gz}")"
    echo "Trimming $(basename "$r1") and $(basename "$r2")..."
    if [[ -n "$ADAPTER" ]]; then
      cutadapt -q 30 -m 20 -a "$ADAPTER" -A "$ADAPTER" \
        -o "$out1" -p "$out2" "$r1" "$r2" |
        tee "$ROOT/.cutadapt_$(basename "$r1").log"
    else
      cutadapt -q 30 -m 20 \
        -o "$out1" -p "$out2" "$r1" "$r2" |
        tee "$ROOT/.cutadapt_$(basename "$r1").log"
    fi
    cat "$ROOT/.cutadapt_$(basename "$r1").log" >> "$SUMMARY"
  done
else
  for file in "${RAW_FILES[@]}"; do
    [[ -f "$file" ]] || continue
    out="$TRIM/$(basename "${file/.fastq.gz/_trim.fastq.gz}")"
    echo "Trimming $(basename "$file")..."
    if [[ -n "$ADAPTER" ]]; then
      cutadapt -q 30 -m 20 -a "$ADAPTER" \
        -o "$out" "$file" |
        tee "$ROOT/.cutadapt_$(basename "$file").log"
    else
      cutadapt -q 30 -m 20 \
        -o "$out" "$file" |
        tee "$ROOT/.cutadapt_$(basename "$file").log"
    fi
    cat "$ROOT/.cutadapt_$(basename "$file").log" >> "$SUMMARY"
  done
fi

TRIM_FILES=("$TRIM"/*.fastq.gz)
if [[ ! -e "${TRIM_FILES[0]}" ]]; then
  echo "ERROR: no trimmed FASTQ files produced" >&2
  exit 1
fi

echo "Running post-trimming FastQC..."
fastqc -t 2 -o "$TRIM_QC" "${TRIM_FILES[@]}"

cat >> "$SUMMARY" <<'EOF'

## Pre/post-trimming FastQC comparison

| File | Stage | Total sequences | Sequence length range | Adapter/quality summary |
|---|---|---:|---|---|
EOF

summarize_fastqc() {
  local report_zip="$1"
  local stage="$2"
  [[ -f "$report_zip" ]] || return 0
  local base dir data total length adapter_status
  base=$(basename "$report_zip" .zip)
  dir="$ROOT/.fastqc_parse/${stage}_${base}"
  rm -rf "$dir"
  mkdir -p "$dir"
  unzip -q "$report_zip" -d "$dir"
  data=$(find "$dir" -name fastqc_data.txt -print -quit)
  total=$(awk -F '\t' '$1=="Total Sequences"{print $2}' "$data")
  length=$(awk -F '\t' '$1=="Sequence length"{print $2}' "$data")
  adapter_status=$(awk '
    /^>>Adapter Content/ {section=1; next}
    /^>>END_MODULE/ {section=0}
    section && $1 !~ /^#/ && NF>=2 {
      for(i=2;i<=NF;i++) if(($i+0)>0) found=1
    }
    END { print found ? "content detected" : "none detected" }
  ' "$data")
  printf '| `%s` | %s | %s | `%s` | %s |\n' "$base" "$stage" "$total" "$length" "$adapter_status" >> "$SUMMARY"
}

for zip in "$RAW_QC"/*.zip; do summarize_fastqc "$zip" "raw"; done
for zip in "$TRIM_QC"/*.zip; do summarize_fastqc "$zip" "trimmed"; done

cat >> "$SUMMARY" <<'EOF'

## Final status

Pipeline completed; review the HTML/ZIP reports and the table above for per-base and adapter trends.
EOF

echo "Pipeline complete. Summary: $SUMMARY"
