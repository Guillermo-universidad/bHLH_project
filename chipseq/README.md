# NEUROG2 – ChIP-seq analysis

Scripts for the ChIP-seq part of the NEUROG2 bHLH project (*Introduction to Bioinformatics*), analysing NEUROG2 binding in the embryonic mouse cortex (`mm10`).

## Data

- **Reference genome:** *Mus musculus* (`mm10`).
- **Control / Input (`MOCK`):** `SRR1662315` (`GSM1553878`), single-end 40 bp.
- **ChIP (`IP`, NEUROG2):** `SRR1662317` (`GSM1553880`), single-end 40 bp.
- **External replicate peaks:** `SRX16374389.05.bed` (30,367 regions).
- **Motif database:** JASPAR 2024 CORE vertebrates non-redundant (MEME format).

Raw FASTQ files, BAM alignments, reference genomes and intermediate outputs are not included because of their size.

## Scripts

### Final pipeline (full dataset)

- `run_full_pipeline.sh`: End-to-end pipeline on the full dataset (`prefetch` + `fasterq-dump`, FastQC, Cutadapt `-q 30 -m 20`, BWA-MEM alignment to `mm10`, Samtools sort/index/flagstat, MACS2 peak calling `-g mm -f BAM --bw 200`, replicate intersection, 500 bp window extraction, MEME-ChIP motif discovery, and ChIPseeker/clusterProfiler annotation).
- `run_intersection.sh`: Intersects the MACS2 peaks (`IP_peaks.narrowPeak`) with the external replicate (`SRX16374389.05.bed`) using `bedtools intersect` to produce `RobustPeaks.bed` (1,225 unique overlapping peaks) and `IP_replicate_intersection.bed`.
- `run_chipseeker.R`: Annotates `RobustPeaks.bed` with ChIPseeker (`TxDb.Mmusculus.UCSC.mm10.knownGene`, TSS ±3 kb, `org.Mm.eg.db`), exports `RobustPeaks_annotated.csv`, genomic distribution plots, and runs GO Biological Process enrichment (`clusterProfiler::enrichGO`).
- `run_unfiltered_peaks.sh`: Runs motif discovery (MEME-ChIP) and ChIPseeker/GO annotation on the unfiltered MACS2 peak set (`IP_peaks.narrowPeak`, 1,818 peaks) for comparison.

### `initial_run/` (earlier workflow)

- `run_neurog2_qc.sh`: Earlier download/QC/trimming script (`fastq-dump` with 1M-read fallback, FastQC, Cutadapt).
- `run_neurog2_chipseq.sh`: Earlier alignment, MACS2 peak calling, replicate intersection and MEME-ChIP script.
- `chipseeker.r`: Earlier ChIPseeker + GO enrichment script.

> Note: Shell scripts contain local paths (`/home/willy/Neurogen_Def/...`); adjust them before re-running in another environment.
