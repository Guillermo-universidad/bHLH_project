# =============================================================================
# BLAST_analysis.R - Evolution of human NEUROG2 (bHLH project)
#
#   1. BLAST databases (UniProt proteomes)
#   2. Paralogs : NEUROG2 vs human proteome          -> E-value figures
#   3. Orthologs: NEUROG2 vs 25 proteomes + reciprocal BLAST
#   4. Alignments (Clustal Omega)                    -> identity heatmaps, bHLH figures
#   5. Taxonomic conservation                        -> identity vs divergence time
#
# The two FASTA files written in steps 2 and 3 were aligned with Clustal Omega
# (web); steps 4 and 5 read those alignments from data/.
# The ML trees were built in MEGA 11 and are not part of this script.
#
# Input  : data/ (query, alignments, species table) and
#          blast_workflow/species_proteomes.tsv (list of species and proteomes)
# Output : blast_workflow/results/ (tables and FASTA files) and figures/ (PNG)
#
# Requirements: R (ggplot2) and NCBI BLAST+
# =============================================================================
library(ggplot2)

# ---- Settings (change these paths to run the script on another computer) ----
setwd("C:/Users/Usuario/Desktop/UNI/Pompeu/1st term/Introduction to bioinfo/TREBALL BHLH")
BLAST_BIN <- "C:/Users/Usuario/ncbi-blast/ncbi-blast-2.17.0+/bin"   # folder with the BLAST+ programs
QUERY     <- "data/protein.faa"                      # human NEUROG2 (NP_076924.1)
BHLH      <- c(111, 173)                             # bHLH domain: first and last residue in human NEUROG2
PROT      <- "blast_workflow/proteomes"              # downloaded proteomes (.fasta.gz)
DB        <- "blast_workflow/db"                     # BLAST databases (relative path: BLAST does not accept spaces)
RES       <- "blast_workflow/results"                # tables and FASTA files produced here
# Create the folders if they do not exist yet
for (d in c(PROT, DB, RES, "figures")) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# Save a table as tab-separated text (can be opened in Excel)
save_tsv <- function(x, file) write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE)

# Common style of all the figures
my_theme <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "top", legend.justification = "left",
        plot.title = element_text(face = "bold"),
        plot.caption = element_text(hjust = 0, colour = "grey40", size = 7.5))


# =============================================================================
# 1. BLAST databases (only downloaded / built the first time)
#    BLAST cannot search a FASTA file directly: makeblastdb first converts it
#    into an indexed database. We build two:
#      species25       : the proteomes of the 25 species together (orthologs)
#      human_swissprot : reviewed human proteome (paralogs and reciprocal BLAST)
# =============================================================================
# One row per species: label, scientific name, clade, taxid and UniProt query
sp <- read.delim("blast_workflow/species_proteomes.tsv")

# Download all the proteins that match a UniProt query, as a compressed FASTA.
# Skipped if the file is already there.
download_proteome <- function(query, file) {
  if (!file.exists(file))
    download.file(paste0("https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=",
                         URLencode(query, reserved = TRUE)), file, mode = "wb")   # "wb": binary file (.gz)
}

# Join one or more FASTA files and build a protein BLAST database with them.
# If the project path has spaces, makeblastdb ends with a harmless "No alias or index
# file found" message: the database is built correctly.
make_db <- function(files, db) {
  if (file.exists(paste0(db, ".pdb"))) return(invisible())   # already built: nothing to do
  fasta <- paste0(db, ".fasta")                              # temporary file with all the sequences
  con <- file(fasta, "w")
  for (f in files) writeLines(readLines(f), con)             # readLines also reads .gz files
  close(con)
  # -dbtype prot: protein database; -parse_seqids: lets us extract sequences by accession later
  system2(file.path(BLAST_BIN, "makeblastdb"),
          c("-in", fasta, "-dbtype prot -parse_seqids -out", db))
  invisible(file.remove(fasta))                              # not needed once the database exists
}

options(timeout = 3600)                              # allow up to 1 h per download (default: 60 s)
sp_files   <- file.path(PROT, paste0(sp$label, ".fasta.gz"))
human_file <- file.path(PROT, "HUMAN_swissprot.fasta.gz")
for (i in seq_along(sp_files)) download_proteome(sp$uniprot_query[i], sp_files[i])
download_proteome("proteome:UP000005640 AND reviewed:true", human_file)   # reviewed = Swiss-Prot

SPECIES_DB <- file.path(DB, "species25")
HUMAN_DB   <- file.path(DB, "human_swissprot")
make_db(sp_files, SPECIES_DB)
make_db(human_file, HUMAN_DB)

# ---- Functions to use the databases (steps 2 and 3) ----

# Run blastp and return the hits as a table:
# one row per query-protein pair (best HSP), sorted by bit score.
#   query    : FASTA file with one or more proteins
#   db       : BLAST database
#   evalue   : maximum E-value of the hits
#   max_hits : maximum number of proteins reported per query
# Scoring parameters are the default ones (BLOSUM62, gap costs 11/1).
blastp <- function(query, db, evalue, max_hits) {
  # Columns requested: accessions of query and hit, % identity, alignment length, start and
  # end in the query, % of the query covered, E-value, bit score and title of the hit
  cols <- c("qacc", "sacc", "pident", "length", "qstart", "qend", "qcovs", "evalue", "bitscore", "stitle")
  # -outfmt 6 = plain table; stdout = TRUE brings the result directly into R
  out <- system2(file.path(BLAST_BIN, "blastp"),
                 c("-query", shQuote(query), "-db", db, "-evalue", evalue,
                   "-max_target_seqs", max_hits, "-num_threads 4",
                   "-outfmt", shQuote(paste(c("6", cols), collapse = " "))), stdout = TRUE)
  h <- read.delim(text = out, header = FALSE, col.names = cols, quote = "")
  h <- h[order(-h$bitscore), ]                       # best hits first
  # A protein can align in several fragments (HSPs): keep only the best one
  h <- h[!duplicated(h[c("qacc", "sacc")]), ]
  # Extract the information contained in the UniProt title:
  # "<description> OS=<species> OX=<taxid> GN=<gene> ..."
  h$desc  <- sub(" OS=.*", "", h$stitle)
  h$taxid <- as.integer(sub(".* OX=(\\d+).*", "\\1", h$stitle))
  # Some proteins have no gene name: use the accession instead
  h$gene  <- ifelse(grepl(" GN=", h$stitle), sub(".* GN=(\\S+).*", "\\1", h$stitle), h$sacc)
  h$stitle <- NULL
  h
}

# Get the sequences of some accessions from a database, in the same order
get_seqs <- function(acc, db) {
  # Each line of the output is "<accession> <sequence>"
  x <- system2(file.path(BLAST_BIN, "blastdbcmd"),
               c("-db", db, "-entry", paste(acc, collapse = ","), "-outfmt", shQuote("%a %s")), stdout = TRUE)
  sub(".* ", "", x)[match(acc, sub(" .*", "", x))]
}

# Write a FASTA file: ">name" and, in the next line, its sequence
write_fasta <- function(names, seqs, file) writeLines(paste0(">", names, "\n", seqs), file)


# =============================================================================
# 2. Paralogs: NEUROG2 vs human Swiss-Prot
#    Paralogs = genes of the same genome that come from a duplication.
#    We use a very permissive E-value (1000) to see what lies beyond the
#    cut-off, and then keep as paralogs only the hits with E < 0.05.
# =============================================================================
human    <- blastp(QUERY, HUMAN_DB, evalue = 1000, max_hits = 100)
paralogs <- human[human$evalue < 0.05, ]              # NEUROG2 + 49 paralogs
save_tsv(human, file.path(RES, "paralogs_top100_hits.tsv"))
# Sequences of the 50 proteins: this is the input for Clustal Omega
write_fasta(paralogs$gene, get_seqs(paralogs$sacc, HUMAN_DB), file.path(RES, "paralogs_50.fasta"))

# Lollipop plot: one line per protein, longer = more significant (-log10 of the E-value)
plot_evalues <- function(d, file, title, height, label_size) {
  d <- d[d$gene != "NEUROG2", ]                       # drop the query itself (E = 0)
  d$logE <- -log10(d$evalue)
  d$y    <- rev(seq_len(nrow(d)))                     # best hit at the top

  # Colour groups: 1 = neurogenins, 2 = NeuroD, 3 = other significant hits, 4 = not significant
  cols <- c("Neurogenins" = "#E8730C", "NeuroD" = "#1F3B73", "Other bHLH" = "#9AA0A6",
            "Not significant (E ≥ 0.05)" = "#D5D8DC")
  group <- ifelse(grepl("^NEUROG", d$gene), 1, ifelse(grepl("^NEUROD", d$gene), 2,
                                                      ifelse(d$evalue < 0.05, 3, 4)))
  d$group <- droplevels(factor(names(cols)[group], levels = names(cols)))   # remove empty groups from the legend

  p <- ggplot(d, aes(logE, y, colour = group)) +
    # dashed lines: E-value thresholds
    geom_vline(xintercept = -log10(c(0.05, 1e-3)), linetype = "dashed", colour = "grey75", linewidth = 0.35) +
    # line + point of each protein
    geom_segment(aes(x = 0, xend = logE, yend = y), linewidth = 0.6) +
    geom_point(size = 1.9) +
    # E-value written only next to the 7 best hits
    geom_text(data = head(d, 7), aes(label = sprintf("%.0e", evalue)), hjust = 0,
              nudge_x = 0.035 * max(d$logE), size = 2.5, colour = "grey25") +
    scale_colour_manual(values = cols, name = NULL) +
    # gene names on the y axis
    scale_y_continuous(breaks = d$y, labels = d$gene, expand = expansion(add = 0.8)) +
    # extra space on the left only if there are negative values (E > 1)
    scale_x_continuous(breaks = seq(0, 40, 5), expand = expansion(mult = c(0.03 * any(d$logE < 0), 0.12))) +
    labs(title = title, subtitle = "blastp, human NEUROG2 vs human Swiss-Prot",
         x = expression(-log[10]~"(E-value)"), y = NULL,
         caption = paste("Dashed lines: E = 0.05 (left) and E = 0.001 (right). Values left of 0 have E > 1.",
                         "The query itself (NEUROG2, E = 0) is not shown.", sep = "\n")) +
    my_theme + theme(axis.text.y = element_text(size = label_size), panel.grid.major.y = element_blank())
  ggsave(file, p, width = 7, height = height, dpi = 300, bg = "white")
}
# Figure with the 49 significant paralogs
plot_evalues(paralogs, "figures/evalue_distribution_paralogs.png",
             "E-value of the 49 paralogs of NEUROG2", height = 9.5, label_size = 8.5)
# Figure with all the hits, to justify the cut-off
plot_evalues(human, "figures/evalue_distribution_paralogs_100.png",
             "E-value of the top 99 hits of NEUROG2", height = 15, label_size = 6.5)


# =============================================================================
# 3. Orthologs: best hit of each species + reciprocal BLAST vs human
#    Orthologs = the same gene in different species.
#    The best hit of a species is not always an ortholog of NEUROG2: many hits
#    only share the bHLH domain. To check it, every best hit is searched back
#    against the human proteome (reciprocal BLAST): if its best human match is
#    NEUROG2, both are reciprocal best hits (RBH).
# =============================================================================
# Search in the 25 species. max_hits is very high so that no species is left out
hits <- blastp(QUERY, SPECIES_DB, evalue = 1e-3, max_hits = 10000)
# Add the species of each hit, identified by its taxid
hits <- cbind(sp[match(hits$taxid, sp$taxid), c("label", "species", "clade")], hits)
save_tsv(hits, file.path(RES, "orthologs_all_hits.tsv"))

# Best hit of each species. match() returns the first row of each species, which
# is the one with the highest bit score because the hits are already sorted
best     <- hits[match(sp$label, hits$label), ]
best$seq <- get_seqs(best$sacc, SPECIES_DB)

# ---- Reciprocal BLAST: best hits of the 25 species vs human ----
tmp <- tempfile(fileext = ".fasta")                   # temporary FASTA with the 25 queries
write_fasta(best$sacc, best$seq, tmp)
# split(): list with one table of human matches per query, in the same order as "best"
recip <- split(blastp(tmp, HUMAN_DB, evalue = 1e-3, max_hits = 5), ~ qacc)[best$sacc]
# Best and second best human match with their bit scores: a large difference
# between them means that the assignment is reliable
best$human_1 <- sapply(recip, function(r) r$gene[1])
best$bits_1  <- sapply(recip, function(r) r$bitscore[1])
best$human_2 <- sapply(recip, function(r) r$gene[2])
best$bits_2  <- sapply(recip, function(r) r$bitscore[2])
# Classification according to the best human match:
# NEUROG2 ortholog / another neurogenin / another bHLH protein
best$classification <- ifelse(best$human_1 == "NEUROG2", "NEUROG2 ortholog (RBH)",
                              paste0(ifelse(grepl("^NEUROG", best$human_1), "neurogenin", "other bHLH"),
                                     ", closest to ", best$human_1))
save_tsv(best[c("species", "clade", "sacc", "desc", "pident", "qcovs", "evalue", "bitscore",
                "human_1", "bits_1", "human_2", "bits_2", "classification")],
         file.path(RES, "orthologs_reciprocal_blast.tsv"))

# ---- FASTA of the 30 species: 5 already annotated sequences + 25 top hits ----
# This is the input for Clustal Omega.
# Name = human gene of the reciprocal hit; in invertebrates only the family
# (NGN, NEUROD, TWIST), since they cannot be assigned to one human paralog.

# Read the initial FASTA: 30 species, but 25 of them only have the name (no sequence)
lines <- readLines("data/ortolegs_neurog2.fasta")
is_h  <- startsWith(lines, ">")                       # TRUE = header line
# cumsum(is_h) numbers the entries, so the lines of each sequence can be joined
seqs  <- tapply(ifelse(is_h, "", lines), cumsum(is_h), paste, collapse = "")
ids   <- sub("^>", "", lines[is_h])

vertebrate <- best$clade %in% c("Reptilia", "Amphibia", "Sarcopterygii", "Actinopterygii",
                                "Chondrichthyes", "Cyclostomata")
# Family name: NEUROG1/2/3 -> NGN, NEUROD1 -> NEUROD, TWIST2 -> TWIST
family <- sub("^NEUROG\\d$", "NGN", sub("^(NEUROD|TWIST)\\d$", "\\1", best$human_1))
# Fill the empty entries with the sequence and the new name, e.g. "NEUROG2_X.tropicalis"
i <- match(best$label, ids)
seqs[i] <- best$seq
ids[i]  <- paste0(ifelse(vertebrate, best$human_1, family), "_", best$label)
write_fasta(ids, seqs, file.path(RES, "orthologs_30.fasta"))


# =============================================================================
# 4. Alignments: % identity heatmap + bHLH domain
#    Clustal Omega gives two files for each set of sequences:
#      .aln-clustal_num : the multiple sequence alignment
#      .pim             : the percent identity matrix (all against all)
# =============================================================================

# ---- Functions to read the Clustal files ----

# Clustal alignment -> character matrix (rows = sequences, columns = alignment positions)
read_clustal <- function(file) {
  # Lines with sequence look like "name   SEQUENCE--   60". The other lines
  # (blank ones and the "*:." conservation marks) do not match and are ignored
  pattern <- "^(\\S+)\\s+([A-Za-z*-]+)(\\s+\\d+)?\\s*$"
  l  <- grep(pattern, readLines(file)[-1], value = TRUE)   # [-1]: skip the "CLUSTAL O..." header
  id <- sub(pattern, "\\1", l)
  # The alignment is cut in blocks of 60 columns: join all the pieces of each sequence
  s  <- tapply(sub(pattern, "\\2", l), factor(id, unique(id)), paste, collapse = "")
  do.call(rbind, strsplit(toupper(s), ""))                 # one letter per cell
}

# Clustal percent identity matrix -> numeric matrix with the names in rows and columns
read_pim <- function(file) {
  d <- read.table(file, comment.char = "#", row.names = 2)[, -1]   # 2nd column = names; 1st = row number
  names(d) <- rownames(d)
  as.matrix(d)
}

# Residue number of the reference in each alignment column (NA = gap).
# Needed because gaps shift the positions: residue 111 is not in column 111
ref_position <- function(ref) ifelse(ref == "-", NA, cumsum(ref != "-"))

# Labels for the figures: "NEUROG2_H.sapiens" -> "NEUROG2 H.sapiens"
clean <- function(x) gsub("_", " ", x)

# ---- Figure A: heatmap of the percent identity matrix ----
#   m   : identity matrix;  ord : order of the sequences
plot_heatmap <- function(m, ord, title, file) {
  # ggplot needs one row per cell: row name, column name and % identity
  df <- data.frame(row = factor(rownames(m)[row(m)], rev(ord)),
                   col = factor(colnames(m)[col(m)], ord), id = as.vector(m))
  df$id[row(m) == col(m)] <- NA                       # hide the diagonal (100%)
  p <- ggplot(df, aes(col, row, fill = id)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    # number inside each cell: white on dark cells (> 50%), black on light ones
    geom_text(aes(label = round(id), colour = id > 50), size = 2.8, na.rm = TRUE) +
    scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
    # colour scale from 15 to 90%; squish: values outside take the colour of the limit
    scale_fill_gradient(low = "#f7fbff", high = "#08306b", na.value = "grey85",
                        limits = c(15, 90), oob = scales::squish, name = "% identity") +
    scale_x_discrete(labels = clean) + scale_y_discrete(labels = clean) +
    coord_fixed() +                                   # square cells
    labs(title = paste("% identity -", title), x = NULL, y = NULL,
         caption = "Global identity from the Clustal Omega alignment. Ordered by UPGMA clustering.") +
    my_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                     panel.grid = element_blank(), legend.position = "right",
                     legend.ticks = element_blank())   # avoids a colour bar error in ggplot2 4.0.4
  # The size of the figure grows with the number of sequences
  ggsave(file, p, width = 2.5 + nrow(m) * 0.38, height = 2.2 + nrow(m) * 0.34, dpi = 300, bg = "white")
}

# ClustalX-like colours, by residue type:
# hydrophobic (blue), positive (red), negative (magenta), polar (green), G, P, H/Y and C
aa_type <- c(AILMFWV = "#80a0f0", KR = "#f01505", ED = "#c048c0", NQST = "#15c015",
             G = "#f09048", P = "#c0c000", HY = "#15a4a4", C = "#f08080")
# Expand the groups to one colour per amino acid: A = blue, I = blue, L = blue...
aa_cols <- setNames(rep(aa_type, nchar(names(aa_type))), unlist(strsplit(names(aa_type), "")))

# ---- Figure B: alignment of the bHLH domain ----
#   aln    : alignment matrix;  ord : order of the sequences
#   ref    : name of human NEUROG2 in this alignment (gives the numbering)
#   margin : extra columns shown on each side of the domain
plot_bhlh <- function(aln, ord, ref, title, file, margin = 5) {
  # Find the domain (residues 111-173 of NEUROG2) in the alignment and cut it out
  pos  <- ref_position(aln[ref, ])
  lim  <- match(BHLH, pos)                            # alignment columns of the domain limits
  cols <- max(1, lim[1] - margin):min(ncol(aln), lim[2] + margin)
  aln  <- aln[rev(ord), cols]                         # rev: ggplot draws the first row at the bottom
  pos  <- pos[cols]
  box  <- match(BHLH, pos)                            # domain limits inside the cut region
  n    <- nrow(aln)
  ticks <- which(pos %% 10 == 0)                      # label every 10 residues of NEUROG2

  # Conservation = frequency of the most common residue (gaps count against)
  aas  <- sort(names(aa_cols))
  freq <- sapply(aas, function(a) colMeans(aln == a))        # rows = columns of the alignment, columns = amino acids
  cons <- data.frame(x = seq_along(cols), freq = apply(freq, 1, max))
  # Consensus = most common residue, only if at least 50% of the sequences have it
  cons$aa <- ifelse(cons$freq >= 0.5, aas[max.col(freq, "first")], "")

  # One row per letter of the alignment. y + 2 leaves space below for the conservation bars
  df <- data.frame(x = as.vector(col(aln)), y = as.vector(row(aln)) + 2, aa = as.vector(aln))
  p <- ggplot(df, aes(x, y)) +
    # coloured cells with their letter (gaps in light grey, without letter)
    geom_tile(aes(fill = aa), colour = "white", linewidth = 0.15) +
    geom_text(data = df[df$aa != "-", ], aes(label = aa), size = 2.3, family = "mono") +
    # black box around the bHLH domain
    annotate("rect", xmin = box[1] - 0.5, xmax = box[2] + 0.5, ymin = 2.5, ymax = n + 2.5,
             fill = NA, colour = "black", linewidth = 0.9) +
    # below the alignment: conservation bars and consensus sequence
    geom_col(data = cons, aes(x, freq * 1.6), fill = "grey40", width = 0.85) +
    geom_text(data = cons, aes(x, 2.05, label = aa), size = 2.3, family = "mono", fontface = "bold") +
    scale_fill_manual(values = aa_cols, na.value = "grey96", guide = "none") +
    # x axis: residue number in NEUROG2; y axis: names of the sequences
    scale_x_continuous(breaks = ticks, labels = pos[ticks], expand = c(0.005, 0), position = "top") +
    scale_y_continuous(breaks = c(0.8, 2.05, seq_len(n) + 2),
                       labels = c("Conservation", "Consensus", clean(rownames(aln))), expand = c(0.01, 0)) +
    labs(title = paste("bHLH domain -", title), x = paste("Position in", clean(ref)), y = NULL,
         caption = paste0("Box: bHLH domain (residues ", BHLH[1], "-", BHLH[2], " of ", clean(ref),
                          "). ClustalX colours. Consensus: residue present in >= 50% of the sequences.")) +
    my_theme + theme(panel.grid = element_blank())
  ggsave(file, p, width = 3 + length(cols) * 0.16, height = 1.8 + (n + 2) * 0.22, dpi = 300, bg = "white")
}

# ---- Draw figures A and B for one set of sequences ----
# Similar sequences are placed together with UPGMA clustering
# (hclust "average"), using 100 - % identity as the distance.
alignment_figures <- function(aln_file, pim_file, ref, title, suffix) {
  m   <- read_pim(pim_file)
  ord <- rownames(m)[hclust(as.dist(100 - m), "average")$order]
  plot_heatmap(m, ord, title, paste0("figures/heatmap_", suffix, ".png"))
  plot_bhlh(read_clustal(aln_file), ord, ref, title, paste0("figures/alineament_bHLH_", suffix, ".png"))
}

ORTHOLOGS_ALN <- "data/top_hits_neurog2/top_hits_alignment.aln-clustal_num"   # also used in step 5

# Final sets (from BLAST): 50 human paralogs and 30 species
alignment_figures("data/top_hits_paralogs/top_hits_paralogs_alignmentclustal.aln-clustal_num",
                  "data/top_hits_paralogs/top_hits_paralogs_identitymatrix.pim",
                  "NEUROG2", "NEUROG2 and its 49 closest human paralogs", "paralogs_top_hits")
alignment_figures(ORTHOLOGS_ALN, "data/top_hits_neurog2/top_hits_identitymatrix.pim",
                  "NEUROG2_H.sapiens", "closest NEUROG2 homologs in 30 species", "top_hits")
# First, smaller sets (previous to the BLAST search): 14 paralogs and 20 orthologs
alignment_figures("data/alignment_paralegs.aln-clustal_num", "data/alignment_paralegs.pim",
                  "NEUROG2", "human paralogs of NEUROG2", "paralegs")
alignment_figures("data/ortolegs_alignment.aln-clustal_num", "data/ortolegs_alignment.pim",
                  "NEUROG2_H.sapiens", "orthologs and homologs of NEUROG2", "ortolegs")


# =============================================================================
# 5. Taxonomic conservation: identity to human NEUROG2 vs divergence time
#    Question: is the bHLH domain more conserved than the rest of the protein?
#    Identity = % of human NEUROG2 residues identical in the other sequence
#    (gaps count as differences)
# =============================================================================
aln  <- read_clustal(ORTHOLOGS_ALN)                   # alignment of the 30 species
ref  <- aln["NEUROG2_H.sapiens", ]                    # human NEUROG2 = reference
pos  <- ref_position(ref)

# % identity of every species to human, using only some columns of the alignment.
# (t() twice: R compares by columns, and we need to compare each row with ref)
identity_to_ref <- function(cols) 100 * rowMeans(t(t(aln[, cols]) == ref[cols]))

# Table with one row per species
info <- read.csv("data/top_hits_neurog2/Table_S1_species.csv")   # divergence times: TimeTree
cons <- data.frame(id    = rownames(aln),
                   # million years since the split from humans
                   Ma    = info$Divergence_from_human_Ma[match(rownames(aln), info$Sequence_ID)],
                   # length of the protein (without gaps)
                   len   = rowSums(aln != "-"),
                   # identity in the whole protein and only in the bHLH domain
                   whole = identity_to_ref(which(!is.na(pos))),
                   bhlh  = identity_to_ref(which(pos >= BHLH[1] & pos <= BHLH[2])))
# Large groups, defined by the divergence time:
# up to 600 Ma vertebrates, 680-685 invertebrate deuterostomes, 700 protostomes, older = non-bilaterians
cons$clade <- cut(cons$Ma, c(-Inf, 600, 685, 700, Inf),
                  c("Vertebrates", "Invertebrate deuterostomes", "Protostomes", "Non-bilaterians"))
# Order: closest species to humans first; if tied, the highest bHLH identity first
cons <- cons[order(cons$Ma, -cons$bhlh), ]
cons$x <- seq_len(nrow(cons))                         # position on the x axis of figure 5a
save_tsv(cons[c("id", "clade", "Ma", "len", "whole", "bhlh")], file.path(RES, "conservation_vs_divergence.tsv"))

# Long format for ggplot: two rows per species (bHLH and whole protein)
measures <- c("bHLH domain (111-173)" = "#1F3B73", "Whole protein" = "#E8730C")   # names and colours
long <- data.frame(cons[c("id", "x", "Ma")], value = c(cons$bhlh, cons$whole),
                   measure = rep(names(measures), each = nrow(cons)), row.names = NULL)
percent <- function(v) paste0(v, "%")                 # axis labels: 20 -> "20%"

# ---- 5a. Species ordered by divergence time ----
# Background band of each group: where it starts and ends, and its range of divergence times
bands <- do.call(rbind, lapply(split(cons, ~ clade), function(d)
  data.frame(clade = d$clade[1], xmin = min(d$x) - 0.5, xmax = max(d$x) + 0.5,
             Ma = paste(paste(unique(range(d$Ma)), collapse = "-"), "Ma"))))
# Incomplete sequences ("Fragment" in UniProt), marked with * in the figure
fragment <- grepl("T.adhaerens|P.tepidariorum", cons$id)

p <- ggplot() +
  # background bands with the name of the group and its divergence time
  geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            fill = rep(c("grey96", "white"), 2)) +
  geom_text(data = bands, aes((xmin + xmax) / 2, 108, label = clade), size = 3, fontface = "bold", colour = "grey25") +
  geom_text(data = bands, aes((xmin + xmax) / 2, 103, label = Ma), size = 2.6, colour = "grey40") +
  # one line per species joining its two values (whole protein and bHLH)
  geom_segment(data = cons, aes(x, whole, xend = x, yend = bhlh), colour = "grey70", linewidth = 0.8) +
  geom_point(data = long, aes(x, value, colour = measure), size = 2.6) +
  scale_colour_manual(values = measures, name = NULL) +
  scale_x_continuous(breaks = cons$x, labels = paste0(clean(cons$id), ifelse(fragment, " *", "")),
                     expand = expansion(add = 0.6)) +
  # up to 110 to leave space for the names of the groups
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 20), labels = percent,
                     expand = expansion(add = c(0, 1))) +
  labs(title = "Conservation of NEUROG2 across 30 species",
       subtitle = "% identity to human NEUROG2 in the Clustal Omega alignment: bHLH domain vs whole protein",
       x = NULL, y = "% identity to human NEUROG2",
       caption = paste("Identity = % of human NEUROG2 residues identical in the other sequence (gaps count as differences).",
                       "Species ordered by approximate divergence time from humans (TimeTree).",
                       "* UniProt fragment: whole-protein identity is underestimated.", sep = "\n")) +
  my_theme + theme(axis.text = element_text(colour = "black"),
                   axis.text.x = element_text(angle = 60, hjust = 1, size = 7.5),
                   panel.grid.major.x = element_blank())
ggsave("figures/conservation_vs_divergence.png", p, width = 11, height = 6.5, dpi = 300, bg = "white")

# ---- 5b. Linear regression: identity as a function of divergence time ----
# Human is excluded: it is the reference, so its identity is 100% by definition
long <- long[long$Ma > 0, ]
# Fit one regression for the bHLH and another for the whole protein, and write as text:
# slope (identity lost every 100 million years), R² and p-value of the slope
fit_label <- sapply(names(measures), function(m) {
  s <- summary(lm(value ~ Ma, data = long[long$measure == m, ]))
  sprintf("%s: %.1f%% per 100 Myr, R² = %.2f, p = %s", m, 100 * s$coefficients[2, 1],
          s$r.squared, format.pval(s$coefficients[2, 4], digits = 2))
})
print(unname(fit_label))                              # also shown in the console

p <- ggplot(long, aes(Ma, value, colour = measure, fill = measure)) +
  # regression line with its 95% confidence band
  geom_smooth(method = "lm", formula = y ~ x, alpha = 0.12, linewidth = 0.9) +
  # points moved slightly sideways so they do not overlap (seed: always the same way)
  geom_point(position = position_jitter(width = 7, height = 0, seed = 1), size = 2.3, alpha = 0.9) +
  # results of the regressions, at the bottom left
  annotate("text", x = 80, y = c(9, 3), hjust = 0, size = 2.9, label = fit_label) +
  scale_colour_manual(values = measures, name = NULL, aesthetics = c("colour", "fill")) +
  scale_x_continuous(breaks = seq(0, 1000, 100)) +
  scale_y_continuous(breaks = seq(0, 100, 20), labels = percent) +
  # visible area of the plot (does not remove any data from the regression)
  coord_cartesian(xlim = c(60, 990), ylim = c(0, 105), expand = FALSE) +
  labs(title = "Conservation of NEUROG2 vs divergence time",
       subtitle = "% identity to human NEUROG2 (29 species), with linear regression and 95% confidence band",
       x = "Approximate divergence time from humans (million years, TimeTree)", y = "% identity to human NEUROG2",
       caption = paste("Points slightly jittered horizontally where several species share the same divergence time.",
                       "Human NEUROG2 (reference, 100%) not included in the fit.", sep = "\n")) +
  my_theme + theme(axis.text = element_text(colour = "black"))
ggsave("figures/conservation_vs_divergence_regression.png", p, width = 9, height = 6, dpi = 300, bg = "white")
