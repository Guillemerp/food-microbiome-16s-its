#!/usr/bin/env Rscript
# ==============================================================================
# Dual 16S rRNA (Bacteria) & ITS (Yeasts/Fungi) DADA2 Amplicon Pipeline
# Consumes curated reference FASTAs exported by `taxfunc-db-curator` (v2.0)
#
# Key methodological distinction implemented here:
#   - 16S rRNA (V4): conserved amplicon length -> fixed `truncLen` trimming
#   - ITS (ITS1/ITS2): strong inter-species length variability -> NO fixed
#     `truncLen` (which would systematically discard shorter/longer fungal taxa);
#     instead enforce `minLen = 50`, `maxEE`, and primer removal (cutadapt).
# ==============================================================================

suppressPackageStartupMessages({
  library(dada2)
  library(Biostrings)
})

run_marker_dada2 <- function(
    fastq_dir,
    ref_fasta,
    out_prefix,
    marker = c("16S", "ITS"),
    trunc_len_16s = 240
) {
  marker <- match.arg(marker)
  fnFs <- sort(list.files(fastq_dir, pattern = "\\.fastq\\.gz$", full.names = TRUE))
  if (length(fnFs) == 0) stop("No .fastq.gz files found in: ", fastq_dir)

  sample_names <- sub("_(16S|ITS)\\.fastq\\.gz$", "", basename(fnFs))
  filt_dir <- file.path(fastq_dir, "filtered")
  dir.create(filt_dir, showWarnings = FALSE, recursive = TRUE)
  filtFs <- file.path(filt_dir, paste0(sample_names, "_", marker, "_filt.fastq.gz"))

  message(sprintf("[%s] Running filterAndTrim on %d samples...", marker, length(fnFs)))
  if (marker == "16S") {
    # Fixed truncLen appropriate for uniform 16S V4 amplicons
    out_qc <- filterAndTrim(
      fnFs, filtFs,
      truncLen = trunc_len_16s,
      maxN = 0, maxEE = 2, truncQ = 2,
      rm.phix = TRUE, compress = TRUE, multithread = FALSE
    )
  } else {
    # ITS: DO NOT apply fixed truncLen due to biological length polymorphism
    out_qc <- filterAndTrim(
      fnFs, filtFs,
      minLen = 50,
      maxN = 0, maxEE = 2, truncQ = 2,
      rm.phix = TRUE, compress = TRUE, multithread = FALSE
    )
  }

  # Learn marker-specific Illumina error rates and infer exact ASVs
  errF <- learnErrors(filtFs, multithread = FALSE)
  dadaFs <- dada(filtFs, err = errF, multithread = FALSE)

  seqtab <- makeSequenceTable(dadaFs)
  rownames(seqtab) <- sample_names
  seqtab_nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = FALSE)

  # Assign taxonomy directly against curated taxfunc-db-curator v2.0 FASTA
  taxa <- assignTaxonomy(seqtab_nochim, ref_fasta, multithread = FALSE, tryRC = TRUE)

  # Build per-sample read-tracking audit table
  getN <- function(x) sum(getUniques(x))
  track <- data.frame(
    sample_id = sample_names,
    marker = marker,
    input_reads = out_qc[, "reads.in"],
    filtered_reads = out_qc[, "reads.out"],
    denoised_reads = sapply(dadaFs, getN),
    nonchim_reads = rowSums(seqtab_nochim),
    pct_retained = round(100 * rowSums(seqtab_nochim) / out_qc[, "reads.in"], 1)
  )

  dir.create(dirname(out_prefix), showWarnings = FALSE, recursive = TRUE)
  write.table(t(seqtab_nochim), paste0(out_prefix, "_asv_counts.tsv"), sep = "\t", quote = FALSE, col.names = NA)
  write.table(taxa, paste0(out_prefix, "_taxonomy.tsv"), sep = "\t", quote = FALSE, col.names = NA)
  write.table(track, paste0(out_prefix, "_read_tracking.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  message(sprintf("[%s] Completed! ASVs retained: %d", marker, ncol(seqtab_nochim)))
}

if (sys.nframe() == 0) {
  run_marker_dada2(
    fastq_dir = "data/demo_fastq/16s",
    ref_fasta = "data/reference_from_curator/dada2_16s_v2.0.fasta",
    out_prefix = "data/processed/demo_dada2_16s",
    marker = "16S"
  )
  run_marker_dada2(
    fastq_dir = "data/demo_fastq/its",
    ref_fasta = "data/reference_from_curator/dada2_its_v2.0.fasta",
    out_prefix = "data/processed/demo_dada2_its",
    marker = "ITS"
  )
}
