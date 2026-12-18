# Control mosquito recognition (QC version 3.0, 10 Dec 2026; version 3.2, 17 Dec 2026). Inserted into QCBioscan_rerun.Rmd at step 2.6 by
# apply_tranche1.py and sourced by test_control_mosquito.R. Needs Biostrings (loaded by the QC report).
v3_control_mosquito_ref <- "ACTTTATATTTTATTTTCGGAGCTTGAGCTGGAATAGTAGGGACATCTTTAAGAATCCTAATTCGAGCTGAACTAGGACACCCTGGAGCATTTATTGGAGACGATCAAATTTATAATGTAATCGTTACTGCTCATGCTTTTATTATAATTTTCTTTATAGTTATACCTATTATAATTGGGGGGTTTGGAAACTGATTAGTTCCTTTAATATTAGGAGCACCTGATATAGCTTTTCCTCGAATAAATAATATAAGATTTTGAATACTTCCTCCTTCATTAACACTTTTAATTTCTAGTAGTATAGTAGAAAACGGGGCTGGAACAGGATGAACTGTTTATCCTCCTCTATCTTCTGGAATTGCTCATGCTGGAGCTTCAGTAGATTTAGCAATTTTTTCTCTTCATTTAGCAGGGATTTCTTCTATTTTAGGAGCAGTAAATTTTATTACAACAGTAATTAATATACGGTCTCCAGGAATTACATTAGATCGAATACCATTATTTGTTTGATCGGTAGTTATTACAGCAGTATTATTATTATTATCATTACCAGTATTAGCAGGAGCTATTACTATATTATTAACTGATCGAAATTTAAATACATCTTTCTTTGATCCAGCAGGAGGAGGTGATCCAATTTTATATCAACACTTATTC"  # most common BOLD:AAA3436 main sequence in the full rerun (657 bp)
v3_control_identity <- function(seqs) {  # % identity to the control reference over the overlap (NA if under 500 bases)
  seqs <- toupper(gsub("[^ACGTacgt]", "", as.character(seqs)))
  out <- rep(NA_real_, length(seqs))
  ok <- nchar(seqs) >= 500
  if (any(ok)) {
    aln <- Biostrings::pairwiseAlignment(Biostrings::DNAStringSet(seqs[ok]), v3_control_mosquito_ref, type = "overlap")
    ov <- Biostrings::nchar(aln)
    out[ok] <- ifelse(ov >= 500, Biostrings::pid(aln, type = "PID1"), NA_real_)
  }
  out
}
# Version 3.2 (17 Dec 2026): which sequences are the spiked control mosquito, and when the whole well is excluded.
# A sequence is the control mosquito if (first that applies):
#   "BIN"                              BIN BOLD:AAA3436
#   "name (Anopheles gambiae)"         mBRAVE species name Anopheles gambiae (s.s. or s.l.)
#   "sequence (99% or more identical)" Culicidae, 99% or more identical to the control reference (500+ bases)
#   "sequence (Anopheles, 93% or more identical)"  genus Anopheles, 93% or more identical to the control reference
# Photo review of every QC v3.1 PASS well with control mosquito reads (17 Dec 2026): 16 copies named A. gambiae or
# Anopheles sp. at 91-98% identity were not matched by v3.1 and were passed as "another family" (category 21); wild
# Anopheles (claviger, atroparvus, maculipalpis, Anopheles sp. NTBF_032_D1) are 86-90% identical and stay ordinary.
v3_control_spike_reads <- 200  # control mosquito reads (all its sequences in the well) from which the whole well is EXCLUDED
v3_control_match <- function(otu, family, genus, species, seqs) {
  otu <- as.character(otu); family <- as.character(family); genus <- as.character(genus)
  species <- as.character(species)
  out <- rep(NA_character_, length(otu))
  out[otu %in% "BOLD:AAA3436"] <- "BIN"
  by_name <- is.na(out) & grepl("^Anopheles gambiae", species)
  out[by_name] <- "name (Anopheles gambiae)"
  cand <- which(is.na(out) & (family %in% "Culicidae" | genus %in% "Anopheles"))
  if (length(cand) > 0) {
    id <- v3_control_identity(seqs[cand])
    cul <- family[cand] %in% "Culicidae" & !is.na(id) & id >= 99
    ano <- !cul & genus[cand] %in% "Anopheles" & !is.na(id) & id >= 93
    out[cand[cul]] <- "sequence (99% or more identical)"
    out[cand[ano]] <- "sequence (Anopheles, 93% or more identical)"
  }
  out
}
# A well is EXCLUDED (category 16) when its control mosquito reads (total) are 200 or more, or 5 or more with no other
# arthropod sequence of 5 or more reads (other_max = reads of its strongest other arthropod sequence, NA if none).
# Fewer than 5 control mosquito reads and nothing else: FAILED (category 14), decided in step 2.6.
v3_mosquito_excluded <- function(mosquito_reads, other_max) {
  mosquito_reads >= v3_control_spike_reads | (mosquito_reads >= 5 & (is.na(other_max) | other_max < 5))
}
