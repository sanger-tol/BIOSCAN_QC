# Control mosquito recognition (QC version 3.0, 10 Dec 2026). Inserted into QCBioscan_rerun.Rmd at step 2.6 by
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
