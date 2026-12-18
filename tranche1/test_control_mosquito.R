# Unit test for the control mosquito recognition and the well rule (control_mosquito.R; QC version 3.0, 10 Dec 2026;
# version 3.2, 17 Dec 2026).
#   Rscript test_control_mosquito.R        (run in the tranche1 folder, R module with Biostrings loaded)
# tests/control_mosquito_test.fasta: mosquito sequences from the full reruns, named <expected>|batch|pid|otu|species
# (all Culicidae; genus = first word of the species name).
#   control: 36 main sequences 99% or more like the control (BIN BOLD:AAA3436, or EXCLUDED / chimera / OTU labels),
#            including the 3 CAMP wells with a control mosquito barcode and the 8 PASS wells mBRAVE did not label AAA3436;
#            plus (version 3.2) the 17 sequences of QC v3.1 named Anopheles gambiae s.s./s.l. or Anopheles sp. at 91-98%
#            identity, which v3.1 did not match (16 sequences named A. gambiae, CAMP_064_B6 Anopheles sp.)
#   other:   25 other mosquito species (Culex, Aedes, Culiseta, wild Anopheles claviger / atroparvus / maculipalpis /
#            Anopheles sp. NTBF_032_D1 ...), all under 93%
suppressPackageStartupMessages(library(Biostrings))
source("control_mosquito.R")
seqs <- readDNAStringSet("tests/control_mosquito_test.fasta")
f <- do.call(rbind, strsplit(names(seqs), "|", fixed = TRUE))
expected <- f[, 1]
otu <- f[, 4]
species <- gsub("_", " ", f[, 5])
genus <- sub(" .*", "", species)
id <- v3_control_identity(as.character(seqs))
match <- v3_control_match(otu, rep("Culicidae", length(seqs)), genus, species, as.character(seqs))
called <- ifelse(is.na(match), "other", "control")
res <- data.frame(name = names(seqs), expected, identity = round(id, 2), matched_by = match, called)
print(res[order(-res$identity), ], row.names = FALSE)
fails <- res[res$expected != res$called, ]
cat("\ncontrol: identity", paste(range(res$identity[res$expected == "control"], na.rm = TRUE), collapse = " to "),
    "| other: identity", paste(range(res$identity[res$expected == "other"], na.rm = TRUE), collapse = " to "), "\n")
cat("matched by:", paste(names(table(match)), table(match), collapse = "; "), "\n")
# a short sequence (under 500 bases) is never matched by sequence
stopifnot(is.na(v3_control_identity(substr(v3_control_mosquito_ref, 1, 400))))
stopifnot(v3_control_identity(v3_control_mosquito_ref) == 100)
# names and BIN without a sequence
stopifnot(identical(v3_control_match(c("BOLD:AAA3436", "OTU1", "OTU2", "OTU3"), rep("Culicidae", 4),
                                     rep("Anopheles", 4), c(NA, "Anopheles gambiae s.l.", "Anopheles claviger s.l.", NA),
                                     rep("", 4)),
                    c("BIN", "name (Anopheles gambiae)", NA, NA)))
# the well rule (v3_mosquito_excluded): mosquito reads (total), strongest other arthropod sequence (NA = none)
w <- data.frame(mosq = c(250, 200, 199, 199, 5, 4, 6, 150, 250, 1),
                other = c(13, 250, 250, 4, NA, NA, 4, 200, NA, 250),
                expect = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE))
w$got <- v3_mosquito_excluded(w$mosq, w$other)
print(w, row.names = FALSE)
n_well_fail <- sum(w$got != w$expect)
if (nrow(fails) > 0 || n_well_fail > 0) {
  print(fails); stop(nrow(fails) + n_well_fail, " FAILED")
} else cat("ALL", nrow(res) + nrow(w) + 3, "TESTS PASSED\n")
