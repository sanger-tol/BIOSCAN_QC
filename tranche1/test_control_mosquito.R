# Unit test for the control mosquito recognition (control_mosquito.R, QC version 3.0, 10 Dec 2026).
#   Rscript test_control_mosquito.R        (run in the tranche1 folder, R module with Biostrings loaded)
# tests/control_mosquito_test.fasta: main sequences from the full rerun (v3_full), named <expected>|batch|pid|otu|species.
#   control: 36 main sequences 99% or more like the control (BIN BOLD:AAA3436, or EXCLUDED / chimera / OTU labels),
#            including the 3 CAMP wells with a control mosquito barcode and the 8 PASS wells mBRAVE did not label AAA3436
#   other:   25 other mosquito species (Culex, Aedes, Culiseta, other Anopheles...), all under 95%
suppressPackageStartupMessages(library(Biostrings))
source("control_mosquito.R")
seqs <- readDNAStringSet("tests/control_mosquito_test.fasta")
expected <- sub("\\|.*", "", names(seqs))
id <- v3_control_identity(as.character(seqs))
called <- ifelse(!is.na(id) & id >= 99, "control", "other")
res <- data.frame(name = names(seqs), expected, identity = round(id, 2), called)
print(res[order(-res$identity), ], row.names = FALSE)
fails <- res[res$expected != res$called, ]
cat("\ncontrol: identity", paste(range(res$identity[res$expected == "control"], na.rm = TRUE), collapse = " to "),
    "| other: identity", paste(range(res$identity[res$expected == "other"], na.rm = TRUE), collapse = " to "), "\n")
# a short sequence (under 500 bases) is never called the control
stopifnot(is.na(v3_control_identity(substr(v3_control_mosquito_ref, 1, 400))))
stopifnot(v3_control_identity(v3_control_mosquito_ref) == 100)
if (nrow(fails) > 0) { print(fails); stop(nrow(fails), " FAILED") } else cat("ALL", nrow(res) + 2, "TESTS PASSED\n")
