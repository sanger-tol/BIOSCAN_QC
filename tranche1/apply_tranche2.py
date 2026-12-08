"""
Tranche 2 of QC version 3.0: BIP stop-codon step (run AFTER apply_tranche1.py on QCBioscan_rerun.Rmd).

    python3 apply_tranche2.py QCBioscan_rerun.Rmd --check          # only checks that every edit matches
    python3 apply_tranche2.py QCBioscan_rerun.Rmd                  # edits the file in place
    python3 apply_tranche2.py QCBioscan_rerun.Rmd out.Rmd          # writes a patched copy

Needs categories_v3.R in the same folder. Every edit must match exactly once or NOTHING is written.
Everything added here only acts when QC_RULES=v3 and QC_STEPS includes bip; otherwise the QC runs as tranche 1
(1a, 1b, 1c, 1d give the same results as before this patch).

With bip on, the job reads the BIP-corrected copy of the batch (batch_path = <batch>/bip_corrected/) and
BIP_CORRECTIONS_DIR (= <batch>/bip/, the bip_corrections*.csv files written by apply_bip.py). Agreed decisions
(Tranche 2 decisions document, 1-2 Dec 2026):
  0. BIP corrections are used only for sequences with 5 or more reads (weaker ones get their original sequence back).
  1. Step 2.4 (main with no taxonomy replaced): the old main comes back if it is stop-free and its family can be
     inferred (closest named main sequence in the batch within 5%).
  2. A main sequence (5+ reads) that still has a stop codon in every frame is replaced by a stop-free named arthropod
     secondary with 5+ reads (not chimera, not the control mosquito, same family where the main is named):
     most reads, then length closest to 658 bp, then fewest Ns (3 Dec 2026; was length first).
  3. Otherwise the specimen is category 20 (possible NUMT, ON_HOLD).
  Far secondaries with a stop codon in every frame do not count (categories_v3.R, v3_rule_flags).
  Outputs: bip_corrections_<batch>.csv, bold_changes_<batch>.csv, bip_* columns in filtered_metadata; the FASTA
  files already hold the corrected sequences.
"""
import os
import re
import sys

args = [a for a in sys.argv[1:] if not a.startswith("--")]
check_only = "--check" in sys.argv
src = args[0]
dst = args[1] if len(args) > 1 else src
t = open(src).read()
if "version 3.0, tranche 1" not in t:
    sys.exit("Not patched with tranche 1: run apply_tranche1.py first.")
if "version 3.0, tranche 2" in t:
    sys.exit("Already patched (tranche 2): nothing to do.")
funcs = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "categories_v3.R")).read().rstrip("\n")
problems = []


def sub(name, pattern, new, count=1):
    """Replace an exact text (count matches required). `new` may use {old} for the matched text."""
    global t
    n = t.count(pattern)
    if n != count:
        problems.append(f"{name}: expected {count} match(es), found {n}")
        return
    t = t.replace(pattern, new.replace("{old}", pattern))
    print(f"  [ok]   {name}")


# ---------------------------------------------------------------------------------------------------------------
# 1. New chunk before step 2.5 (conflicting sequences): the BIP stop-codon step
bip_chunk = r'''```{r bip_stop_codon_step}
# Version 3.0, tranche 2: stop codons (only when QC_RULES=v3 and QC_STEPS includes bip; otherwise nothing changes).
# The batch was read from the BIP-corrected copy: every sequence with a stop codon in every reading frame (genetic
# code 5, both strands) went to BIP v1.1.0, and a correction was written into the .fas only if BIP tagged it autoedit
# (not STOP/indel), with 1-3 internal fixes (missing base = N, extra homopolymer base deleted), mBRAVE's ends kept,
# and the result stop-free. Here:
#   0. corrections are used only for sequences with 5 or more reads: weaker ones get their original sequence back;
#   1. step 2.4: the old main sequence (no taxonomy) comes back if it is stop-free and its family can be inferred
#      (closest named main sequence in the batch within 5%);
#   2. a main sequence (5 or more reads) that still has a stop codon in every frame is replaced by a stop-free named
#      arthropod secondary with 5 or more reads (not chimera, not the control mosquito, same family if the main is
#      named), choosing the most reads, then the length closest to 658 bp, then fewest Ns;
#   3. otherwise the specimen is category 20 (possible NUMT, ON_HOLD).
{funcs}

v3_bip_on <- v3_rules() == "v3" && "bip" %in% v3_steps()
v3_bip_replaced <- data.frame(pid = character(0), old_contig = character(0), new_contig = character(0),
                              replacement_reason = character(0), stringsAsFactors = FALSE)
v3_possible_numt_main <- character(0)
v3_bip_corr <- NULL
if (v3_bip_on) {
  v3_bip_dir <- Sys.getenv("BIP_CORRECTIONS_DIR", "")
  v3_bip_files <- if (nzchar(v3_bip_dir)) list.files(v3_bip_dir, pattern = "^bip_corrections.*\\.csv$", full.names = TRUE) else character(0)
  if (!length(v3_bip_files)) stop("QC_STEPS includes bip but there is no bip_corrections*.csv in BIP_CORRECTIONS_DIR ('", v3_bip_dir, "')")
  v3_bip_corr <- bind_rows(lapply(v3_bip_files, read.csv, colClasses = "character")) %>%
    mutate(contig_id = as.character(contig_id), rep_count = as.numeric(rep_count), n_edits = as.integer(n_edits))
  v3_bip <- v3_bip_step(qc_tsv_arthropod_primary, v3_bip_corr,
                        get0("v3_no_tax_old_main", ifnotfound = data.frame(pid = character(0), Contig_ID = character(0))))
  qc_tsv_arthropod_primary <- v3_bip$df
  v3_bip_replaced <- v3_bip$replaced
  v3_possible_numt_main <- v3_bip$possible_numt
  v3_no_tax_old_main <- v3_bip$old24
  v3_n <- v3_bip$counts
  cat(paste0("BIP step (tranche 2). Corrections read: ", v3_n["corrections"], " of ", v3_n["flagged"], " flagged sequences",
             "\nCorrected sequences in this data: ", v3_n["corrected_in_data"], "; of these with fewer than 5 reads (original kept): ",
             v3_n["corrected_low_reads_reverted"],
             "\nStep 2.4 undone (former main stop-free, family inferred): ", v3_n["step24_undone"],
             "\nMain sequences (5 or more reads) with a stop codon in every frame after BIP: ", v3_n["main_stop"],
             "\n  replaced by a stop-free named secondary: ", v3_n["main_replaced"],
             "\n  no replacement, category 20 (possible NUMT): ", v3_n["possible_numt"], "\n"))
}
```
'''.replace("{funcs}", funcs)

m = re.findall(r"^```\{r conflicting_arthropod_contig_assessment[^\n]*$", t, re.M)
if len(m) != 1:
    problems.append(f"insert BIP chunk: expected 1 conflicting_arthropod_contig_assessment chunk, found {len(m)}")
else:
    sub("insert BIP chunk before step 2.5", m[0], bip_chunk + "{old}")

# 2. other_sequences: mark a main sequence replaced in the BIP step
sub("other_sequences note for replaced main sequences",
    '''                          otu_primary == "BOLD:AAA3436" ~ "control mosquito",''',
    '''                          paste(pid, Contig_ID) %in% paste(get0("v3_bip_replaced", ifnotfound = data.frame(pid = character(0), old_contig = character(0)))$pid,
                                                           get0("v3_bip_replaced", ifnotfound = data.frame(pid = character(0), old_contig = character(0)))$old_contig) ~
                            "former main sequence, replaced in the BIP step (tranche 2)",
{old}''')

# 3. qc_version.txt: bip line
sub("qc_version: bip line",
    '''             paste("qc_steps:", if (v3_rules() == "v3" && length(v3_steps())) paste(v3_steps(), collapse = ",") else "none"),''',
    '''{old}
             paste("bip:", if (isTRUE(get0("v3_bip_on", ifnotfound = FALSE))) paste("corrections from", Sys.getenv("BIP_CORRECTIONS_DIR"), "| input", batch_path) else "off"),  # version 3.0, tranche 2''')

# 4. Outputs: BIP columns on the main sequences, bip_corrections_<batch>.csv and bold_changes_<batch>.csv
out_block = r'''# Version 3.0, tranche 2: BIP outcome of each main sequence and the list for BOLD (only when QC_STEPS includes bip)
if (isTRUE(get0("v3_bip_on", ifnotfound = FALSE))) {
  v3_bc <- v3_bip_corr %>%
    mutate(used_in_qc = case_when(status != "corrected" ~ "no",
                                  rep_count < 5 ~ "no: fewer than 5 reads, original sequence kept",
                                  TRUE ~ "yes"))
  write.csv(v3_bc, file = paste0(output_path, "bip_corrections_", batch_no, ".csv"), row.names = FALSE)
  v3_bm <- match(paste(qc_tsv_arthropod_primary$pid, as.character(qc_tsv_arthropod_primary$Contig_ID)),
                 paste(v3_bc$pid, v3_bc$contig_id))
  # step 2.4 replacements that stand (old main had no taxonomy and was not put back) also change the barcode
  # relative to mBRAVE's main sequence and to the original QC: list them too (3 Dec 2026)
  v3_old24 <- get0("v3_no_tax_old_main", ifnotfound = data.frame(pid = character(0), Contig_ID = character(0))) %>%
    filter(!(pid %in% v3_bip_replaced$pid), pid %in% qc_tsv_arthropod_primary$pid)
  v3_bip_replaced <- bind_rows(v3_bip_replaced, data.frame(
    pid = v3_old24$pid, old_contig = as.character(v3_old24$Contig_ID),
    new_contig = as.character(qc_tsv_arthropod_primary$Contig_ID[match(v3_old24$pid, qc_tsv_arthropod_primary$pid)]),
    replacement_reason = rep("step 2.4 (tranche 1): main sequence with no taxonomy replaced by the most similar named secondary (5+ reads)", nrow(v3_old24)),
    stringsAsFactors = FALSE))
  v3_rm <- match(qc_tsv_arthropod_primary$pid, v3_bip_replaced$pid)
  qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% ungroup() %>%
    mutate(bip_outcome = ifelse(is.na(v3_bm), "no stop codon", v3_bc$status[v3_bm]),
           bip_fixes = ifelse(bip_outcome == "corrected", v3_bc$n_edits[v3_bm], NA_integer_),
           bip_edits = ifelse(bip_outcome == "corrected", v3_bc$edits[v3_bm], ""),
           bip_review = ifelse(!is.na(bip_fixes) & bip_fixes >= 2, "2-3 fixes: check before BOLD", ""),
           bip_old_main_contig = ifelse(is.na(v3_rm), "", v3_bip_replaced$old_contig[v3_rm]),
           replacement_reason = ifelse(is.na(v3_rm), "", v3_bip_replaced$replacement_reason[v3_rm]))
  qc_tsv_arthropod_primaryBOLD <- qc_tsv_arthropod_primary %>% filter(category_decision == "YES")
  # PASS specimens whose barcode differs from mBRAVE's main sequence: corrected by BIP and/or another main sequence
  v3_old_seq <- all_arthropod_sequences %>% ungroup() %>% transmute(k = paste(pid, as.character(Contig_ID)), sequence)
  v3_bold <- qc_tsv_arthropod_primaryBOLD %>%
    filter(bip_outcome == "corrected" | replacement_reason != "") %>%
    mutate(change = case_when(bip_outcome == "corrected" & replacement_reason != "" ~ "main sequence replaced; new main corrected by BIP",
                              bip_outcome == "corrected" ~ "corrected by BIP",
                              TRUE ~ "main sequence replaced"),
           old_contig = ifelse(replacement_reason != "", bip_old_main_contig, as.character(Contig_ID)),
           old_sequence = ifelse(replacement_reason != "",
                                 v3_old_seq$sequence[match(paste(pid, bip_old_main_contig), v3_old_seq$k)],
                                 v3_bc$original_sequence[match(paste(pid, as.character(Contig_ID)), paste(v3_bc$pid, v3_bc$contig_id))]),
           FACE = startsWith(pid, "FACE")) %>%
    transmute(pid, category, change, old_contig, new_contig = as.character(Contig_ID), bip_fixes, bip_edits, bip_review,
              replacement_reason, FACE, old_sequence, new_sequence = sequence)
  write.csv(v3_bold, file = paste0(output_path, "bold_changes_", batch_no, ".csv"), row.names = FALSE)
  cat(paste0("BIP outcome of the main sequences (all categorised specimens):\n"))
  print(table(qc_tsv_arthropod_primary$bip_outcome, qc_tsv_arthropod_primary$category_decision))
  cat(paste0("Main sequences replaced in the BIP step: ", sum(qc_tsv_arthropod_primary$replacement_reason != ""),
             "\nPASS specimens with a changed barcode (bold_changes_", batch_no, ".csv): ", nrow(v3_bold),
             " (corrected ", sum(v3_bold$change != "main sequence replaced"), ", 2-3 fixes to review ",
             sum(v3_bold$bip_review != ""), ", FACE ", sum(v3_bold$FACE), ")\n"))
}

{old}'''
sub("outputs: BIP columns and BOLD list", "# Portal file: same columns as before (pid, category_decision, description)", out_block)

# ---------------------------------------------------------------------------------------------------------------
if problems:
    sys.exit("NOT patched, file left unchanged:\n  " + "\n  ".join(problems))
if check_only:
    print("Check passed: every edit matches. Nothing written (--check).")
    sys.exit(0)
open(dst, "w").write(t)
print(f"Patched: {dst}")
