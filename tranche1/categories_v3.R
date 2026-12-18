# ---- BIOSCAN QC version 3.0, tranche 1: categories (functions) ----
# Inserted into QCBioscan_rerun.Rmd by apply_tranche1.py, and sourced by test_categories_v3.R.
# Needs dplyr and Biostrings (both loaded by the QC script).
#
# Terms
#   main sequence      the specimen's sequence (primary row), 5 or more reads
#   real secondary     another arthropod (or unidentified) sequence in the well with 5 or more reads
#   weak sequence      another arthropod (or unidentified) sequence with fewer than 5 reads: recorded, not deleted
#   within 2%          overlap distance to the primary sequence of 2% or less: differences counted only over the part
#                      both sequences cover, and the overlap must be at least 500 bases and at least 80% of the
#                      shorter sequence. "More than 2%" includes pairs that overlap too little to compare.
#   other family       family or order differs (recorded as a label only; NOT used for the categories, because
#                      mBRAVE names are missing for many sequences and a missing name used to count as no conflict)
#   same family named  both sequences carry an mBRAVE family name and it is the same (rule A, 1b only)
# Non-arthropod sequences and chimeric secondaries are removed earlier in the QC and do not count as other
# sequences.
#
# Two rule sets (split agreed 2 Dec 2026), chosen with the environment variable QC_RULES:
#   documented (tranche 1a, default)  the QC as the README documents it: "conflicting" = more than 2% different
#                                     (glossary), 5 reads is a real sequence (team decision), categories 1-16 only.
#                                     A 5-49 read main sequence with other sequences is ON_HOLD: 11 if they are all
#                                     weak and within 2%, otherwise 12 (Table 1: "any other secondary reads").
#                                     Control mosquito rows are removed (every plate) before the categories.
#   v3        (tranche 1b)            design changes on top: categories 17/18 (5-49 read main, only weak extras:
#                                     PASS); 11 = real secondaries all within 2%; the control mosquito is kept and
#                                     counts like any other arthropod sequence (27 Nov 2026 review); rule A (2 Dec
#                                     2026): a 50+ read main whose real secondaries more than 2% away all carry the
#                                     same mBRAVE family name as the primary (both named) is new category 19 (PASS)
#                                     instead of 9/10; 8 stays "all within 2%". A 5-49 read main with such
#                                     secondaries stays 12 (ON_HOLD).
# Categories 1-10 are the same under both except that 1b moves rule-A specimens from 9/10 to 19; 11/12 differ for 5-49 read mains.
#
# Version 3.1 (agreed 16 Dec 2026; evidence deck "BIOSCAN QC v3 evidence", slides 25 and 43-58). Official steps:
#   QC_STEPS=infer5,cap15,release10,release_inferred,bip,quarter18,split19
#   cap15             a same-family far secondary clears the specimen only if comparable and no more than 15% different
#                     (at 15-20% the closest named barcode is the same family only 47% of the time)
#   release_inferred  the 10% release rule uses the family names after the 5% inference (was: mBRAVE names only)
#   quarter18         5-49 read main, only weak (1-4 read) other sequences: if the strongest weak sequence (most reads,
#                     ties: lowest contig number) is more than 2% from the main, not the same family (inferred names) and
#                     has a quarter (25%) or more of the main's reads -> new category 18 (ON_HOLD); else 17 (PASS)
#                     (photo check, 75 specimens: the main was the wrong family in 15 of 34 in that zone, 1 of 32 elsewhere)
#   split19           category 19 split by what cleared the far secondaries (riskiest first): 21 = at least one other
#                     family under 10% of the reads; 22 = at least one possible NUMT (and no other family); 19 = same
#                     family only. All PASS.
# Equal reads: the main is mBRAVE's primary; a replacement in the BIP step breaks a full tie by the lowest contig number,
# so a rerun gives the same barcode. Chimera-labelled main sequences are kept (as in Feb 2026) and flagged in
# qc_categories (main_chimera_label).
v3_rules <- function() {
  r <- Sys.getenv("QC_RULES", "documented")
  if (!r %in% c("documented", "v3")) stop("QC_RULES must be 'documented' (tranche 1a) or 'v3' (tranche 1b), not '", r, "'")
  r
}

suppressPackageStartupMessages({ library(dplyr); library(Biostrings) })

# Overlap distance (overlapdist/overlap_distance.R, tested 8/8)
.v3_ov_one <- function(a, b, min_overlap_frac, min_overlap_bp) {
  if (is.na(a) || is.na(b) || !nzchar(a) || !nzchar(b))
    return(c(NA_real_, NA_real_, NA_real_, NA_real_))
  aln <- pairwiseAlignment(DNAString(a), DNAString(b), type = "overlap",
                           substitutionMatrix = nucleotideSubstitutionMatrix(match = 1, mismatch = -1, baseOnly = FALSE),
                           gapOpening = 0, gapExtension = 2)
  p <- strsplit(as.character(pattern(aln)), "")[[1]]
  s <- strsplit(as.character(subject(aln)), "")[[1]]
  gap <- p == "-" | s == "-"
  mism <- !gap & p != s & p != "N" & s != "N"
  ov <- length(p)
  c(sum(gap) + sum(mism), ov, if (ov > 0) 100 * (sum(gap) + sum(mism)) / ov else NA_real_,
    as.numeric(ov >= min_overlap_bp && ov >= min_overlap_frac * min(nchar(a), nchar(b))))
}
overlap_distance <- function(a, b, min_overlap_frac = 0.8, min_overlap_bp = 500) {
  stopifnot(length(a) == length(b))
  if (length(a) == 0)
    return(data.frame(differences = numeric(0), overlap = numeric(0), pct = numeric(0), comparable = logical(0)))
  m <- matrix(mapply(.v3_ov_one, a, b, MoreArgs = list(min_overlap_frac = min_overlap_frac, min_overlap_bp = min_overlap_bp),
                     USE.NAMES = FALSE), ncol = 4, byrow = TRUE)
  data.frame(differences = m[, 1], overlap = m[, 2], pct = m[, 3], comparable = m[, 4] == 1)
}

# Sequence clean-up for the alignment: no gaps or spaces, upper case, any other letter (IUPAC codes) -> N
v3_clean <- function(x) gsub("[^ACGTN]", "N", toupper(gsub("[-.[:space:]]", "", as.character(x))))
v3_none <- function(x) { x <- as.character(x); x[is.na(x) | x == ""] <- "None"; x }
v3_other_family <- function(o, f, main_o, main_f) {
  o <- v3_none(o); f <- v3_none(f); main_o <- v3_none(main_o); main_f <- v3_none(main_f)
  (f != "None" & main_f != "None" & f != main_f) | (o != "None" & main_o != "None" & o != main_o)
}
# Rule A (tranche 1b, agreed 2 Dec 2026; category 19): both sequences carry an mBRAVE family name and it is the same family.
# A missing name never counts as the same family. Evidence: docs/changes/tranche1_split_plan.md (sequence tests and image checks 1-3).
v3_same_family_named <- function(f, main_f) {
  f <- v3_none(f); main_f <- v3_none(main_f)
  f != "None" & main_f != "None" & f == main_f
}

# ---- Optional 1b steps (agreed 2 Dec 2026), each switched on by name in QC_STEPS (comma separated), v3 rules only,
# so every step can be run and measured on its own:
#   infer15    (tranche 1c) rule A with inferred families and a 15% cap: a family missing on either sequence is taken
#              from the closest NAMED main sequence in the batch if it is within 5% (checked on named mains: right in
#              99.9-100% of cases); a same-family far secondary counts as passed only if it is within 15% of the main
#              (holds NTML_020_G2, two Cecidomyiidae 21% apart seen as two insects).
#   release10  (tranche 1d) a far secondary of another named family with under 10% of the main's reads does not count
#              (6 Dec 2026: no parasitoid/predator exception; that list is R&D only, step parapred10 and column
#              parapred_pair / real_far_released_parapred) (image checks 4-5: 0 of 67 whole specimens
#              with two insects). Applied to all sample types for now (organism part is not read by the QC).
#   bip        (tranche 2) the QC runs on the BIP-corrected copy of the batch; a main sequence that still has a stop
#              codon in every frame is replaced (bip_stop_codon_step) or is category 20 (possible NUMT, ON_HOLD), and a
#              far secondary with a stop codon in every frame (possible NUMT) does not count (image check 6: 0 of 34).
# Without steps, rule A is as coded in 1b (same named family, no cap). Evidence: docs/changes/tranche1_split_plan.md and
# the "QC v3 evidence by category" document.
v3_steps <- function() {
  s <- trimws(strsplit(Sys.getenv("QC_STEPS", ""), ",")[[1]])
  s <- s[nzchar(s)]
  allowed <- c("infer15", "infer5", "cap15", "release10", "release_inferred", "parapred10", "bip", "quarter18", "split19")
  bad <- setdiff(s, allowed)
  if (length(bad)) stop("unknown QC_STEPS: ", paste(bad, collapse = ", "), " (allowed: ", paste(allowed, collapse = ", "), ")")
  s
}
# Steps split for the full rerun (6 Dec 2026): infer5 = inferred family names (closest named main within 5%),
# cap15 = the 15% cap on rule A (R&D, not in the official category). infer15 (the 1c test runs) = infer5 + cap15.
v3_has_infer <- function(steps) any(c("infer5", "infer15") %in% steps)
v3_has_cap <- function(steps) any(c("cap15", "infer15") %in% steps)
# Families whose DNA can be inside another insect (parasitoids, parasites, predators). R&D only (6 Dec 2026): labels
# pairs (parapred_pair) and, with step parapred10, holds them as before. Same lists as the image checks (make_image_check5.py).
v3_parapred_families <- c(
  "Braconidae", "Ichneumonidae", "Platygastridae", "Diapriidae", "Scelionidae", "Encyrtidae", "Pteromalidae",
  "Eulophidae", "Mymaridae", "Ceraphronidae", "Megaspilidae", "Figitidae", "Proctotrupidae", "Dryinidae", "Bethylidae",
  "Aphelinidae", "Trichogrammatidae", "Eupelmidae", "Torymidae", "Eurytomidae", "Chalcididae", "Ormyridae",
  "Perilampidae", "Eucharitidae", "Signiphoridae", "Tetracampidae", "Mymarommatidae", "Heloridae", "Evaniidae",
  "Gasteruptiidae", "Aulacidae", "Chrysididae", "Embolemidae", "Cynipidae", "Ibaliidae", "Chalcidoidea_incertae_sedis",
  "Tachinidae", "Pipunculidae", "Conopidae", "Bombyliidae", "Acroceridae", "Sarcophagidae", "Cecidomyiidae", "Phoridae",
  "Ceratopogonidae", "Empididae", "Hybotidae", "Dolichopodidae", "Asilidae", "Scathophagidae", "Coccinellidae",
  "Anthocoridae", "Nabidae", "Reduviidae", "Carabidae", "Staphylinidae", "Cantharidae", "Formicidae", "Vespidae",
  "Crabronidae", "Pompilidae", "Chrysopidae", "Hemerobiidae", "Raphidiidae", "Lycosidae", "Linyphiidae", "Araneidae",
  "Tetragnathidae", "Theridiidae", "Salticidae", "Thomisidae")
v3_is_parapred <- function(f, main_f, o, main_o)   # R&D label only (6 Dec 2026): either sequence in a listed family/order
  (f %in% v3_parapred_families) | (main_f %in% v3_parapred_families) | (o %in% v3_parapred_orders) | (main_o %in% v3_parapred_orders)
v3_parapred_orders <- c("Strepsiptera", "Mesostigmata", "Trombidiformes", "Sarcoptiformes", "Ixodida", "Psocodea",
                        "Siphonaptera", "Araneae", "Odonata", "Opiliones", "Pseudoscorpiones", "Neuroptera")

# TRUE if the sequence has at least one reading frame (3 frames, both strands) without a stop codon under NCBI
# genetic code 5 (invertebrate mitochondrial: stops TAA and TAG). Same rule as stopcodon.has_stop_free_orf().
v3_stop_free <- function(seqs) {
  code5 <- getGeneticCode("5")
  vapply(as.character(seqs), function(s) {
    if (is.na(s) || nchar(s) < 3) return(FALSE)
    d <- DNAString(s)
    for (x in list(d, reverseComplement(d))) for (f in 0:2) {
      n <- length(x) - f
      n <- n - n %% 3
      if (n < 3) next
      aa <- as.character(suppressWarnings(translate(subseq(x, f + 1, f + n), genetic.code = code5,
                                                    if.fuzzy.codon = "X", no.init.codon = TRUE)))
      if (!grepl("*", aa, fixed = TRUE)) return(TRUE)
    }
    FALSE
  }, logical(1), USE.NAMES = FALSE)
}

.v3_kmers <- function(s, k = 15, step = 1) {
  n <- nchar(s)
  if (is.na(n) || n < k) return(character(0))
  st <- seq(1, n - k + 1, by = step)
  substring(s, st, st + k - 1)
}
# Family of the closest named main sequence in the batch, if within max_pct (overlap distance), else "None".
# seqs: sequences to name; exclude: their specimen (its own main is never used); main_info: v3_main_info().
v3_infer_family <- function(seqs, exclude, main_info, max_pct = 5, n_cand = 8) {
  out <- rep("None", length(seqs))
  if (!length(seqs)) return(out)
  named <- main_info[main_info$main_f != "None" & nchar(main_info$main_seq) >= 500, ]
  if (!nrow(named)) return(out)
  km <- lapply(named$main_seq, .v3_kmers, step = 3)
  idx_k <- unlist(km)
  idx_j <- rep(seq_len(nrow(named)), lengths(km))
  seqs <- gsub("N", "", seqs, fixed = TRUE)   # an N is a base BIP put back but could not name: leave it out here
  for (i in seq_along(seqs)) {
    q <- unique(.v3_kmers(seqs[i]))
    if (!length(q)) next
    hits <- idx_j[idx_k %in% q]
    hits <- hits[named$pid[hits] != exclude[i]]
    if (!length(hits)) next
    cand <- as.integer(names(sort(table(hits), decreasing = TRUE)))[seq_len(min(n_cand, length(unique(hits))))]
    best <- Inf
    for (j in cand) {
      r <- .v3_ov_one(named$main_seq[j], seqs[i], 0.8, 500)
      if (!is.na(r[4]) && r[4] == 1 && r[3] < best) { best <- r[3]; fam <- named$main_f[j] }
    }
    if (best <= max_pct) out[i] <- fam
  }
  out
}

# Which far real secondaries do not count against the specimen (column pass_far), and why (pass_reason).
# Within-2% secondaries are not far. steps: v3_steps(). Rule A as coded when infer15 is off.
v3_rule_flags <- function(real, main_info, steps = v3_steps(), fams = NULL) {
  # fams: optional data frame (main_f_used, sec_f_used) from an earlier call with inferred names, so the inference
  # (the slow part) runs once when the option columns are computed
  if (nrow(real) == 0)
    return(real %>% mutate(main_f_used = character(0), sec_f_used = character(0), parapred_pair = logical(0), pass_far = logical(0),
                           pass_reason = character(0)))
  far <- !real$within_2pct
  main_f_used <- real$main_f
  sec_f_used <- v3_none(real$f_primary)
  if (v3_has_infer(steps) && !is.null(fams)) {
    main_f_used <- fams$main_f_used; sec_f_used <- fams$sec_f_used
  } else if (v3_has_infer(steps)) {
    need_m <- far & main_f_used == "None"
    if (any(need_m)) {
      mm <- unique(real$pid[need_m])
      inf <- setNames(v3_infer_family(main_info$main_seq[match(mm, main_info$pid)], mm, main_info), mm)
      main_f_used[need_m] <- inf[real$pid[need_m]]
    }
    need_s <- far & sec_f_used == "None"
    if (any(need_s)) sec_f_used[need_s] <- v3_infer_family(v3_clean(real$sequence[need_s]), real$pid[need_s], main_info)
  }
  same <- main_f_used != "None" & sec_f_used != "None" & main_f_used == sec_f_used
  if (v3_has_cap(steps)) same <- same & !is.na(real$comparable) & real$comparable & !is.na(real$pct) & real$pct <= 15
  release <- rep(FALSE, nrow(real))
  if ("release10" %in% steps) {
    o <- v3_none(real$o_primary); f <- v3_none(real$f_primary)
    # 6 Dec 2026 (Lyndall): the parasitoid/predator list is R&D, not part of the categories. The release rule applies
    # to every pair of named families; step "parapred10" (R&D option column only) re-applies the old exclusion.
    # version 3.1 (16 Dec 2026): with release_inferred, the family names after the 5% inference are used
    rf <- if ("release_inferred" %in% steps) sec_f_used else f
    rm <- if ("release_inferred" %in% steps) main_f_used else real$main_f
    release <- !same & rf != "None" & rm != "None" & rf != rm &
      !is.na(real$reads / real$main_reads) & real$reads / real$main_reads < 0.10
    if ("parapred10" %in% steps) release <- release & !v3_is_parapred(f, real$main_f, o, real$main_o)
  }
  numt <- rep(FALSE, nrow(real))
  if ("bip" %in% steps && any(far)) numt[far] <- !v3_stop_free(v3_clean(real$sequence[far]))
  real %>% mutate(main_f_used = main_f_used, sec_f_used = sec_f_used,
                  parapred_pair = v3_is_parapred(v3_none(real$f_primary), real$main_f, v3_none(real$o_primary), real$main_o),
                  pass_far = far & (same | release | numt),
                  pass_reason = case_when(!far ~ "", same ~ "same family", release ~ "minor other family",
                                          numt ~ "possible NUMT", TRUE ~ ""))
}

# Tranche 2 (bip): stop-codon step on all arthropod sequences of the batch (before step 2.5), read from the BIP-corrected
# copy. df: qc_tsv_arthropod_primary (primary and secondary rows); bip_corr: the bip_corrections*.csv rows (apply_bip.py);
# old24: v3_no_tax_old_main (pid, Contig_ID) from step 2.4. Returns list(df, replaced, possible_numt, old24, counts).
#   0. BIP corrections are used only for sequences with 5 or more reads (weaker ones get the original back);
#   1. step 2.4 undone where the former main sequence is stop-free and its family can be inferred (within 5%);
#   2. a main sequence (5+ reads) still with a stop codon in every frame is replaced by a stop-free named arthropod
#      secondary with 5+ reads (not chimera, not the control mosquito, same family if the main is named):
#      most reads, then length closest to 658 bp, then fewest Ns (changed 3 Dec 2026: was length first);
#   3. otherwise its specimen goes to possible_numt (category 20).
v3_bip_step <- function(df, bip_corr, old24 = data.frame(pid = character(0), Contig_ID = character(0))) {
  df <- df %>% ungroup()
  replaced <- data.frame(pid = character(0), old_contig = character(0), new_contig = character(0),
                         replacement_reason = character(0), stringsAsFactors = FALSE)
  cor <- bip_corr %>% mutate(contig_id = as.character(contig_id)) %>% filter(status == "corrected")
  m <- match(paste(df$pid, as.character(df$Contig_ID)), paste(cor$pid, cor$contig_id))
  is_cor <- !is.na(m)
  # the data must come from the corrected copy
  now <- toupper(df$sequence)
  uncorrected <- sum(is_cor & now == toupper(cor$original_sequence[m]) & now != toupper(cor$corrected_sequence[m]))
  if (uncorrected > 0) stop(uncorrected, " BIP-corrected sequences are uncorrected in the data: batch_path must be the bip_corrected copy")
  # 0.
  low <- is_cor & as.numeric(df$rep_count_primary) < 5
  df$sequence[low] <- cor$original_sequence[m[low]]
  if ("seq_length" %in% names(df)) df$seq_length[is_cor] <- nchar(df$sequence[is_cor])
  swap <- function(d, pids, contigs) {
    k <- paste(pids, contigs)
    d %>% mutate(assignment = case_when(paste(pid, as.character(Contig_ID)) %in% k ~ "primary",
                                        pid %in% pids & assignment == "primary" ~ "secondary",
                                        TRUE ~ assignment))
  }
  mains <- function(d) v3_main_info(d %>% filter(assignment == "primary"))
  # 1.
  back <- df %>% filter(paste(pid, as.character(Contig_ID)) %in% paste(old24$pid, old24$Contig_ID),
                        as.numeric(rep_count_primary) >= 5) %>% distinct(pid, .keep_all = TRUE)
  fam <- character(0)
  if (nrow(back)) {
    bs <- v3_clean(back$sequence)
    ok <- v3_stop_free(bs)
    fam <- rep("None", nrow(back))
    if (any(ok)) fam[ok] <- v3_infer_family(bs[ok], back$pid[ok], mains(df))
    keep <- ok & fam != "None"
    back <- back[keep, ]
    fam <- fam[keep]
  }
  if (nrow(back)) {
    mi <- mains(df)
    replaced <- bind_rows(replaced, data.frame(
      pid = back$pid, old_contig = mi$main_contig[match(back$pid, mi$pid)], new_contig = as.character(back$Contig_ID),
      replacement_reason = paste0("step 2.4 undone: the former main sequence is stop-free and its family is inferred as ",
                                  fam, " (closest named main sequence within 5%)"), stringsAsFactors = FALSE))
    df <- swap(df, back$pid, as.character(back$Contig_ID))
    old24 <- old24 %>% filter(!(pid %in% back$pid))
  }
  # 2.
  mi <- mains(df) %>% filter(main_reads >= 5)
  bad <- mi[!v3_stop_free(mi$main_seq), ]
  cand <- df %>%
    filter(pid %in% bad$pid, assignment == "secondary") %>%
    mutate(cand_contig = as.character(Contig_ID), cand_reads = as.numeric(rep_count_primary),
           cand_f = v3_none(f_primary), cand_seq = v3_clean(sequence)) %>%
    filter(cand_reads >= 5, p_primary %in% "Arthropoda", cand_f != "None",
           !(grepl("chimera", otu_primary) %in% TRUE), !(otu_primary %in% "BOLD:AAA3436")) %>%
    inner_join(bad %>% dplyr::select(pid, main_contig, main_f), by = "pid") %>%
    filter(cand_contig != main_contig, main_f == "None" | cand_f == main_f)
  cand <- cand[v3_stop_free(cand$cand_seq), ]
  best <- cand %>%
    mutate(len_off = abs(nchar(cand_seq) - 658), n_N = nchar(gsub("[^N]", "", cand_seq))) %>%
    mutate(cand_cn = suppressWarnings(as.numeric(cand_contig))) %>%
    # version 3.1 (16 Dec 2026): a full tie is broken by the lowest contig number, so a rerun gives the same barcode
    group_by(pid) %>% arrange(-cand_reads, len_off, n_N, cand_cn, .by_group = TRUE) %>% slice_head(n = 1) %>% ungroup()
  if (nrow(best)) {
    replaced <- bind_rows(replaced, data.frame(
      pid = best$pid, old_contig = best$main_contig, new_contig = best$cand_contig,
      replacement_reason = paste0("main sequence has a stop codon in every frame after BIP; replaced by a stop-free ",
                                  best$cand_f, " secondary (", best$cand_reads, " reads, ", nchar(best$cand_seq), " bp)"),
      stringsAsFactors = FALSE))
    df <- swap(df, best$pid, best$cand_contig)
  }
  # 3.
  numt <- setdiff(bad$pid, best$pid)
  list(df = df, replaced = replaced, possible_numt = numt, old24 = old24,
       counts = c(corrections = nrow(cor), flagged = nrow(bip_corr), corrected_in_data = sum(is_cor),
                  corrected_low_reads_reverted = sum(low), step24_undone = sum(grepl("^step 2.4", replaced$replacement_reason)),
                  main_stop = nrow(bad), main_replaced = nrow(best), possible_numt = length(numt)))
}

# ---- Full rerun (6 Dec 2026): every option side by side, on the same data ----
# Categories under each cumulative rule set, so gains and losses can be traced per step. Official category =
# infer5 + release10 + bip (no cap). The option columns ignore category 20 (a possible-NUMT main), as tranche 1 did.
v3_option_sets <- list(
  category_documented  = list(rules = "documented", steps = character(0)),
  category_A           = list(rules = "v3", steps = character(0)),
  category_A_infer     = list(rules = "v3", steps = "infer5"),
  category_A_infer_cap = list(rules = "v3", steps = c("infer5", "cap15")),
  category_release     = list(rules = "v3", steps = c("infer5", "release10")),
  category_release_parapred = list(rules = "v3", steps = c("infer5", "release10", "parapred10")),   # R&D: old exclusion
  category_numt        = list(rules = "v3", steps = c("infer5", "release10", "bip")),
  # 6 Dec 2026 (Lyndall): the official rules without the release rule, so specimens that pass only because of it
  # can be found (official PASS, this column not PASS) and moved to ON_HOLD later if the team decides
  category_no_release  = list(rules = "v3", steps = c("infer5", "bip")))
v3_option_categories <- function(main_df, real0, weak, main_info) {
  # main_df: one row per categorised specimen (pid, main_reads); real0: v3_distances(v3_others(...)) of real secondaries
  fams <- v3_rule_flags(real0, main_info, c("infer5")) %>% dplyr::select(main_f_used, sec_f_used)
  out <- main_df %>% dplyr::select(pid)
  for (nm in names(v3_option_sets)) {
    o <- v3_option_sets[[nm]]
    summ <- v3_summary(v3_rule_flags(real0, main_info, o$steps, fams = fams), weak)
    df <- main_df %>% dplyr::select(pid, main_reads) %>% left_join(summ, by = "pid") %>% mutate(main_possible_numt = FALSE)
    out[[nm]] <- v3_assign(df, rules = o$rules)$category
  }
  out
}
# Which step first released (documented ON_HOLD -> PASS) or held (documented PASS -> not PASS) a specimen.
# final_cat: the official category (with category 20).
v3_step_labels <- c(category_A = "1b: weak extras pass (17) or rule A (19)", category_A_infer = "1c: inferred family name",
                    category_release = "1d: release rule (other family under 10%)",
                    category_numt = "tranche 2: possible-NUMT secondary ignored")
v3_released_held <- function(opt, final_cat) {
  if (nrow(opt) == 0) return(data.frame(released_by = character(0), held_by = character(0), cap15_would_hold = logical(0)))
  dec <- function(x) v3_decision(as.numeric(x)) == "YES"
  doc <- dec(opt$category_documented); fin <- dec(final_cat)
  steps <- c("category_A", "category_A_infer", "category_release", "category_numt")
  first_true <- function(m) apply(m, 1, function(r) { i <- which(r); if (length(i)) steps[i[1]] else NA_character_ })
  pass_m <- sapply(steps, function(s) dec(opt[[s]])); if (is.null(dim(pass_m))) pass_m <- matrix(pass_m, nrow = 1, dimnames = list(NULL, steps))
  rel <- first_true(pass_m); held <- first_true(!pass_m)
  released_by <- ifelse(!doc & fin, ifelse(is.na(rel), "other", unname(v3_step_labels[rel])), "")
  held_by <- ifelse(doc & !fin, ifelse(as.numeric(final_cat) == 20, "tranche 2: main sequence still has a stop codon (category 20)",
                                       ifelse(is.na(held), "other", unname(v3_step_labels[held]))), "")
  data.frame(released_by = released_by, held_by = held_by,
             cap15_would_hold = dec(opt$category_A_infer) & !dec(opt$category_A_infer_cap), stringsAsFactors = FALSE)
}
# BOLD upload (agreed 6 Dec 2026): every specimen is QC'd; only PASS specimens that are not internal / BGE plates,
# controls, EDTA_PLATE or test runs go to BOLD. One place to change the list.
V3_BOLD_EXCLUDE_PREFIX <- "^(BGEP|BGEG|BGKU|BGPT|BGE|TOL-|BSN|EDTA_PLATE|CONTROL_)"
V3_TEST_VARIANT <- "^(batch[0-9]+_[0-9]+nL|[0-9]+cycles|[0-9]+nL)$"
v3_bold_upload <- function(pid, decision, run_variant) {
  reason <- case_when(grepl("^CONTROL_", pid) ~ "control well",
                      grepl("^BSN", pid) ~ "internal plate (BSN)",
                      grepl("^EDTA_PLATE", pid) ~ "EDTA plate",
                      grepl(V3_BOLD_EXCLUDE_PREFIX, pid) ~ "BGE partner plate (BGE*/TOL-)",
                      grepl(V3_TEST_VARIANT, run_variant) ~ "test run (comparison only)",
                      !(decision %in% c("YES", "PASS")) ~ "not PASS",
                      TRUE ~ "")
  data.frame(bold_upload = ifelse(reason == "", "yes", "no"), bold_reason = reason, stringsAsFactors = FALSE)
}

# One row per specimen: its main sequence
v3_main_info <- function(primaries) {
  primaries %>% ungroup() %>%
    transmute(pid, main_contig = as.character(Contig_ID), main_reads = as.numeric(rep_count_primary),
              main_o = v3_none(o_primary), main_f = v3_none(f_primary), main_seq = v3_clean(sequence),
              main_otu = if ("otu_primary" %in% names(primaries)) as.character(otu_primary) else NA_character_) %>%
    distinct(pid, .keep_all = TRUE)
}

# Other sequences of each specimen (secondary rows, one per contig, never the main contig itself)
v3_others <- function(rows, main_info) {
  rows %>% ungroup() %>%
    filter(assignment == "secondary") %>%
    mutate(Contig_ID = as.character(Contig_ID)) %>%
    distinct(pid, Contig_ID, .keep_all = TRUE) %>%
    inner_join(main_info, by = "pid") %>%
    filter(Contig_ID != main_contig) %>%
    mutate(reads = as.numeric(rep_count_primary),
           other_family = v3_other_family(o_primary, f_primary, main_o, main_f),
           same_family_named = v3_same_family_named(f_primary, main_f))
}

# Overlap distance of every other sequence (real and weak) to the primary sequence. Pairs that are identical are
# not aligned (distance 0, full overlap).
v3_distances <- function(others) {
  if (nrow(others) == 0)
    return(others %>% mutate(differences = numeric(0), overlap = numeric(0), pct = numeric(0), comparable = logical(0),
                             within_2pct = logical(0)))
  sec <- v3_clean(others$sequence)
  same <- sec == others$main_seq
  d <- data.frame(differences = rep(0, nrow(others)), overlap = as.numeric(nchar(sec)), pct = rep(0, nrow(others)),
                  comparable = nchar(sec) >= 500)
  if (any(!same)) d[!same, ] <- overlap_distance(others$main_seq[!same], sec[!same])
  bind_cols(others, d) %>% mutate(within_2pct = !is.na(comparable) & comparable & !is.na(pct) & pct <= 2)
}

# Version 3.1 (quarter18): per specimen with a 5-49 read main, its strongest weak sequence (most reads; ties: lowest
# contig number), whether it is the same family as the main (names after the 5% inference when an infer step is on)
# and whether it holds the specimen (category 18): more than 2% away, not the same family, a quarter or more of the reads.
v3_hold18 <- function(weak, main_info, steps) {
  w <- weak %>% filter(main_reads < 50)
  empty <- data.frame(pid = character(0), hold18 = logical(0), weak18_contig = character(0), weak18_share = numeric(0),
                      weak18_kind = character(0), stringsAsFactors = FALSE)
  if (nrow(w) == 0) return(empty)
  w <- w %>% mutate(cn = suppressWarnings(as.numeric(Contig_ID))) %>% arrange(pid, desc(reads), cn) %>%
    distinct(pid, .keep_all = TRUE)
  mf <- w$main_f; sf <- v3_none(w$f_primary)
  if (v3_has_infer(steps) && !is.null(main_info)) {
    nm <- !w$within_2pct & mf == "None"
    if (any(nm)) mf[nm] <- v3_infer_family(w$main_seq[nm], w$pid[nm], main_info)
    ns <- !w$within_2pct & sf == "None"
    if (any(ns)) sf[ns] <- v3_infer_family(v3_clean(w$sequence[ns]), w$pid[ns], main_info)
  }
  same <- mf != "None" & sf != "None" & mf == sf
  share <- w$reads / w$main_reads
  data.frame(pid = w$pid, hold18 = !w$within_2pct & !same & share >= 0.25, weak18_contig = w$Contig_ID,
             weak18_share = round(share, 3),
             weak18_kind = ifelse(w$within_2pct, "within 2%", ifelse(same, "same family", "other family or unnamed")),
             stringsAsFactors = FALSE)
}

# Per specimen summary of its other sequences. main_info and steps are only needed for the version 3.1 steps
# quarter18 (category 18) and split19 (categories 21, 22); without them the summary is as in version 3.0.
v3_summary <- function(real, weak, main_info = NULL, steps = character(0)) {
  if (!"pass_far" %in% names(real))   # rule A as coded, if v3_rule_flags() was not run
    real <- real %>% mutate(pass_far = !within_2pct & same_family_named,
                            pass_reason = ifelse(pass_far, "same family", ""))
  if (!"parapred_pair" %in% names(real)) real$parapred_pair <- rep(FALSE, nrow(real))
  rs <- real %>% group_by(pid) %>%
    summarise(n_real_secondaries = n(),
              real_max_reads = max(reads),
              real_all_within_2pct = all(within_2pct),
              real_max_pct = if (all(is.na(pct))) NA_real_ else round(max(pct, na.rm = TRUE), 2),
              real_other_family = any(other_family),        # label only
              # 1b (category 19): every real secondary is within 2% OR passed by rule A (and the optional steps);
              # pass_far comes from v3_rule_flags(); without it, rule A as coded (same named family)
              real_all_within_2pct_or_family = all(within_2pct | pass_far),
              real_far_same_family = sum(pass_reason == "same family"),         # far secondaries passed by rule A
              real_far_minor_other = sum(pass_reason == "minor other family"),  # far secondaries passed by release10
              real_far_numt = sum(pass_reason == "possible NUMT"),          # far secondaries passed by bip (stop codons)
              real_far_released_parapred = sum(pass_reason == "minor other family" & parapred_pair),  # R&D label (6 Dec 2026)
              reason_19 = paste(sort(unique(pass_reason[nzchar(pass_reason)])), collapse = " + "),
              .groups = "drop")
  ws <- weak %>% group_by(pid) %>%
    summarise(n_weak_sequences = n(),
              weak_max_reads = max(reads),
              weak_all_within_2pct = all(within_2pct),
              weak_other_family = any(other_family),        # label only
              .groups = "drop")
  out <- full_join(rs, ws, by = "pid")
  if ("split19" %in% steps)   # riskiest reason first: other family under 10% > possible NUMT > same family
    out <- out %>% mutate(cat19_kind = case_when(coalesce(real_far_minor_other, 0L) > 0 ~ 21,
                                                 coalesce(real_far_numt, 0L) > 0 ~ 22, TRUE ~ 19))
  if ("quarter18" %in% steps) out <- out %>% left_join(v3_hold18(weak, main_info, steps), by = "pid")
  out
}

# Category from the primary sequence's reads and the summary (columns from v3_summary, plus main_reads).
# 1a uses read counts and the 2% overlap distance only. 1b also uses rule A (same named mBRAVE family, category 19).
# rules: "documented" (tranche 1a) or "v3" (tranche 1b); see the header.
v3_assign <- function(df, rules = v3_rules()) {
  doc <- identical(rules, "documented")
  if (!"main_possible_numt" %in% names(df)) df$main_possible_numt <- FALSE   # set by bip_stop_codon_step (tranche 2)
  if (!"hold18" %in% names(df)) df$hold18 <- FALSE          # version 3.1, from v3_summary(..., steps with quarter18)
  if (!"cat19_kind" %in% names(df)) df$cat19_kind <- 19     # version 3.1, from v3_summary(..., steps with split19)
  df %>%
    mutate(n_real_secondaries = coalesce(as.integer(n_real_secondaries), 0L),
           n_weak_sequences = coalesce(as.integer(n_weak_sequences), 0L),
           real_all_within_2pct = coalesce(real_all_within_2pct, TRUE),
           real_all_within_2pct_or_family = coalesce(real_all_within_2pct_or_family, real_all_within_2pct),
           weak_all_within_2pct = coalesce(weak_all_within_2pct, TRUE),
           # 1b only: rule A (every far real secondary the same named mBRAVE family) -> 19 for a 50+ read main
           rule_a = !doc & !real_all_within_2pct & real_all_within_2pct_or_family,
           hold18 = hold18 %in% TRUE,                                   # version 3.1
           cat19_kind = coalesce(as.numeric(cat19_kind), 19),           # version 3.1
           category = case_when(
             main_reads < 5 ~ 14,
             # tranche 2: main still has a stop codon after BIP and no clean sequence could replace it
             !doc & main_possible_numt %in% TRUE ~ 20,
             # no other sequence at all
             n_real_secondaries == 0 & n_weak_sequences == 0 & main_reads > 200 ~ 1,
             n_real_secondaries == 0 & n_weak_sequences == 0 & main_reads >= 50 ~ 2,
             n_real_secondaries == 0 & n_weak_sequences == 0 ~ 3,
             # only weak other sequences (fewer than 5 reads)
             n_real_secondaries == 0 & main_reads > 200 & weak_all_within_2pct ~ 4,
             n_real_secondaries == 0 & main_reads >= 50 & main_reads <= 200 & weak_all_within_2pct ~ 5,
             n_real_secondaries == 0 & main_reads > 200 ~ 6,
             n_real_secondaries == 0 & main_reads >= 50 ~ 7,
             !doc & n_real_secondaries == 0 & hold18 ~ 18,   # version 3.1 (quarter18)
             n_real_secondaries == 0 & weak_all_within_2pct ~ if (doc) 11 else 17,
             n_real_secondaries == 0 ~ if (doc) 12 else 17,   # 17 and 18 merged (2 Dec 2026): both PASS
             # real secondaries (5 or more reads)
             main_reads >= 50 & real_all_within_2pct ~ 8,
             main_reads >= 50 & rule_a ~ cat19_kind,   # 19, or 21 / 22 with split19 (version 3.1)
             main_reads > 200 ~ 9,
             main_reads >= 50 ~ 10,
             real_all_within_2pct & !doc ~ 11,
             TRUE ~ 12)) %>%
    dplyr::select(-rule_a, -hold18, -cat19_kind)
}

v3_explanation <- c(
  "1"  = "Only one sequence, more than 200 reads. No other sequence at all, including weak ones",
  "2"  = "Only one sequence, 50 to 200 reads. No other sequence at all, including weak ones",
  "3"  = "Only one sequence, 5 to 49 reads. No other sequence at all, including weak ones",
  "4"  = "Primary sequence more than 200 reads. Other sequences are all weak (under 5 reads) and within 2% of the primary",
  "5"  = "Primary sequence 50 to 200 reads. Other sequences are all weak (under 5 reads) and within 2% of the primary",
  "6"  = "Primary sequence more than 200 reads. Other sequences are all weak (under 5 reads); at least one is more than 2% from the primary",
  "7"  = "Primary sequence 50 to 200 reads. Other sequences are all weak (under 5 reads); at least one is more than 2% from the primary",
  "8"  = "Primary sequence 50 or more reads. Real secondary sequences (5 or more reads) are all within 2% of the primary",
  "9"  = "Primary sequence more than 200 reads. At least one real secondary sequence (5 or more reads) more than 2% from the primary",
  "10" = "Primary sequence 50 to 200 reads. At least one real secondary sequence (5 or more reads) more than 2% from the primary",
  "11" = "Primary sequence 5 to 49 reads. Real secondary sequences (5 or more reads), all within 2% of the primary",
  "12" = "Primary sequence 5 to 49 reads. At least one real secondary sequence (5 or more reads) more than 2% from the primary",
  "13" = "No sequence obtained",
  "14" = "Arthropod sequence with fewer than 5 reads",
  "15" = "Only non-arthropod sequences",
  "16" = "Control mosquito well: 200 or more control mosquito reads (spiked specimen), or 5 or more and no other arthropod sequence with 5 or more reads",
  "17" = "Primary sequence 5 to 49 reads. Other sequences are all weak (under 5 reads) and within 2% of the primary",
  "18" = "Primary sequence 5 to 49 reads. Other sequences are all weak (under 5 reads), but the strongest is from a different family (or has no family name even after inference) and has a quarter or more of the primary's reads",
  "19" = "Primary sequence 50 or more reads. Real secondary sequences (5 or more reads) more than 2% from the primary are all judged not a second insect: the same mBRAVE family as the primary, or (release10) another family with under 10% of the reads, or (bip) a possible NUMT with a stop codon in every reading frame; see reason_19",
  "20" = "Primary sequence 5 or more reads with a stop codon in every reading frame after BIP (possible NUMT), and no stop-free named secondary sequence with 5 or more reads to replace it",
  "21" = "Primary sequence 50 or more reads. Real secondary sequences (5 or more reads) more than 2% from the primary are all cleared; at least one is a different family (mBRAVE or inferred) with under 10% of the primary's reads; any others are the same family (within 15%) or possible NUMTs",
  "22" = "Primary sequence 50 or more reads. Real secondary sequences (5 or more reads) more than 2% from the primary are all cleared; at least one has a stop codon in every reading frame after BIP (possible NUMT); any others are the same family (within 15%)")

# Explanations for the chosen rule set: under "documented", 11 and 12 cover what 17/18 cover under "v3"
v3_explanation_for <- function(rules = v3_rules()) {
  e <- v3_explanation
  if (identical(rules, "documented")) {
    e["11"] <- "Primary sequence 5 to 49 reads. Other sequences are all weak (under 5 reads) and within 2% of the primary"
    e["12"] <- "Primary sequence 5 to 49 reads. At least one real secondary sequence (5 or more reads), or a weak one more than 2% from the primary"
    e <- e[setdiff(names(e), c("17", "18", "19", "20", "21", "22"))]
  } else {   # rule A: 9/10 exclude what went to 19; 17 and 18 merged into 17
    e["9"]  <- "Primary sequence more than 200 reads. At least one real secondary sequence (5 or more reads) more than 2% from the primary and not passed by rule A (category 19)"
    e["10"] <- "Primary sequence 50 to 200 reads. At least one real secondary sequence (5 or more reads) more than 2% from the primary and not passed by rule A (category 19)"
    e["17"] <- "Primary sequence 5 to 49 reads. Other sequences are all weak (under 5 reads); none from a different family (or unnamed) has a quarter or more of the primary's reads"
    e["19"] <- "Primary sequence 50 or more reads. Real secondary sequences (5 or more reads) more than 2% from the primary are all the same family as the primary (mBRAVE or inferred) and within 15% of it"
  }
  e
}

# Report card wording for the chosen rule set (19 exists only under "v3")
v3_portal_for <- function(rules = v3_rules()) {
  p <- v3_portal
  if (identical(rules, "documented")) p <- p[setdiff(names(p), c("18", "19", "20", "21", "22"))]
  p
}

# Report card (portal) wording
v3_portal <- c(
  "1"  = "A single sequence present (>200 reads)",
  "2"  = "A single sequence present (50 - 200 reads)",
  "3"  = "A single sequence present (5 - 49 reads)",
  "4"  = "Multiple sequences present with one dominant (>200 reads); other sequences are supported by fewer than 5 reads",
  "5"  = "Multiple sequences present with one dominant (50 - 200 reads); other sequences are supported by fewer than 5 reads",
  "6"  = "Multiple sequences present with one dominant (>200 reads); other sequences are supported by fewer than 5 reads",
  "7"  = "Multiple sequences present with one dominant (50 - 200 reads); other sequences are supported by fewer than 5 reads",
  "8"  = "Multiple sequences present but all differ by 2% or less; one sequence is dominant (50 or more reads)",
  "9"  = "Multiple sequences present, further QC required",
  "10" = "Multiple sequences present, further QC required",
  "11" = "Multiple sequences present, further QC required",
  "12" = "Multiple sequences present, further QC required",
  "13" = "No sequence obtained",
  "14" = "Insufficient reads: arthropod sequence supported by fewer than 5 reads",
  "15" = "Non-arthropod sequence only",
  "16" = "Control mosquito detected",
  "17" = "Multiple sequences present with one dominant (5 - 49 reads); other sequences are supported by fewer than 5 reads",
  "18" = "Multiple sequences present, further QC required",
  "19" = "Other sequences present, same family as the dominant sequence (50 or more reads)",
  "20" = "Possible NUMT: the sequence has a stop codon, further QC required",
  "21" = "Other sequences present; a different family at under 10% of the dominant sequence's reads (50 or more reads)",
  "22" = "Other sequences present; likely NUMT alongside the dominant sequence (50 or more reads)")

# Decision as stored in the CSVs (YES is shown as PASS in the report and portal)
v3_decision <- function(category) {
  case_when(category %in% c(1:8, 17, 19, 21, 22) ~ "YES",
            category %in% c(9:12, 18, 20) ~ "ON_HOLD",   # 18 is ON_HOLD from version 3.1 (was merged into 17 in 3.0)
            category %in% 13:15 ~ "FAILED",
            category == 16 ~ "EXCLUDED",
            TRUE ~ "no_category")
}

# Plot colours, named so that a category missing from a batch does not shift the others
v3_cat_colours <- c("1" = "#ffea78", "2" = "#f7db43", "3" = "#f5d422", "4" = "#FFD700", "5" = "#e8c400",
                    "6" = "#cfb002", "7" = "#b89b00", "8" = "#826e01", "9" = "#5e5ef7", "10" = "#3535f0",
                    "11" = "#0000FF", "12" = "#0202a8", "17" = "#b7dfa0", "18" = "#5fae5f",
                    "19" = "#2e7d32", "20" = "#7b1fa2", "21" = "#1b5e20", "22" = "#66bb6a")
# ---- end of tranche 1 functions ----
