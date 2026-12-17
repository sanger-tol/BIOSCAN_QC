# Tests for the tranche 1 category rules (categories_v3.R). Takes seconds; run as a small job, not on the head node:
#   bsub -q normal -n 1 -M 2000 -R "select[mem>2000] rusage[mem=2000]" -o logs/test_v3.%J.out \
#     "module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1 && Rscript test_categories_v3.R"
# Prints PASS/FAIL per case and "ALL TESTS PASSED" at the end.

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "categories_v3.R"))

set.seed(1)
rand_seq <- function(n) paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "")
mutate_seq <- function(s, k) { x <- strsplit(s, "")[[1]]; i <- sample(seq_along(x), k)
  x[i] <- ifelse(x[i] == "A", "C", "A"); paste(x, collapse = "") }
base <- rand_seq(658)

# one row per sequence: pid, Contig_ID, assignment, reads, order, family, sequence
row <- function(pid, contig, assignment, reads, o = "Diptera", f = "Chironomidae", seq = base)
  data.frame(pid = pid, Contig_ID = as.character(contig), assignment = assignment, rep_count_primary = reads,
             o_primary = o, f_primary = f, sequence = seq, stringsAsFactors = FALSE)

# expected: one category (same everywhere), c(documented = tranche 1a, v3 = tranche 1b), or
# c(1a, 1b, 1b with QC_STEPS = infer15,release10); a missing third value = the 1b value
cs <- function(pid, expected, ...) {
  e <- if (length(expected) == 1) rep(expected, 3) else if (length(expected) == 2) c(expected, expected[2]) else expected
  list(pid, list(...), e)
}
far <- rand_seq(658)   # an unrelated sequence: far more than 2% from the primary
base2 <- rand_seq(658) # a second species (named Muscidae below), so it never lends its family to base sequences
cases <- list(
  cs("c1", 1,  row("c1", 1, "primary", 250)),
  cs("c2", 2,  row("c2", 1, "primary", 120)),
  cs("c3", 3,  row("c3", 1, "primary", 5)),                                          # exactly 5 reads is real
  cs("c4", 4,  row("c4", 1, "primary", 250), row("c4", 2, "secondary", 3, seq = mutate_seq(base, 4))),     # weak, 0.6%
  cs("c4f", 4, row("c4f", 1, "primary", 250), row("c4f", 2, "secondary", 3, "Hymenoptera", "Braconidae")), # family ignored: identical sequence
  cs("c5", 5,  row("c5", 1, "primary", 80),  row("c5", 2, "secondary", 4)),
  cs("c6", 6,  row("c6", 1, "primary", 250), row("c6", 2, "secondary", 2, seq = far)),                     # weak, far
  cs("c6s", 6, row("c6s", 1, "primary", 250), row("c6s", 2, "secondary", 2, seq = substr(base, 1, 200))),  # weak, too short to compare
  cs("c7", 7,  row("c7", 1, "primary", 80),  row("c7", 2, "secondary", 1, seq = far)),
  cs("c8", 8,  row("c8", 1, "primary", 250), row("c8", 2, "secondary", 30, seq = mutate_seq(base, 6))),    # about 0.9%
  cs("c8s", 8, row("c8s", 1, "primary", 250), row("c8s", 2, "secondary", 30, seq = substr(base, 60, 658))), # shorter, same where they overlap
  cs("c8f", 8, row("c8f", 1, "primary", 250), row("c8f", 2, "secondary", 30, f = "Empididae")),            # family ignored: identical sequence
  cs("c9", c(9, 19), row("c9", 1, "primary", 250), row("c9", 2, "secondary", 30, seq = mutate_seq(base, 30))),   # about 4.6%, same named family: 1b rule A -> 19
  cs("c9n", 9, row("c9n", 1, "primary", 250, f = "None"), row("c9n", 2, "secondary", 5, f = "None", seq = far)), # no names, 5 reads = real
  cs("c10", c(10, 19, 10), row("c10", 1, "primary", 80), row("c10", 2, "secondary", 6, seq = substr(base, 1, 300))),  # too short to compare; rule A -> 19; with infer15 the 15% cap needs a comparable distance -> 10
  cs("c11", c(12, 11), row("c11", 1, "primary", 40), row("c11", 2, "secondary", 10)),                      # 8 needs 50+ reads; 1a: any real secondary is 12
  cs("c12", 12, row("c12", 1, "primary", 40), row("c12", 2, "secondary", 10, seq = far)),           # same named family, 5-49 read main: rule A does not apply -> 12
  cs("c17", c(11, 17), row("c17", 1, "primary", 30), row("c17", 2, "secondary", 2)),                       # 1a: weak and within 2% is 11 (ON_HOLD)
  cs("c18", c(12, 17), row("c18", 1, "primary", 30), row("c18", 2, "secondary", 2, seq = far)),            # 1a: weak and far is 12 (ON_HOLD); 1b: 17 and 18 merged into 17
  cs("c11e", c(12, 11), row("c11e", 1, "primary", 49), row("c11e", 2, "secondary", 5)),                   # exactly 5 reads is real; 49 reads is low
  cs("c2e", 2,  row("c2e", 1, "primary", 50)),                                                             # exactly 50 reads is 2, not 3
  cs("cW8", 8,  row("cW8", 1, "primary", 250), row("cW8", 2, "secondary", 30, seq = mutate_seq(base, 6)),
                row("cW8", 3, "secondary", 2, seq = far)),                                                   # weak extras do not stop 8
  # rule A (1b): a far secondary passes only if both sequences carry the same mBRAVE family name
  cs("cA9", 9, row("cA9", 1, "primary", 250), row("cA9", 2, "secondary", 30, f = "Empididae", seq = mutate_seq(base, 30))),        # other family, named
  cs("cAn", c(9, 9, 19), row("cAn", 1, "primary", 250), row("cAn", 2, "secondary", 30, f = "None", seq = mutate_seq(base, 30))),            # secondary unnamed; infer15: named main within 5% is Chironomidae -> 19
  cs("cAm", c(9, 9, 19), row("cAm", 1, "primary", 250, f = "None"), row("cAm", 2, "secondary", 30, seq = mutate_seq(base, 30))),            # main unnamed; infer15 names it Chironomidae -> 19
  cs("cA12", 12, row("cA12", 1, "primary", 40), row("cA12", 2, "secondary", 10, f = "Sciaridae", seq = far)),                     # 5-49 main, other family
  cs("cAx", c(9, 9, 19), row("cAx", 1, "primary", 250), row("cAx", 2, "secondary", 30, seq = mutate_seq(base, 30)),
               row("cAx", 3, "secondary", 8, f = "Sciaridae", seq = far)),                                                         # one same-family, one other: held; release10: Sciaridae at 3% of reads -> 19
  # optional steps (QC_STEPS = infer15,release10)
  cs("cCap", c(9, 19, 9), row("cCap", 1, "primary", 250), row("cCap", 2, "secondary", 30, seq = mutate_seq(base, 130))),       # same family, about 20% apart: 15% cap holds it
  cs("cRel", c(9, 9, 19), row("cRel", 1, "primary", 250, f = "Muscidae", seq = base2),
                          row("cRel", 2, "secondary", 20, f = "Sciaridae", seq = mutate_seq(base2, 30))),                         # other family, 8% of reads: released
  cs("cRelP", c(9, 9, 19), row("cRelP", 1, "primary", 250, f = "Muscidae", seq = base2),
                 row("cRelP", 2, "secondary", 20, f = "Phoridae", seq = mutate_seq(base2, 30))),                                  # Phoridae: released (parasitoid list is R&D only since 6 Dec)
  cs("cRel11", 9, row("cRel11", 1, "primary", 250, f = "Muscidae", seq = base2),
                  row("cRel11", 2, "secondary", 28, f = "Sciaridae", seq = mutate_seq(base2, 30)))                                # 11% of reads: not released
)

all_rows <- do.call(rbind, unlist(lapply(cases, `[[`, 2), recursive = FALSE))
prim <- all_rows[all_rows$assignment == "primary", ]
real_rows <- all_rows[all_rows$rep_count_primary >= 5, ]
weak_rows <- all_rows[all_rows$rep_count_primary < 5, ]

main <- v3_main_info(prim)
real <- v3_distances(v3_others(real_rows, main))
weak <- v3_distances(v3_others(weak_rows, main))
input_for <- function(steps) {
  summ <- v3_summary(v3_rule_flags(real, main, steps), weak)
  main %>% dplyr::select(pid, main_reads) %>% left_join(summ, by = "pid")
}
configs <- list(list("documented", character(0), 1, "tranche 1a"),
                list("v3", character(0), 2, "tranche 1b"),
                list("v3", c("infer15", "release10"), 3, "tranche 1b + infer15,release10"))
ok <- TRUE
for (cf in configs) {
  r <- cf[[1]]
  res <- v3_assign(input_for(cf[[2]]), rules = r)
  cat(sprintf("--- rules: %s (%s)\n", r, cf[[4]]))
  for (k in cases) {
    want <- k[[3]][cf[[3]]]
    got <- res$category[res$pid == k[[1]]]
    pass <- length(got) == 1 && got == want
    ok <- ok && pass
    cat(sprintf("%-4s %-5s expected %2d, got %s\n", if (pass) "PASS" else "FAIL", k[[1]], want, paste(got, collapse = ",")))
  }
}
# the default comes from QC_RULES and is "documented"
Sys.unsetenv("QC_RULES"); stopifnot(v3_rules() == "documented")
Sys.setenv(QC_RULES = "v3"); stopifnot(v3_rules() == "v3"); Sys.unsetenv("QC_RULES")
# version 3.1 (16 Dec 2026): 18 is ON_HOLD again; new 21 and 22 are PASS
stopifnot(all(v3_decision(c(1:8, 17, 19, 21, 22)) == "YES"), all(v3_decision(c(9:12, 18, 20)) == "ON_HOLD"),
          all(v3_decision(13:15) == "FAILED"), v3_decision(16) == "EXCLUDED")
stopifnot(all(as.character(c(1:12, 17:22)) %in% names(v3_cat_colours)))
stopifnot(grepl("same family", v3_explanation_for("v3")["19"]), grepl("15%", v3_explanation_for("v3")["19"]),
          !grepl("family", v3_explanation_for("v3")["8"]),
          all(c("18", "21", "22") %in% names(v3_explanation_for("v3"))), all(c("18", "21", "22") %in% names(v3_portal_for("v3"))),
          !"19" %in% names(v3_explanation_for("documented")), !"19" %in% names(v3_portal_for("documented")),
          !any(c("18", "21", "22") %in% names(v3_portal_for("documented"))),
          "19" %in% names(v3_portal_for("v3")), identical(v3_portal_for("v3")["8"], v3_portal["8"]))
stopifnot(!any(c("17", "18") %in% names(v3_explanation_for("documented"))), "17" %in% names(v3_explanation_for("v3")))
# QC_STEPS: default none, unknown names refused
Sys.unsetenv("QC_STEPS"); stopifnot(length(v3_steps()) == 0)
Sys.setenv(QC_STEPS = "infer15, release10"); stopifnot(identical(v3_steps(), c("infer15", "release10")))
Sys.setenv(QC_STEPS = "bogus"); stopifnot(inherits(try(v3_steps(), silent = TRUE), "try-error")); Sys.unsetenv("QC_STEPS")
Sys.setenv(QC_STEPS = "infer15,release10,bip"); stopifnot(identical(v3_steps(), c("infer15", "release10", "bip"))); Sys.unsetenv("QC_STEPS")

# ---- tranche 2 (bip) ----
check <- function(name, cond) {
  cat(sprintf("%-4s %s\n", if (isTRUE(cond)) "PASS" else "FAIL", name))
  ok <<- ok && isTRUE(cond)
}
codons <- setdiff(apply(expand.grid(c("A", "C", "G", "T"), c("A", "C", "G", "T"), c("A", "C", "G", "T")), 1, paste, collapse = ""),
                  c("TAA", "TAG"))
stop_free_seq <- function(n_codons = 219) paste0(paste(sample(codons, n_codons, replace = TRUE), collapse = ""), "A")
stop_all <- substr(paste(rep("TTAACTAATTAA", 60), collapse = ""), 1, 658)   # a stop codon in all six frames
sf1 <- stop_free_seq(); sf2 <- stop_free_seq(); sf3 <- stop_free_seq(); sf640 <- stop_free_seq(213)
check("v3_stop_free: codons without TAA/TAG -> TRUE", identical(v3_stop_free(c(sf1, sf640)), c(TRUE, TRUE)))
check("v3_stop_free: TTAACTAATTAA repeat -> FALSE", identical(v3_stop_free(stop_all), FALSE))
check("v3_stop_free: N codons are not stops", isTRUE(v3_stop_free(paste0(substr(sf1, 1, 300), "N", substr(sf1, 302, 658)))))

# far secondary that is a possible NUMT does not count with bip; a stop-free other family at 12% still does
bip_rows <- rbind(
  row("bN", 1, "primary", 250, seq = sf1), row("bN", 2, "secondary", 30, f = "None", seq = stop_all),
  row("bS", 1, "primary", 250, seq = sf1), row("bS", 2, "secondary", 30, f = "Sciaridae", seq = sf2))
bm <- v3_main_info(bip_rows[bip_rows$assignment == "primary", ])
br <- v3_distances(v3_others(bip_rows, bm))
for (st in list(c("infer15", "release10"), c("infer15", "release10", "bip"))) {
  res <- v3_assign(bm %>% dplyr::select(pid, main_reads) %>% left_join(v3_summary(v3_rule_flags(br, bm, st), br[0, ]), by = "pid"), "v3")
  bip <- "bip" %in% st
  check(sprintf("bN: unnamed NUMT-like far secondary -> %d (%s)", if (bip) 19 else 9, if (bip) "bip" else "no bip"),
        res$category[res$pid == "bN"] == if (bip) 19 else 9)
  check(sprintf("bS: stop-free Sciaridae at 12%% -> 9 (%s)", if (bip) "bip" else "no bip"), res$category[res$pid == "bS"] == 9)
  if (bip) check("bN: reason_19 is possible NUMT", res$reason_19[res$pid == "bN"] == "possible NUMT")
}
# category 20 only under v3
one <- data.frame(pid = "n1", main_reads = 250, n_real_secondaries = 0L, n_weak_sequences = 0L, real_all_within_2pct = NA,
                  real_all_within_2pct_or_family = NA, weak_all_within_2pct = NA, main_possible_numt = TRUE)
check("category 20 under v3", v3_assign(one, "v3")$category == 20)
check("no category 20 under documented (1a)", v3_assign(one, "documented")$category == 1)
check("decision 20 is ON_HOLD; 20 has a colour and portal text",
      v3_decision(20) == "ON_HOLD" && "20" %in% names(v3_cat_colours) && "20" %in% names(v3_portal_for("v3")) &&
        !"20" %in% names(v3_explanation_for("documented")))

# v3_bip_step: replacement order, category 20, corrections only for 5+ reads, step 2.4 undone
brow <- function(pid, contig, assignment, reads, f = "Chironomidae", seq, otu = "BOLD:AAA0001", p = "Arthropoda")
  data.frame(pid = pid, Contig_ID = as.character(contig), assignment = assignment, rep_count_primary = reads,
             p_primary = p, o_primary = "Diptera", f_primary = f, otu_primary = otu, sequence = seq,
             seq_length = nchar(seq), stringsAsFactors = FALSE)
weak_cor <- sf3; weak_orig <- paste0(substr(sf3, 1, 100), substr(sf3, 102, 658))   # BIP put a base back at 101
d <- rbind(
  brow("b1", 1, "primary", 250, seq = stop_all), brow("b1", 2, "secondary", 30, seq = sf2),            # same family: chosen
  brow("b1", 3, "secondary", 40, f = "Muscidae", seq = sf3),                                           # other family: not
  brow("b2", 1, "primary", 250, seq = stop_all), brow("b2", 2, "secondary", 30, f = "Muscidae", seq = sf2),  # none -> 20
  brow("b3", 1, "primary", 250, f = "None", seq = stop_all),
  brow("b3", 2, "secondary", 100, f = "Sciaridae", seq = sf640),                                       # 640 bp, 100 reads: chosen
  brow("b3", 3, "secondary", 20, f = "Muscidae", seq = sf2),                                           # 658 bp, 20 reads
  brow("b9", 1, "primary", 250, seq = stop_all), brow("b9", 2, "secondary", 145, seq = sf640),         # most reads wins
  brow("b9", 3, "secondary", 7, seq = sf2),
  brow("b10", 1, "primary", 250, seq = stop_all), brow("b10", 2, "secondary", 30, seq = sf640),       # same reads:
  brow("b10", 3, "secondary", 30, seq = sf2),                                                          # 658 bp wins
  brow("b4", 1, "primary", 250, seq = sf1), brow("b4", 2, "secondary", 3, seq = weak_cor),             # weak corrected
  brow("b5", 1, "primary", 250, seq = stop_all), brow("b5", 2, "secondary", 4, seq = sf2),             # 4 reads: not used
  brow("b6", 1, "primary", 250, seq = stop_all), brow("b6", 2, "secondary", 30, seq = sf2, otu = "chimera_1"),  # chimera
  brow("b7", 1, "secondary", 80, f = "None", seq = sf1), brow("b7", 2, "primary", 60, seq = sf2),       # 2.4: old main back
  brow("b8", 1, "secondary", 80, f = "None", seq = stop_all), brow("b8", 2, "primary", 60, seq = sf2))  # 2.4: stays
bc <- data.frame(pid = "b4", contig_id = "2", status = "corrected", original_sequence = weak_orig,
                 corrected_sequence = weak_cor, stringsAsFactors = FALSE)
old24 <- data.frame(pid = c("b7", "b8"), Contig_ID = c("1", "1"), stringsAsFactors = FALSE)
r <- v3_bip_step(d, bc, old24)
main_of <- function(p) r$df$Contig_ID[r$df$pid == p & r$df$assignment == "primary"]
check("b1: same-family stop-free secondary replaces the main", identical(main_of("b1"), "2"))
check("b2: no same-family candidate -> category 20 list", "b2" %in% r$possible_numt && identical(main_of("b2"), "1"))
check("b3: unnamed main, most reads wins (any named family)", identical(main_of("b3"), "2"))
check("b9: 145-read candidate beats a 7-read one closer to 658 bp", identical(main_of("b9"), "2"))
check("b10: equal reads, length closest to 658 bp wins", identical(main_of("b10"), "3"))
check("b4: stop-free main untouched; weak corrected sequence reverted to original",
      identical(main_of("b4"), "1") && r$df$sequence[r$df$pid == "b4" & r$df$Contig_ID == "2"] == weak_orig)
check("b5: 4-read candidate not used -> 20", "b5" %in% r$possible_numt)
check("b6: chimera not used -> 20", "b6" %in% r$possible_numt)
check("b7: step 2.4 undone (stop-free, family inferred)", identical(main_of("b7"), "1") && !"b7" %in% r$old24$pid)
check("b8: step 2.4 kept (old main has stop codons)", identical(main_of("b8"), "2") && "b8" %in% r$old24$pid)
check("one primary per specimen", all(table(r$df$pid[r$df$assignment == "primary"]) == 1))
check("replaced list: b1, b3, b7, b9, b10", setequal(r$replaced$pid, c("b1", "b3", "b7", "b9", "b10")))
check("possible NUMT list: b2, b5, b6", setequal(r$possible_numt, c("b2", "b5", "b6")))
d_bad <- d; d_bad$sequence[d_bad$pid == "b4" & d_bad$Contig_ID == "2"] <- weak_orig
check("stops if the data are not the BIP-corrected copy", inherits(try(v3_bip_step(d_bad, bc, old24), silent = TRUE), "try-error"))

# ---- full rerun (part 2): split steps, option columns, released/held, BOLD upload ----
Sys.setenv(QC_STEPS = "infer5,cap15,release10,bip"); check("QC_STEPS accepts infer5 and cap15", identical(v3_steps(), c("infer5", "cap15", "release10", "bip"))); Sys.unsetenv("QC_STEPS")
r_old <- v3_assign(input_for(c("infer15", "release10")), "v3")
r_new <- v3_assign(input_for(c("infer5", "cap15", "release10")), "v3")
check("infer15 = infer5 + cap15 (same categories on all 31 cases)", identical(r_old$category, r_new$category))
r_nocap <- v3_assign(input_for(c("infer5", "release10")), "v3")
check("cCap: same family about 20% apart -> 19 without the cap", r_nocap$category[r_nocap$pid == "cCap"] == 19)
check("cCap: -> 9 with the cap", r_new$category[r_new$pid == "cCap"] == 9)
opt <- v3_option_categories(main %>% dplyr::select(pid, main_reads), real, weak, main)
exp_doc <- sapply(cases, function(k) k[[3]][1]); exp_b <- sapply(cases, function(k) k[[3]][2]); names(exp_doc) <- names(exp_b) <- sapply(cases, `[[`, 1)
check("option column category_documented = the 1a expectations", all(opt$category_documented == exp_doc[opt$pid]))
check("option column category_A = the 1b expectations", all(opt$category_A == exp_b[opt$pid]))
check("option column category_A_infer_cap = infer15 run", all(opt$category_A_infer_cap ==
      v3_assign(input_for(c("infer15")), "v3")$category[match(opt$pid, main$pid)]))
check("option column category_release = infer5 + release10 run", all(opt$category_release == r_nocap$category[match(opt$pid, main$pid)]))
o1 <- data.frame(category_documented = c(12, 9, 1, 1, 9), category_A = c(17, 19, 1, 1, 9), category_A_infer = c(17, 19, 1, 1, 9),
                 category_A_infer_cap = c(17, 9, 1, 1, 9), category_release = c(17, 19, 1, 1, 19), category_numt = c(17, 19, 1, 1, 19))
rh <- v3_released_held(o1, c(17, 19, 20, 1, 19))
check("released_by: 12 -> 17 is step 1b", rh$released_by[1] == unname(v3_step_labels["category_A"]))
check("held_by: PASS -> 20 is the stop-codon main", grepl("category 20", rh$held_by[3]))
check("unchanged PASS: no released_by / held_by", rh$released_by[4] == "" && rh$held_by[4] == "")
check("released_by: 9 -> 19 by the release rule is step 1d", rh$released_by[5] == unname(v3_step_labels["category_release"]))
check("cap15_would_hold flags 19 -> 9 under the cap", identical(rh$cap15_would_hold, c(FALSE, TRUE, FALSE, FALSE, FALSE)))
bu <- v3_bold_upload(c("HIRW_008_H11", "TOL-BGKU-030_E8", "BGEP_001_A1", "BSN_183_A_E7", "CONTROL_POS_X_001_G12", "EDTA_PLATE_B8",
                       "NBGW_120_C1_batch39_50nL", "FRBX_025_rpt_E10", "HIRW_008_H12"),
                     c("YES", "YES", "YES", "YES", "YES", "YES", "YES", "YES", "ON_HOLD"),
                     c("", "", "", "", "", "", "batch39_50nL", "rpt", ""))
check("bold_upload: normal PASS yes; BGE, TOL-, BSN, control, EDTA, test run no; rpt yes; ON_HOLD no",
      identical(bu$bold_upload, c("yes", "no", "no", "no", "no", "no", "no", "yes", "no")))
check("option column category_no_release = infer5 + bip run (no release rule)",
      all(opt$category_no_release == v3_assign(input_for(c("infer5", "bip")), "v3")$category[match(opt$pid, main$pid)]))
check("cRelP: 19 with the release rule, 9 with neither the release rule nor bip",
      opt$category_release[opt$pid == "cRelP"] == 19 && opt$category_A_infer[opt$pid == "cRelP"] == 9)
r_pp <- v3_assign(input_for(c("infer5", "release10", "parapred10")), "v3")
check("parapred10 (R&D option): Phoridae pair not released -> 9", r_pp$category[r_pp$pid == "cRelP"] == 9)
check("option column category_release_parapred = the old exclusion", opt$category_release_parapred[opt$pid == "cRelP"] == 9 &&
      opt$category_release[opt$pid == "cRelP"] == 19)
fl <- v3_rule_flags(real, main, c("infer5", "release10"))
check("parapred_pair label on the Phoridae secondary", isTRUE(fl$parapred_pair[fl$pid == "cRelP"][1]))

# ---- version 3.1 (16 Dec 2026): quarter18, split19, release_inferred, cap15 official, tie-break ----
V31 <- c("infer5", "cap15", "release10", "release_inferred", "quarter18", "split19")
Sys.setenv(QC_STEPS = paste(c(V31, "bip"), collapse = ",")); check("QC_STEPS accepts the version 3.1 steps", length(v3_steps()) == 7); Sys.unsetenv("QC_STEPS")
base3 <- rand_seq(658)   # a third species, named Sciaridae (gives its family to near sequences)
v31_rows <- rbind(
  row("qRef", 1, "primary", 250, f = "Sciaridae", seq = base3),                                      # named Sciaridae main
  row("qO", 1, "primary", 20), row("qO", 2, "secondary", 4, f = "Sciaridae", seq = far),              # other family, 20% -> 17
  row("qH", 1, "primary", 12), row("qH", 2, "secondary", 3, f = "Sciaridae", seq = far),              # other family, exactly 25% -> 18
  row("qS", 1, "primary", 12), row("qS", 2, "secondary", 4, seq = mutate_seq(base, 30)),              # same family 4.6%, 33% -> 17
  row("qW", 1, "primary", 12), row("qW", 2, "secondary", 4, f = "Sciaridae", seq = mutate_seq(base, 4)),  # within 2% -> 17
  row("qU", 1, "primary", 12), row("qU", 2, "secondary", 4, f = "None", seq = rand_seq(658)),          # unnamed, no near main -> 18
  row("qI", 1, "primary", 12), row("qI", 2, "secondary", 4, f = "None", seq = mutate_seq(base, 30)),  # unnamed, inferred Chironomidae -> 17
  row("qT", 1, "primary", 12), row("qT", 2, "secondary", 3, seq = mutate_seq(base, 3)),               # tie of strongest weak:
  row("qT", 3, "secondary", 3, f = "Sciaridae", seq = far),                                          #   lowest contig (within 2%) -> 17
  row("s19", 1, "primary", 250), row("s19", 2, "secondary", 30, seq = mutate_seq(base, 30)),          # same family only -> 19
  row("s21", 1, "primary", 250), row("s21", 2, "secondary", 30, seq = mutate_seq(base, 30)),
  row("s21", 3, "secondary", 8, f = "Sciaridae", seq = far),                                          # + other family 3% -> 21
  row("sCap", 1, "primary", 250), row("sCap", 2, "secondary", 30, seq = mutate_seq(base, 130)),       # same family 20% -> 9 (cap15)
  row("rI", 1, "primary", 250, f = "Muscidae", seq = base2),
  row("rI", 2, "secondary", 20, f = "None", seq = mutate_seq(base3, 10)))                             # unnamed, inferred Sciaridae, 8% -> 21
v31_main <- v3_main_info(v31_rows[v31_rows$assignment == "primary", ])
v31_real <- v3_distances(v3_others(v31_rows[v31_rows$rep_count_primary >= 5, ], v31_main))
v31_weak <- v3_distances(v3_others(v31_rows[v31_rows$rep_count_primary < 5, ], v31_main))
v31_cat <- function(steps) {
  sm <- v3_summary(v3_rule_flags(v31_real, v31_main, steps), v31_weak, v31_main, steps)
  v3_assign(v31_main %>% dplyr::select(pid, main_reads) %>% left_join(sm, by = "pid"), "v3")
}
r31 <- v31_cat(V31); g <- function(r, p) r$category[r$pid == p]
check("qO: other family, 20% of reads -> 17", g(r31, "qO") == 17)
check("qH: other family, exactly a quarter -> 18 (ON_HOLD)", g(r31, "qH") == 18 && v3_decision(18) == "ON_HOLD")
check("qS: same family, a third of the reads -> 17", g(r31, "qS") == 17)
check("qW: within 2% (any family) -> 17", g(r31, "qW") == 17)
check("qU: unnamed even after inference, a third -> 18", g(r31, "qU") == 18)
check("qI: unnamed, inferred same family -> 17", g(r31, "qI") == 17)
check("qT: equal reads, lowest contig (within 2%) is the strongest -> 17", g(r31, "qT") == 17)
check("s19: same family only -> 19", g(r31, "s19") == 19)
check("s21: same family + other family under 10% -> 21", g(r31, "s21") == 21)
check("sCap: same family 20% apart -> 9 (15% cap)", g(r31, "sCap") == 9)
check("rI: other family by inference, 8% -> 21 with release_inferred", g(r31, "rI") == 21)
r_noinf <- v31_cat(setdiff(V31, "release_inferred"))
check("rI: -> 9 without release_inferred (mBRAVE names only)", g(r_noinf, "rI") == 9)
r_nosteps <- v31_cat(c("infer5", "cap15", "release10"))
check("without quarter18/split19: qH and qU 17, s21 19 (version 3.0 behaviour)",
      g(r_nosteps, "qH") == 17 && g(r_nosteps, "qU") == 17 && g(r_nosteps, "s21") == 19)
sm31 <- v3_summary(v3_rule_flags(v31_real, v31_main, V31), v31_weak, v31_main, V31)
check("weak18 columns: qH share 0.25, other family or unnamed", sm31$weak18_share[sm31$pid == "qH"] == 0.25 &&
      sm31$weak18_kind[sm31$pid == "qH"] == "other family or unnamed")
check("main_otu column in v3_main_info", "main_otu" %in% names(v3_main_info(d[d$assignment == "primary", ])))
# split19 with bip: a possible NUMT only -> 22; NUMT + other family under 10% -> 21
n_rows <- rbind(row("n22", 1, "primary", 250, seq = sf1), row("n22", 2, "secondary", 30, f = "None", seq = stop_all),
                row("n21", 1, "primary", 250, seq = sf1), row("n21", 2, "secondary", 30, f = "None", seq = stop_all),
                row("n21", 3, "secondary", 8, f = "Sciaridae", seq = sf2))
nm <- v3_main_info(n_rows[n_rows$assignment == "primary", ]); nr <- v3_distances(v3_others(n_rows, nm))
st <- c(V31, "bip")
nres <- v3_assign(nm %>% dplyr::select(pid, main_reads) %>% left_join(v3_summary(v3_rule_flags(nr, nm, st), nr[0, ], nm, st), by = "pid"), "v3")
check("n22: possible NUMT only -> 22", nres$category[nres$pid == "n22"] == 22)
check("n21: possible NUMT + other family under 10% -> 21 (riskiest reason)", nres$category[nres$pid == "n21"] == 21)
check("21 and 22 are PASS", all(v3_decision(c(21, 22)) == "YES"))
# tie-break in the BIP replacement: equal reads, length and Ns -> lowest contig number
dt <- rbind(brow("t1", 1, "primary", 250, seq = stop_all), brow("t1", 5, "secondary", 30, seq = sf2),
            brow("t1", 3, "secondary", 30, seq = stop_free_seq()))
rt <- v3_bip_step(dt, bc[0, ], old24[0, ])
check("full tie in the BIP replacement -> lowest contig (3)", identical(rt$df$Contig_ID[rt$df$pid == "t1" & rt$df$assignment == "primary"], "3"))
rt2 <- v3_bip_step(dt[c(1, 3, 2), ], bc[0, ], old24[0, ])
check("same result whatever the row order", identical(rt2$df$Contig_ID[rt2$df$pid == "t1" & rt2$df$assignment == "primary"], "3"))
cat(if (ok) "ALL TESTS PASSED\n" else "SOME TESTS FAILED\n")
if (!ok) quit(status = 1)
