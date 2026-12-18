"""
Tranche 1 of QC version 3.0: category fixes (QCBioscan_rerun.Rmd, branch tranche1-fixes off dev).

    python3 apply_tranche1.py QCBioscan_rerun.Rmd --check          # only checks that every edit matches
    python3 apply_tranche1.py QCBioscan_rerun.Rmd                  # edits the file in place
    python3 apply_tranche1.py QCBioscan_rerun.Rmd out.Rmd          # writes a patched copy

Needs categories_v3.R in the same folder as this script (its functions are inserted into the Rmd).
Every edit must match the stated number of times or NOTHING is written. No stop-codon step, no categories 19/20.
See docs/changes/tranche1_category_fixes.md for what each edit does and why.
"""
import os
import re
import sys

args = [a for a in sys.argv[1:] if not a.startswith("--")]
check_only = "--check" in sys.argv
src = args[0]
dst = args[1] if len(args) > 1 else src
t = open(src).read()
if "version 3.0, tranche 1" in t:
    sys.exit("Already patched (tranche 1): nothing to do.")
funcs = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "categories_v3.R")).read().rstrip("\n")
cm_funcs = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "control_mosquito.R")).read().rstrip("\n")
problems = []


def flex(old):
    """Pattern for an exact block of lines, allowing trailing spaces at line ends (the Rmd has some)."""
    return "[ \t]*\n".join(re.escape(x.rstrip()) for x in old.split("\n"))


def sub(name, pattern, new, count=1, regex=False, optional=False):
    global t
    pat = re.compile(pattern if regex else flex(pattern), re.S | re.M)
    n = len(pat.findall(t))
    if n == 0 and optional:
        print(f"  [skip] {name}: not found (optional)")
        return
    if n != count:
        problems.append(f"{name}: expected {count} match(es), found {n}")
        return
    t = pat.sub(lambda m: new, t)
    print(f"  [ok]   {name}")


# ---------------------------------------------------------------------------------------------------------------
# 1. Record specimens dropped by the UMI merge (optional: only used for the reason column)
sub("UMI merge: record dropped specimens",
    'qc_AM <- merge(qc_AM, (umi_plates %>% dplyr::select(pid, UMI.Plate.ID, Forward.UMI.Label, Reverse.UMI.Label, Well.Coordinate)), by = "pid")',
    'v3_pids_before_umi <- unique(qc_AM$pid)  # version 3.0, tranche 1: record specimens dropped by this merge\n'
    'qc_AM <- merge(qc_AM, (umi_plates %>% dplyr::select(pid, UMI.Plate.ID, Forward.UMI.Label, Reverse.UMI.Label, Well.Coordinate)), by = "pid")\n'
    'v3_removed_no_umi <- setdiff(v3_pids_before_umi, unique(qc_AM$pid))',
    optional=True)

# 2. Step 2.4 (no-taxonomy main sequence). Before: arrange(-distance) picked the MOST different secondary, although the
#    comment says "find the most similar sequence". Also only secondaries with 5 or more reads may replace the main.
sub("2.4: candidates need 5 or more reads",
    """most_similar_sequences <- no_tax_samples %>%
  filter(Contig_ID != 1) %>%""",
    """most_similar_sequences <- no_tax_samples %>%
  filter(Contig_ID != 1) %>%
  filter(as.numeric(rep_count_primary) >= 5) %>%  # version 3.0, tranche 1: a replacement main needs 5 or more reads""")
sub("2.4: most similar, not most different",
    "group_by(pid) %>% arrange(-distance) %>%",
    "group_by(pid) %>% arrange(distance) %>%  # version 3.0, tranche 1 fix: was arrange(-distance) = MOST different")

# 3. Step 2.4 replacement. Before: filter(!(pid %in% keep_no_tax)) compared pid with a whole table and removed nothing,
#    so these specimens kept two primary rows and the new main also stayed as a secondary.
sub("2.4: replace the main sequence properly",
    """keep_no_tax <- most_similar_sequences %>% filter(assignment == "secondary") %>% dplyr::select(-distance)
keep_no_tax$assignment <- "primary"
qc_tsv_no_cont <- qc_tsv_no_cont %>% filter(!(pid %in% keep_no_tax))
qc_tsv_no_cont <- rbind(qc_tsv_no_cont, keep_no_tax)""",
    """keep_no_tax <- most_similar_sequences %>% filter(assignment == "secondary") %>% dplyr::select(-distance)
# Version 3.0, tranche 1 fix: the previous code (filter(!(pid %in% keep_no_tax)) then rbind) removed nothing, so these
# specimens had two primary rows and the new main sequence was also still a secondary. Now the chosen secondary
# becomes the main sequence and the old (no-taxonomy) main sequence is kept as a secondary sequence.
v3_no_tax_old_main <- qc_tsv_no_cont %>% filter(pid %in% keep_no_tax$pid & assignment == "primary") %>%
  transmute(pid, Contig_ID = as.character(Contig_ID))
qc_tsv_no_cont <- qc_tsv_no_cont %>%
  mutate(assignment = case_when(
    paste(pid, Contig_ID) %in% paste(keep_no_tax$pid, keep_no_tax$Contig_ID) ~ "primary",
    pid %in% keep_no_tax$pid & assignment == "primary" ~ "secondary",
    TRUE ~ assignment))""")

# 4. Step 2.5 (non-arthropod main sequence). Before: the replacement matched the chosen secondary by OTU, so two
#    secondaries with the same OTU both became primary. Match by contig. Record wells with only non-arthropods (15).
sub("2.5: replace by contig, record category 15",
    """for(i in seq_len(nrow(qc_tsv_no_arth_prim))) {
  row <- qc_tsv_no_arth_prim[i, ]
  qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>%
    mutate(assignment = if_else(pid == row$pid & otu_primary == row$otu_primary, "primary", assignment))
}""",
    """# Version 3.0, tranche 1 fix: match the chosen secondary by its contig (matching by OTU made two primaries when
# two secondaries shared an OTU)
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>%
  mutate(assignment = if_else(paste(pid, Contig_ID) %in% paste(qc_tsv_no_arth_prim$pid, qc_tsv_no_arth_prim$Contig_ID),
                              "primary", assignment))
removed_non_arthropod <- setdiff(unique(non_arth_primary_samples$pid), unique(qc_tsv_no_arth_prim$pid))  # category 15""")

# 5. Step 2.6 (control mosquito). Before: every well with a mosquito sequence was rebuilt from ONE row, so all other
#    secondaries were not kept and the well could look like a single sequence (1-3).
sub("2.6: keep mosquito wells and record mosquito reads",
    """samples_to_rewrite <- anopheles_samples_all %>% filter(!(pid %in% anopheles_samples_to_remove)) %>%
  filter(otu_primary != "BOLD:AAA3436") %>%
  group_by(pid) %>% arrange(-rep_count_primary) %>% slice_head(n = 1)
samples_to_rewrite$assignment <- "primary"
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% filter(!(pid %in% anopheles_pids))
qc_tsv_arthropod_primary <- rbind(qc_tsv_arthropod_primary, samples_to_rewrite)
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% filter(otu_primary != "BOLD:AAA3436")""",
    """# Version 3.0, tranche 1 (changed 24 Nov 2026). The previous code rebuilt every well with a mosquito sequence from
# ONE row (its strongest other sequence), so all other secondaries in those wells were not kept, and wells with a
# mosquito main sequence outside CAMP plates did not keep their main row. Every well with mosquito reads is now recorded
# (mosquito_reads), on every plate. What happens next depends on the rule set (QC_RULES):
#   documented (tranche 1a): the control-mosquito rows are removed on every plate and the rest of the well is kept;
#     where the mosquito was the main sequence, the strongest remaining sequence becomes the main sequence. A well
#     is EXCLUDED (category 16) only if the mosquito had 5 or more reads and no other arthropod sequence has 5 or
#     more reads.
#   v3 (10 Dec 2026, replacing the 27 Nov 2026 review): handled exactly as documented above. The 27 Nov rule kept the
#     mosquito as an ordinary sequence (EXCLUDED only with 200 or more reads), so in 3 CAMP wells the control mosquito
#     (126-189 reads) became the barcode and the insect (6-8 reads) was released by the 10% rule; photos showed a
#     non-mosquito insect in each well. The control mosquito can never be the main sequence.
# The control mosquito is recognised by its BIN (BOLD:AAA3436) or, since mBRAVE does not always give it that BIN
# (EXCLUDED, chimera or OTU labels in 8 PASS wells of the full rerun), by its sequence: a Culicidae sequence at least
# 99% identical to the control reference over an overlap of 500 or more bases (control-like main sequences 99.25-100%,
# all other mosquito main sequences 80-90% in the full rerun). The control-mosquito sequences are flagged and ignored
# for the categories (as the February 2026 rerun and the documented rules did); every one of them is kept in
# control_mosquito_<batch>.csv (one row per sequence, like wolbachia_<batch>.csv, with how it was matched, its identity
# to the control and what happened to the well).
# Version 3.2 (17 Dec 2026, after a photo review of every v3.1 PASS well with control mosquito reads): the control
# mosquito is a spiked specimen and must never pass. (1) It is also recognised by the mBRAVE name Anopheles gambiae
# (s.s. or s.l.) and, for genus Anopheles, by 93% or more identity to the control (v3_control_match). (2) Its reads are
# the total over all its sequences in the well. (3) With 200 or more control mosquito reads the whole well is EXCLUDED
# (category 16), even with other insect DNA: at 200+ reads the photos showed only the spiked mosquito, the mosquito
# with another insect, or mosquito parts, never a clean insect; below 200 reads they never showed the mosquito.
qc_rules <- Sys.getenv("QC_RULES", "documented")
if (!qc_rules %in% c("documented", "v3")) stop("QC_RULES must be 'documented' or 'v3', not '", qc_rules, "'")
""" + cm_funcs + """
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% ungroup()
qc_tsv_arthropod_primary$control_match <- v3_control_match(  # version 3.2: BIN, A. gambiae name, 99% Culicidae, 93% Anopheles
  qc_tsv_arthropod_primary$otu_primary, qc_tsv_arthropod_primary$f_primary, qc_tsv_arthropod_primary$g_primary,
  qc_tsv_arthropod_primary$s_primary, qc_tsv_arthropod_primary$sequence)
control_mosquito_rows <- qc_tsv_arthropod_primary %>% filter(!is.na(control_match))
control_mosquito_rows$identity_to_control <- round(v3_control_identity(control_mosquito_rows$sequence), 2)
mosquito_wells <- qc_tsv_arthropod_primary %>% filter(!is.na(control_match)) %>%
  group_by(pid) %>%
  summarise(mosquito_reads = sum(as.numeric(rep_count_primary)),  # version 3.2: total over all its sequences
            mosquito_largest_sequence = max(as.numeric(rep_count_primary)), mosquito_is_primary = any(assignment == "primary"),
            mosquito_matched_by = paste(sort(unique(control_match)), collapse = "; "),
            mosquito_otu = paste(sort(unique(otu_primary)), collapse = "; "), .groups = "drop")
other_arthropod_max <- qc_tsv_arthropod_primary %>% filter(is.na(control_match) & p_primary == "Arthropoda") %>%
  group_by(pid) %>% summarise(other_max = max(as.numeric(rep_count_primary)), .groups = "drop")
{
  removed_mosquito_200 <- mosquito_wells %>% filter(mosquito_reads >= v3_control_spike_reads) %>% pull(pid) %>% unique()
  removed_mosquito <- mosquito_wells %>% left_join(other_arthropod_max, by = "pid") %>%
    filter(v3_mosquito_excluded(mosquito_reads, other_max)) %>%
    pull(pid) %>% unique()
  qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% filter(!(pid %in% removed_mosquito))  # category 16
  mosquito_lost_main <- qc_tsv_arthropod_primary %>% filter(!is.na(control_match) & assignment == "primary") %>%
    pull(pid) %>% unique()
  qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% filter(is.na(control_match))
  # wells left with nothing once the mosquito rows (fewer than 5 reads) are removed: category 14, not "no reason"
  mosquito_only_low <- setdiff(mosquito_wells$pid, c(removed_mosquito, unique(qc_tsv_arthropod_primary$pid)))
  mosquito_new_main <- qc_tsv_arthropod_primary %>% filter(pid %in% mosquito_lost_main) %>%
    group_by(pid) %>% slice_max(as.numeric(rep_count_primary), n = 1, with_ties = FALSE) %>% ungroup() %>%
    dplyr::select(pid, Contig_ID)
  qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>%
    mutate(assignment = ifelse(paste(pid, Contig_ID) %in% paste(mosquito_new_main$pid, mosquito_new_main$Contig_ID),
                               "primary", assignment))
}
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% dplyr::select(-control_match)
v3_cm_outcome <- mosquito_wells %>%
  dplyr::transmute(pid, well_outcome = dplyr::case_when(
    pid %in% removed_mosquito_200 ~ "EXCLUDED (16): 200 or more control mosquito reads (spiked specimen in the well)",
    pid %in% removed_mosquito ~ "EXCLUDED (16): no other arthropod sequence with 5 or more reads",
    pid %in% get0("mosquito_only_low", ifnotfound = character(0)) ~ "FAILED (14): only mosquito reads under 5",
    mosquito_is_primary ~ "control mosquito ignored; strongest other arthropod sequence is the main sequence",
    TRUE ~ "control mosquito secondary ignored for the category"))
write.csv(control_mosquito_rows %>% dplyr::rename(matched_by = control_match) %>%
            dplyr::left_join(v3_cm_outcome, by = "pid") %>% dplyr::arrange(pid, as.numeric(Contig_ID)),
          file = paste0(output_path, "control_mosquito_", batch_no, ".csv"), row.names = FALSE)
cat(paste0("Control mosquito matched without BIN BOLD:AAA3436 (name or sequence): ",
           sum(!grepl("BIN", mosquito_wells$mosquito_matched_by)), " wells\\n"))
cat(paste0("QC rules: ", qc_rules, ". Wells with control mosquito reads (all plates): ", nrow(mosquito_wells),
           "; excluded as mosquito wells (category 16): ", length(removed_mosquito),
           " (of which ", length(removed_mosquito_200), " with 200 or more control mosquito reads)",
           "; kept and categorised as usual: ", nrow(mosquito_wells) - length(removed_mosquito), "\\n"))""")

# 6. Step 2.7: sequences with fewer than 5 reads are recorded as weak sequences, not deleted.
sub("2.7: record weak sequences",
    """# Exclude everything that is less than 5 reads
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% filter(rep_count_primary >= 5)""",
    """# Sequences with fewer than 5 reads (version 3.0, tranche 1). They used to be deleted here, so categories 1-3
# ("no secondary sequence") and 4-7 ("secondary sequences with 5 or fewer reads") could not be told apart.
# Now a main sequence needs 5 or more reads (otherwise category 14, FAILED); other sequences with fewer than 5 reads
# are kept aside as weak sequences (weak_sequences, written to other_sequences_<batch>.csv) and used for categories
# 1-7, 17 and 18. A sequence with exactly 5 reads is a real sequence.
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% ungroup() %>% mutate(rep_count_primary = as.numeric(rep_count_primary))
removed_no_main <- setdiff(unique(qc_tsv_arthropod_primary$pid),
                           qc_tsv_arthropod_primary %>% filter(assignment == "primary") %>% pull(pid))
removed_low_main <- qc_tsv_arthropod_primary %>% filter(assignment == "primary" & rep_count_primary < 5) %>% pull(pid) %>% unique()
weak_sequences <- qc_tsv_arthropod_primary %>%
  filter(assignment == "secondary" & rep_count_primary < 5 & !(pid %in% c(removed_low_main, removed_no_main)))
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>%
  filter(rep_count_primary >= 5 & !(pid %in% c(removed_low_main, removed_no_main)))
cat(paste0("Main sequence with fewer than 5 reads (category 14): ", length(removed_low_main), " specimens",
           "\\nWeak sequences (fewer than 5 reads) recorded: ", nrow(weak_sequences), " in ",
           length(unique(weak_sequences$pid)), " specimens\\n"))""")

# 7. Categories: replace the old case_when and the category 8 salvage with the version 3.0 categories.
cat_block = f"""# Categorise the data (version 3.0, tranche 1; see docs/changes/tranche1_category_fixes.md).
# Replaces the old categories (family/order names) and the category 8 salvage (Levenshtein distance over the
# whole length). Categories now use read counts and the 2% overlap distance only.
{funcs}

v3_main <- v3_main_info(qc_tsv_arthropod_primary)
v3_real <- v3_rule_flags(v3_distances(v3_others(all_arthropod_sequences, v3_main)), v3_main,
                         if (v3_rules() == "v3") v3_steps() else character(0))
v3_weak <- v3_distances(v3_others(weak_sequences, v3_main))
v3_sum <- v3_summary(v3_real, v3_weak, v3_main, if (v3_rules() == "v3") v3_steps() else character(0))   # version 3.1: main_info/steps for 18, 21, 22
v3_cols <- setdiff(names(v3_sum), "pid")
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% ungroup() %>%
  dplyr::select(-any_of(c(v3_cols, "category", "category_explanation", "category_decision"))) %>%
  left_join(v3_sum, by = "pid") %>%
  mutate(main_reads = as.numeric(rep_count_primary),
         main_possible_numt = pid %in% get0("v3_possible_numt_main", ifnotfound = character(0))) %>%  # tranche 2
  v3_assign(rules = v3_rules()) %>%
  dplyr::select(-main_reads) %>%
  mutate(category_explanation = unname(v3_explanation_for(v3_rules())[as.character(category)]),
         category_decision = v3_decision(category)) %>%
  dplyr::select(-any_of("mosquito_reads")) %>%
  left_join(get0("mosquito_wells", ifnotfound = data.frame(pid = character(0), mosquito_reads = numeric(0))) %>%
              dplyr::select(pid, mosquito_reads), by = "pid") %>%
  mutate(mosquito_reads = coalesce(mosquito_reads, 0))
cat(paste0("Other sequences in categorised specimens: ", nrow(v3_real), " real secondaries (5 or more reads) and ",
           nrow(v3_weak), " weak sequences (fewer than 5 reads).",
           "\\nWithin 2% of the primary (overlap distance; 500 bases and 80% of the shorter sequence): ",
           sum(v3_real$within_2pct), " real and ", sum(v3_weak$within_2pct), " weak sequences.\\n"))

"""
sub("categories: version 3.0",
    r"^# Categorise the data\n.*?(?=^# Summary|^# One row per category)",
    cat_block, regex=True)

# 8. Plot colours: named, so 17/18/19 have colours and a category missing from a batch does not shift the others
#    (before: with no category 8 in a batch, 9-12 were drawn with the colours of 8-11).
sub("plot colours (2 heatmaps)",
    r'values = c\(\s*\n\s*rev\(c\("#826e01"[^\n]*"#0202a8"\s*\n\s*\)',
    "values = v3_cat_colours", count=2, regex=True)
sub("plot legend breaks",
    r'breaks = c\(\s*\n\s*"1", "2", "3",\s*\n\s*"4", "5", "6",\s*\n\s*"7", "8", "9",\s*\n\s*"10", "11", "12"\s*\n\s*\)',
    "breaks = names(v3_cat_colours)", regex=True)

# 9. Portal file and a new file with every specimen, its category (1-19) and the reason
portal_block = r'''# Report card (portal) file and every specimen with its category and reason (version 3.0, tranche 1)
v3_get <- function(name) { x <- get0(name, ifnotfound = character(0)); if (is.data.frame(x)) character(0) else unique(as.character(x)) }
v3_all <- unique(as.character(sample_stats$Label))
v3_missing <- setdiff(v3_all, qc_tsv_arthropod_primary$pid)
v3_pc1 <- intersect(v3_get("p_cont_contamination_exclude1"), v3_get("p_cont_contamination_exclude"))
v3_reasons <- list(  # first matching reason wins
  list(13, "no reads", v3_get("failed_samples")),
  list(13, "no sequence in the mBRAVE results", setdiff(v3_all, unique(as.character(qc_AM_og$pid)))),
  list(16, "control mosquito well: 200 or more control mosquito reads (spiked specimen in the well)", v3_get("removed_mosquito_200")),
  list(16, "control mosquito well (mosquito 5 or more reads, no other arthropod sequence with 5 or more reads)", v3_get("removed_mosquito")),
  list(14, "only control mosquito reads (fewer than 5) and no other arthropod sequence", v3_get("mosquito_only_low")),
  list(15, "only non-arthropod sequences", v3_get("removed_non_arthropod")),
  list(14, "main sequence was the positive control, with 1 read", v3_pc1),
  list(15, "main sequence was the positive control, no arthropod secondary", setdiff(v3_get("p_cont_contamination_exclude"), v3_pc1)),
  list(14, "only a chimeric sequence, fewer than 5 reads", v3_get("chimera_primary_remove")),
  list(14, "main sequence fewer than 5 reads", v3_get("removed_low_main")),
  list(NA, "not in the UMI plate file", v3_get("v3_removed_no_umi")),
  list(NA, "no main sequence left after earlier steps", v3_get("removed_no_main")))
v3_failed <- data.frame(pid = v3_missing, category = rep(NA_real_, length(v3_missing)),
                        reason = rep("reason not recorded", length(v3_missing)), stringsAsFactors = FALSE)
for (r in rev(v3_reasons)) {
  hit <- v3_failed$pid %in% r[[3]]
  v3_failed$category[hit] <- r[[1]]
  v3_failed$reason[hit] <- r[[2]]
}
v3_failed <- v3_failed %>%
  mutate(category_decision = ifelse(is.na(category), "FAILED", v3_decision(category)),
         description = ifelse(is.na(category), "Sequencing failed", unname(v3_portal_for(v3_rules())[as.character(category)])))
v3_categories <- bind_rows(
  qc_tsv_arthropod_primary %>% ungroup() %>%
    transmute(pid, category = as.numeric(category), category_decision,
              description = unname(v3_portal_for(v3_rules())[as.character(category)]), reason = category_explanation),
  v3_failed %>% dplyr::select(pid, category, category_decision, description, reason)) %>%
  mutate(category_decision = dplyr::recode(category_decision, "YES" = "PASS")) %>%
  left_join(get0("mosquito_wells", ifnotfound = data.frame(pid = character(0), mosquito_reads = numeric(0))) %>%
              dplyr::select(pid, mosquito_reads), by = "pid") %>%
  mutate(mosquito_reads = coalesce(mosquito_reads, 0))
cat(paste0("Specimens with control mosquito reads: ", sum(v3_categories$mosquito_reads > 0), " (by decision: ",
           paste(names(table(v3_categories$category_decision[v3_categories$mosquito_reads > 0])),
                 table(v3_categories$category_decision[v3_categories$mosquito_reads > 0]), collapse = ", "), ")\n"))
write.csv(v3_categories, file = paste0(output_path, "qc_categories_", batch_no, ".csv"), row.names = FALSE)
cat("Specimens without a category 1-12 or 17-22:\n")
v3_fail_tab <- v3_failed %>% count(category, category_decision, reason)
for (i in seq_len(nrow(v3_fail_tab))) {
  cat(paste0("  ", ifelse(is.na(v3_fail_tab$category[i]), "none", v3_fail_tab$category[i]), "  ",
             v3_fail_tab$category_decision[i], "  ", v3_fail_tab$n[i], "  ", v3_fail_tab$reason[i], "\n"))
}

# Every other sequence of every categorised specimen: real (5 or more reads) and weak (fewer than 5 reads)
v3_old_main <- get0("v3_no_tax_old_main", ifnotfound = data.frame(pid = character(0), Contig_ID = character(0)))
v3_other_out <- bind_rows(v3_real %>% mutate(class = "real"), v3_weak %>% mutate(class = "weak")) %>%
  mutate(note = case_when(paste(pid, Contig_ID) %in% paste(v3_old_main$pid, v3_old_main$Contig_ID) ~
                            "former main sequence (no taxonomy), replaced in step 2.4",
                          otu_primary == "BOLD:AAA3436" ~ "control mosquito",
                          TRUE ~ "")) %>%
  dplyr::select(pid, Contig_ID, class, reads, main_reads, p_primary, o_primary, f_primary, g_primary, s_primary,
                otu_primary, other_family, same_family_named, any_of(c("pct", "overlap", "comparable", "within_2pct",
                                "main_f_used", "sec_f_used", "pass_far", "pass_reason")), note) %>%
  dplyr::rename(any_of(c(distance_pct = "pct", overlap_bp = "overlap"))) %>%
  arrange(pid, -reads)
write.csv(v3_other_out, file = paste0(output_path, "other_sequences_", batch_no, ".csv"), row.names = FALSE)

# Which version of the QC made these outputs (set QC_VERSION in the job script, e.g. git describe)
writeLines(c(paste("qc_version:", Sys.getenv("QC_VERSION", "unknown")),
             paste("qc_rules:", v3_rules(), if (v3_rules() == "documented") "(tranche 1a: as documented)" else "(tranche 1b: design changes)"),
             paste("qc_steps:", if (v3_rules() == "v3" && length(v3_steps())) paste(v3_steps(), collapse = ",") else "none"),
             paste("batch:", batch_no),
             paste("rendered:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))),
           paste0(output_path, "qc_version.txt"))

# Portal file: same columns as before (pid, category_decision, description)
qc_portal <- v3_categories %>% dplyr::select(pid, category_decision, description)
csv_file_path <- paste(output_path, "qc_portal_", batch_no, ".csv", sep = "")
write.csv(qc_portal, file = csv_file_path, row.names = FALSE)'''
sub("portal and qc_categories file",
    r"^qc_portal <- qc_tsv_arthropod_primary %>% dplyr::select\(pid\s*,\s*category_decision,\s*category\).*?"
    r"write\.csv\(qc_portal, file = csv_file_path, row\.names = FALSE\)",
    portal_block, regex=True)

# ---------------------------------------------------------------------------------------------------------------
if problems:
    sys.exit("NOT patched, file left unchanged:\n  " + "\n  ".join(problems))
if check_only:
    print("Check passed: every edit matches. Nothing written (--check).")
    sys.exit(0)
open(dst, "w").write(t)
print(f"Patched: {dst}")
