"""
QC version 3.0, full-rerun changes (run AFTER apply_tranche1.py and apply_tranche2.py on QCBioscan_rerun.Rmd).

    python3 apply_v3run.py QCBioscan_rerun.Rmd --check          # only checks that every edit matches
    python3 apply_v3run.py QCBioscan_rerun.Rmd                  # edits the file in place
    python3 apply_v3run.py QCBioscan_rerun.Rmd out.Rmd          # writes a patched copy

Every edit must match exactly once or NOTHING is written. Part 1 (this version):
  1. Settings (batch_path, output_path, batch_no) read from the environment; the shared /tmp/env_vars.txt is gone,
     so batches can run in parallel on one node.
  2. Plate and well from mBRAVE: the plate is mBRAVE's Sample Plate ID (TOL-BGEP-096, MOZZ00000958A, BSN_183_A,
     JHGS-001, FRBX_025 (rpt) -> FRBX_025_rpt, early lab control plates CONTROL_NEG_Q4 -> Q4); the well is the last
     _A1-style part of the label (works for labels with text after the well, e.g. NBGW_120_C1_batch39_50nL).
     Before, both came from the label, which differs from mBRAVE's Sample Plate ID for TOL-, MOZZ, hyphenated (JHGS-001) and suffixed
     (BSN_183_A, _rpt, _45cycles) plates and no well at all for the PCR test batches.
"""
import os
import sys

args = [a for a in sys.argv[1:] if not a.startswith("--")]
check_only = "--check" in sys.argv
src = args[0]
dst = args[1] if len(args) > 1 else src
t = open(src).read()
if "version 3.0, tranche 2" not in t:
    sys.exit("Not patched with tranches 1 and 2: run apply_tranche1.py and apply_tranche2.py first.")
if "version 3.0, full rerun" in t:
    sys.exit("Already patched (full rerun): nothing to do.")
problems = []


def sub(name, old, new, count=1):
    global t
    n = t.count(old)
    if n != count:
        problems.append(f"{name}: expected {count} match(es), found {n}")
        return
    t = t.replace(old, new)
    print(f"  [ok]   {name}")


# 1. settings from the environment ---------------------------------------------------------------------------------
import re  # noqa: E402
_m = re.findall(r"```\{bash, eval=TRUE\}\n# Write environment variables[^\n]*\n(?:echo [^\n]*/tmp/env_vars\.txt\n){3}```\n", t)
if len(_m) == 1:
    sub("settings: no /tmp/env_vars.txt (bash chunk)", _m[0], "")
else:
    problems.append(f"settings: no /tmp/env_vars.txt (bash chunk): expected 1 match(es), found {len(_m)}")
sub("settings: read from the environment",
    '''# Read environment variables from the file
env_vars <- readLines("/tmp/env_vars.txt")
env_list <- lapply(env_vars, function(x) strsplit(x, "=")[[1]][2])
names(env_list) <- c("batch_path", "output_path", "batch_no")
''',
    '''# Settings from the environment (version 3.0, full rerun: was /tmp/env_vars.txt, which two jobs on one node shared)
env_list <- list(batch_path = Sys.getenv("batch_path"), output_path = Sys.getenv("output_path"),
                 batch_no = Sys.getenv("batch_no"))
if (!all(nzchar(unlist(env_list)))) stop("batch_path, output_path and batch_no must be set in the environment")
''')

# 2. plate and well from mBRAVE ------------------------------------------------------------------------------------
helpers = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "plates_v3.R")).read().rstrip("\n") + "\n"
sub("plate/well: helper functions",
    '''stats_table_comb$Label2 <- gsub("CONTROL_NEG_LYSATE_|CONTROL_NEG_|CONTROL_POS_|CONTROL_", "", stats_table_comb$Label)''',
    helpers + '''stats_table_comb$Label2 <- gsub("CONTROL_NEG_LYSATE_|CONTROL_NEG_|CONTROL_POS_|CONTROL_", "", stats_table_comb$Label)''')
sub("plate/well: stats table",
    '''    plate_row = as.integer(str_extract(Label2, "\\\\d+$")),
    plate_column = str_extract(Label2, "(?<=_)\\\\D(?=\\\\d+$)"),
    partner_plate_from_label = str_extract(Label2, "^[^_]+_[^_]+"),
    # Random controls carry an SQPP code in their label (CONTROL_NEG_SQPP-100479-I_F9);
    # mBRAVE's Sample.Plate.ID gives their real partner plate (e.g. NHMG_270).
    partner_plate = ifelse(grepl("^SQPP", Label2) & grepl("^[A-Za-z]+_[0-9]+$", Sample.Plate.ID),
                           Sample.Plate.ID, partner_plate_from_label),''',
    '''    # version 3.0, full rerun: well from the label's last _A1 part, plate from mBRAVE's Sample.Plate.ID (also gives
    # random SQPP controls their real plate, e.g. NHMG_270); the label-derived plate is kept for reference
    plate_row = v3_well_number(Label),       # well column number (this script calls it plate_row)
    plate_column = v3_well_letter(Label),    # well row letter (this script calls it plate_column)
    partner_plate_from_label = str_extract(Label2, "^[^_]+_[^_]+"),
    partner_plate = v3_plate(Sample.Plate.ID, Label),''')
sub("plate/well: sequences (well from the label)",
    '''    plate_row = as.integer(str_extract(pid2, "\\\\d+$")),
    plate_column = str_extract(pid2, "(?<=_)\\\\D(?=\\\\d+$)"),
    partner_plate = str_extract(pid2, "^[^_]+"),''',
    '''    plate_row = v3_well_number(pid),      # version 3.0, full rerun: well from the label's last _A1 part
    plate_column = v3_well_letter(pid),
    partner_plate = str_extract(pid2, "^[^_]+"),''')
sub("plate/well: Sample.Plate.ID of every sequence from mBRAVE",
    '''qc_AM$Sample.Plate.ID <- paste(qc_AM$partner_plate, qc_AM$plate_number, sep = "_")
sqpp_rows <- grepl("SQPP", qc_AM$pid) & qc_AM$pid %in% plate_lookup$Label
qc_AM$Sample.Plate.ID[sqpp_rows] <- plate_lookup$partner_plate[match(qc_AM$pid[sqpp_rows], plate_lookup$Label)]
qc_AM$partner_group <- qc_AM$partner_plate
qc_AM$partner_group[sqpp_rows] <- sub("_.*", "", qc_AM$Sample.Plate.ID[sqpp_rows])''',
    '''# version 3.0, full rerun: every sequence gets its plate from mBRAVE's Sample.Plate.ID (via the stats table);
# the label-built name is only a fallback for a label missing from the stats files
qc_AM$Sample.Plate.ID <- plate_lookup$partner_plate[match(qc_AM$pid, plate_lookup$Label)]
v3_no_plate <- is.na(qc_AM$Sample.Plate.ID)
qc_AM$Sample.Plate.ID[v3_no_plate] <- paste(qc_AM$partner_plate, qc_AM$plate_number, sep = "_")[v3_no_plate]
if (any(v3_no_plate)) cat(paste0("Sequences whose label is not in the stats files (plate from the label): ",
                                 length(unique(qc_AM$pid[v3_no_plate])), " specimens\\n"))
sqpp_rows <- grepl("SQPP", qc_AM$pid)
qc_AM$partner_group <- sub("[_-].*", "", qc_AM$Sample.Plate.ID)''')
sub("plate/well: control mosquito table uses the mBRAVE plate",
    '''anopheles_samples_all$plate <- paste(anopheles_samples_all$partner_plate, anopheles_samples_all$plate_number, sep = "_")''',
    '''anopheles_samples_all$plate <- anopheles_samples_all$Sample.Plate.ID  # version 3.0, full rerun: mBRAVE plate''')

# 3. Part 2: main sequence at each stage, every rule option side by side, specimen_id / run_variant, BOLD upload --
sub("part 2: record mBRAVE's main contig",
    """colnames(qc_AM_seq) <- c("id", "pid", "run_primary", "rep_count_primary", "id_similarity_primary", "p_primary", "c_primary", "o_primary", "f_primary", "g_primary", "s_primary", "otu_primary", "assignment", "Contig_ID", "Date", "pid2", "plate_row", "plate_column", "partner_plate", "plate_number", "sequence")""",
    """colnames(qc_AM_seq) <- c("id", "pid", "run_primary", "rep_count_primary", "id_similarity_primary", "p_primary", "c_primary", "o_primary", "f_primary", "g_primary", "s_primary", "otu_primary", "assignment", "Contig_ID", "Date", "pid2", "plate_row", "plate_column", "partner_plate", "plate_number", "sequence")
# version 3.0, full rerun: mBRAVE's own main sequence (contig) per specimen, before any QC step changes it
v3_mbrave_main <- qc_AM_seq %>% filter(assignment == "primary") %>% distinct(pid, .keep_all = TRUE) %>%
  transmute(pid, mbrave_main_contig = as.character(Contig_ID))""")
sub("part 2: keep the distances before the rule flags",
    """v3_real <- v3_rule_flags(v3_distances(v3_others(all_arthropod_sequences, v3_main)), v3_main,
                         if (v3_rules() == "v3") v3_steps() else character(0))""",
    """v3_real0 <- v3_distances(v3_others(all_arthropod_sequences, v3_main))   # version 3.0, full rerun: reused below
v3_real <- v3_rule_flags(v3_real0, v3_main, if (v3_rules() == "v3") v3_steps() else character(0))""")
sub("part 2: option columns, main sequence at each stage, BOLD upload",
    """           sum(v3_real$within_2pct), " real and ", sum(v3_weak$within_2pct), " weak sequences.\\n"))""",
    """           sum(v3_real$within_2pct), " real and ", sum(v3_weak$within_2pct), " weak sequences.\\n"))
# version 3.0, full rerun: the category under every rule option on the same data, which step released or held each
# specimen, the main sequence at each stage, the real specimen behind the label, and whether it goes to BOLD
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>% ungroup()
v3_opt <- v3_option_categories(v3_main %>% dplyr::select(pid, main_reads), v3_real0, v3_weak, v3_main)
v3_opt <- v3_opt[match(qc_tsv_arthropod_primary$pid, v3_opt$pid), ]
v3_rh <- v3_released_held(v3_opt, qc_tsv_arthropod_primary$category)
v3_sp <- v3_specimen_parts(qc_tsv_arthropod_primary$pid)
v3_br <- get0("v3_bip_replaced", ifnotfound = data.frame(pid = character(0), old_contig = character(0)))
qc_tsv_arthropod_primary <- qc_tsv_arthropod_primary %>%
  dplyr::select(-any_of(c(names(v3_option_sets), "released_by", "held_by", "cap15_would_hold"))) %>%
  bind_cols(v3_opt %>% dplyr::select(-pid), v3_rh) %>%
  mutate(specimen_id = v3_sp$specimen_id, run_variant = v3_sp$run_variant,
         mbrave_main_contig = v3_mbrave_main$mbrave_main_contig[match(pid, v3_mbrave_main$pid)],
         t1_main_contig = ifelse(pid %in% v3_br$pid, v3_br$old_contig[match(pid, v3_br$pid)], as.character(Contig_ID)),
         # R&D label (6 Dec 2026): a far secondary released by the 10% rule is in a parasitoid/predator pair
         released_parapred = pid %in% v3_real$pid[v3_real$pass_reason %in% "minor other family" & v3_real$parapred_pair %in% TRUE])
v3_bu <- v3_bold_upload(qc_tsv_arthropod_primary$pid, qc_tsv_arthropod_primary$category_decision,
                        qc_tsv_arthropod_primary$run_variant)
qc_tsv_arthropod_primary$bold_upload <- v3_bu$bold_upload
qc_tsv_arthropod_primary$bold_reason <- v3_bu$bold_reason
cat(paste0("PASS but not for BOLD (internal or BGE plates, test runs): ", sum(qc_tsv_arthropod_primary$category_decision == "YES" &
                                              qc_tsv_arthropod_primary$bold_upload == "no"), "\\n"))""")
sub("part 2: BOLD files only for bold_upload = yes",
    """qc_tsv_arthropod_primaryBOLD <- qc_tsv_arthropod_primary %>% filter(category_decision == "YES")""",
    """qc_tsv_arthropod_primaryBOLD <- qc_tsv_arthropod_primary %>% filter(category_decision == "YES" & bold_upload %in% "yes")  # version 3.0, full rerun""",
    count=2)
sub("part 2: qc_categories gets specimen_id, run_variant, option columns and BOLD upload",
    """write.csv(v3_categories, file = paste0(output_path, "qc_categories_", batch_no, ".csv"), row.names = FALSE)""",
    """# version 3.0, full rerun: specimen_id / run_variant for every specimen, the option columns, and BOLD upload
v3_sp_all <- v3_specimen_parts(v3_categories$pid)
v3_categories <- v3_categories %>%
  mutate(specimen_id = v3_sp_all$specimen_id, run_variant = v3_sp_all$run_variant) %>%
  left_join(qc_tsv_arthropod_primary %>% ungroup() %>%
              dplyr::select(pid, any_of(c(names(v3_option_sets), "released_by", "held_by", "cap15_would_hold",
                                          "mbrave_main_contig", "t1_main_contig", "released_parapred",
                                          "reason_19", "real_far_same_family", "real_far_minor_other", "real_far_numt",
                                          "real_far_released_parapred", "weak18_contig", "weak18_share", "weak18_kind"))) %>%
              distinct(pid, .keep_all = TRUE), by = "pid") %>%
  # version 3.1 (16 Dec 2026): mBRAVE's chimera label on the main sequence, kept as a flag (the main is not changed)
  mutate(main_chimera_label = pid %in% v3_main$pid[grepl("chimera", v3_main$main_otu)])
v3_bu_all <- v3_bold_upload(v3_categories$pid, v3_categories$category_decision, v3_categories$run_variant)
v3_categories$bold_upload <- v3_bu_all$bold_upload
v3_categories$bold_reason <- v3_bu_all$bold_reason
write.csv(v3_categories, file = paste0(output_path, "qc_categories_", batch_no, ".csv"), row.names = FALSE)""")

# 4. Part 3: report changes -------------------------------------------------------------------------------------------
for old, new in [("(exclusing controls)", "(excluding controls)"), ("for now ony samples", "for now only samples"),
                 ("[this inscludes samples", "[this includes samples"), ("file succesfully saved", "file successfully saved")]:
    sub(f"report typo: {new}", old, new, count=2 if "succesfully" in old else 1)
sub("report: colour key on every plate heatmap (one fixed scale for all plates)",
    """      plot <- plot + guides(fill = "none")""",
    """      plot <- plot  # version 3.0, full rerun: keep the colour key on every plate (same fixed scale on all plates)""",
    count=2)
sub("report: drop the empty 'Samples to examine manually' section",
    """```{r}
```
### Samples to examine manually
```{r collecting_samples_to_Examine_manually}""",
    """```{r collecting_samples_to_Examine_manually}""")
sub("report: heading for the plate heatmaps by category",
    """```{r plate_categories, fig.width=12, fig.height=2.3}""",
    """### Plate heatmaps - categories
```{r plate_categories, fig.width=12, fig.height=2.3}""")
summary_chunk = r"""

```{r v3_summary_top, results='asis', error=TRUE}
# version 3.0, full rerun: batch summary, written here and moved to the top of the report by the script at the end.
# Shows the QC as it is (one category per specimen); the rule-option columns are in the CSVs for the concordance only.
v3_h <- function(df) knitr::kable(df, format = "html", row.names = FALSE, escape = FALSE) %>% kableExtra::kable_styling(full_width = FALSE, position = "left")
v3_pct <- function(n, d) if (d > 0) round(100 * n / d, 1) else NA
v3_dec <- v3_categories %>% dplyr::count(category_decision) %>% dplyr::arrange(match(category_decision, c("PASS", "ON_HOLD", "FAILED", "EXCLUDED")))
v3_tot <- sum(v3_dec$n)
v3_dec$percent <- vapply(v3_dec$n, v3_pct, numeric(1), d = v3_tot)
v3_bold_n <- sum(v3_categories$bold_upload == "yes", na.rm = TRUE)
v3_not_bold <- v3_categories %>% dplyr::filter(category_decision == "PASS", bold_upload == "no") %>% dplyr::count(bold_reason)
v3_cats <- v3_categories %>% dplyr::count(category, category_decision, description) %>%
  dplyr::arrange(match(category_decision, c("PASS", "ON_HOLD", "FAILED", "EXCLUDED")), category)   # grouped by decision; numbers unchanged

# ---- batch health against the normal ranges (handover section 3: batches 60-64, Revio, 4 splits) ----
v3_get_n <- function(x) if (is.null(x)) NA else x
v3_samp <- sample_stats$Count; v3_neg <- n_cont_stats$Count; v3_pos <- p_cont_stats$Count
v3_pass_n <- sum(v3_categories$category_decision == "PASS")
v3_low_pass <- sum(v3_categories$category_decision == "PASS" & v3_categories$category %in% c(3, 17))
v3_bold_ok <- nrow(qc_tsv_arthropod_primaryBOLD) == v3_bold_n && !anyDuplicated(qc_tsv_arthropod_primaryBOLD$pid) &&
  !any(grepl("^CONTROL", qc_tsv_arthropod_primaryBOLD$pid))
# ---- UMI (tag) plates (7 Dec 2026, after batch23): a UMI plate that fails across different partners' sample plates
# points to the library / pooling for that UMI plate, not to the specimens. Low = PASS under 50% of its specimen wells,
# or median reads per well under a quarter of the batch median.
# Internal plates (BSN) and test runs (run_variant such as 45cycles, 50nL) are left out (8 Dec 2026): they can be low
# on purpose, so they would make the UMI plate look failed.
v3_umi <- tryCatch({
  v3_umi_in <- sample_stats %>%
    dplyr::filter(!grepl("^BSN", Label), !grepl(V3_TEST_VARIANT, v3_specimen_parts(Label)$run_variant))
  u <- v3_umi_in %>% dplyr::select(Label, Count, UMI.Plate.ID, Sample.Plate.ID) %>%
    dplyr::left_join(v3_categories %>% dplyr::select(pid, category_decision), by = c("Label" = "pid")) %>%
    dplyr::group_by(UMI.Plate.ID) %>%
    dplyr::summarise(specimen_wells = dplyr::n(), reads = sum(Count, na.rm = TRUE), median_reads = stats::median(Count, na.rm = TRUE),
                     wells_under_5_reads = sum(Count < 5, na.rm = TRUE),
                     pass_pct = round(100 * mean(category_decision %in% "PASS"), 1),
                     sample_plates = paste(sort(unique(as.character(Sample.Plate.ID))), collapse = ", "), .groups = "drop") %>%
    dplyr::arrange(suppressWarnings(as.numeric(as.character(UMI.Plate.ID))), as.character(UMI.Plate.ID))
  u$low <- u$pass_pct < 50 | u$median_reads < 0.25 * stats::median(v3_umi_in$Count, na.rm = TRUE)
  u
}, error = function(e) NULL)
v3_umi_low <- if (is.null(v3_umi)) NULL else v3_umi[v3_umi$low %in% TRUE, ]
v3_health <- data.frame(
  measure = c("Total reads in mBRAVE (all wells)", "Median reads per specimen well", "Positive controls: median reads",
              "Positive controls under 30 reads", "Negative controls with 0 reads", "Negative controls: 95th percentile reads",
              "PASS / ON_HOLD / FAILED (% of specimens)", "PASS with only 5-49 reads (% of PASS)", "Wolbachia rows",
              "UMI plates with under 50% PASS or very low reads",
              "BOLD FASTA = PASS list for BOLD (no controls or duplicates)"),
  this_batch = c(format(sum(c(v3_samp, v3_neg, v3_pos)), big.mark = ","), median(v3_samp), median(v3_pos), sum(v3_pos < 30),
                 paste0(v3_pct(sum(v3_neg == 0), length(v3_neg)), "%"), round(quantile(v3_neg, 0.95), 1),
                 paste(vapply(c("PASS", "ON_HOLD", "FAILED"), function(d) v3_pct(sum(v3_categories$category_decision == d), v3_tot), numeric(1)), collapse = " / "),
                 paste0(v3_pct(v3_low_pass, v3_pass_n), "%"), nrow(get0("qc_tsv_wolb", ifnotfound = data.frame())),
                 if (is.null(v3_umi)) "not available" else paste0(nrow(v3_umi_low), " of ", nrow(v3_umi),
                   if (nrow(v3_umi_low)) paste0(" (", paste(v3_umi_low$UMI.Plate.ID, collapse = ", "), ")") else ""),
                 if (v3_bold_ok) "yes" else "NO"),
  normal = c("4.4-5.3 M", "540-625", "215-250", "0", "55-75%", "under 10", "88-91 / 5-8 / 2-3", "under 3%", "350-670", "0", "yes"),
  stringsAsFactors = FALSE)
v3_out <- c(sum(c(v3_samp, v3_neg, v3_pos)) < 4.4e6 | sum(c(v3_samp, v3_neg, v3_pos)) > 5.3e6,
            median(v3_samp) < 540 | median(v3_samp) > 625, median(v3_pos) < 215, sum(v3_pos < 30) > 0,
            { z <- v3_pct(sum(v3_neg == 0), length(v3_neg)); z < 55 | z > 75 }, quantile(v3_neg, 0.95) >= 10,
            v3_pct(v3_pass_n, v3_tot) < 88, v3_pct(v3_low_pass, v3_pass_n) > 3,
            { w <- nrow(get0("qc_tsv_wolb", ifnotfound = data.frame())); w < 350 | w > 670 },
            !is.null(v3_umi_low) && nrow(v3_umi_low) > 0, !v3_bold_ok)
v3_health$check <- ifelse(v3_out, "<b>outside normal range</b>", "ok")
v3_health$check[length(v3_out)] <- if (v3_bold_ok) "ok" else "<b>MISMATCH</b>"

# ---- image flags (flag_for_images.py) and viewers (generate_plates.py); images load from the image server ----
v3_tools <- Sys.getenv("V3_TOOLS", "")
v3_flag_csv <- file.path(output_path, paste0(batch_no, "_image_flags.csv"))
v3_flag_txt <- file.path(output_path, paste0(batch_no, "_image_flags.txt"))
v3_view1 <- paste0(batch_no, "_image_flags_gallery.html"); v3_view2 <- paste0(batch_no, "_image_flags_on_plates.html")
v3_flag_log <- character(0)
if (nzchar(v3_tools)) {
  v3_flag_log <- tryCatch(system2("python3", c(shQuote(file.path(v3_tools, "flag_for_images.py")), shQuote(batch_no),
                                   "--mbrave", shQuote(batch_path), "--qc", shQuote(output_path), "--out", shQuote(output_path)),
                                  stdout = TRUE, stderr = TRUE), error = function(e) conditionMessage(e))
  if (file.exists(v3_flag_txt) && file.size(v3_flag_txt) > 0) {
    v3_ctrl <- list.files(batch_path, pattern = "_stats\\.txt$", full.names = TRUE)
    for (v in list(c(v3_view1), c(v3_view2, "--highlight")))
      tryCatch(system2("python3", c(shQuote(file.path(v3_tools, "generate_plates.py")), "--input", shQuote(v3_flag_txt),
                                    "--output", shQuote(file.path(output_path, v[1])), v[-1], "--controls", shQuote(v3_ctrl)),
                       stdout = TRUE, stderr = TRUE), error = function(e) NULL)
  }
}
v3_rules_info <- data.frame(
  rule = c("R1", "R2", "R3", "R4", "R5", "R6", "R7"),
  why = c("A row or column of one plate where most specimen wells have under 5 reads, while the same tags work elsewhere: sequencing was fine",
          "A plate with 15 or more specimen wells under 5 reads",
          "A negative control with 50 or more reads (if one insect makes up 90%+ of 100+ reads: possible specimen in the blank)",
          "A positive control with under 30 reads, or an insect as its top hit (the plate's H12 is flagged too)",
          "A PASS well whose main sequence is a likely contaminant BIN (top hit in 3+ negatives, or spread across a poor plate)",
          "A plate with under 70% confident specimens (whole plate listed)",
          "Anopheles (control mosquito) outside CAMP plates"),
  look_for = c("Empty wells, or specimens present but not transferred",
               "Whether the low wells hold specimens at all (empty wells or a failed transfer)",
               "An insect in the blank well means a manifest error; an empty well means contamination or carry-over",
               "An insect in the G12/H12 corner (carry-over into the controls)",
               "An empty well or a tiny insect passing as the contaminant: these must not go to BOLD",
               "The whole plate: empty wells, mixed or damaged specimens",
               "A mosquito in the well"),
  stringsAsFactors = FALSE)

# ---- verdict, red flags and what to hold back (same structure as the manual batch reviews) ----
v3_redflags <- character(0)
v3_hm <- v3_health$check != "ok"
if (any(v3_hm, na.rm = TRUE)) v3_redflags <- c(v3_redflags, paste0("<b>Outside the normal range:</b> ",
  paste0(v3_health$measure[which(v3_hm)], " ", v3_health$this_batch[which(v3_hm)], " (normal ", v3_health$normal[which(v3_hm)], ")", collapse = "; "), "."))
if (!is.null(v3_umi_low) && nrow(v3_umi_low)) v3_redflags <- c(v3_redflags, paste0(
  "<b>UMI plates that failed across their sample plates:</b> ",
  paste0("UMI plate ", v3_umi_low$UMI.Plate.ID, " (", v3_umi_low$pass_pct, "% PASS, median ", v3_umi_low$median_reads,
         " reads per well; sample plates ", v3_umi_low$sample_plates, ")", collapse = "; "),
  ". When different partners' plates fail on the same UMI plate, the cause is the library or pooling for that UMI plate, ",
  "not the specimens. Action: check the run (UMI plate read totals, lab sheet, any resequencing) before checking images; ",
  "image flags on these plates (R2, R6) are mostly a result of this."))
v3_umi_of <- if (is.null(v3_umi)) character(0) else
  tapply(as.character(sample_stats$UMI.Plate.ID), as.character(sample_stats$Sample.Plate.ID), function(z) paste(sort(unique(z)), collapse = "/"))
v3_plate_lab <- function(pl) vapply(pl, function(p) {
  u <- if (p %in% names(v3_umi_of)) v3_umi_of[[p]] else ""
  if (nzchar(u) && !is.null(v3_umi_low) && any(strsplit(u, "/")[[1]] %in% as.character(v3_umi_low$UMI.Plate.ID)))
    paste0(p, " [UMI plate ", u, ", failed]") else p }, character(1))
v3_hold <- character(0)
if (file.exists(v3_flag_csv)) {
  v3_fl0 <- read.csv(v3_flag_csv, stringsAsFactors = FALSE)
  v3_has <- function(r) grepl(paste0("\\b", r, "\\b"), v3_fl0$rules)
  v3_act <- setNames(v3_rules_info$look_for, v3_rules_info$rule)
  v3_by_plate <- function(r, what) {
    x <- v3_fl0[v3_has(r), ]
    if (!nrow(x)) return(character(0))
    s <- x %>% dplyr::group_by(plate) %>% dplyr::summarise(n = n(), wells = paste(head(well[well != ""], 12), collapse = ", "),
                                             why = dplyr::first(reason), .groups = "drop") %>% dplyr::arrange(-n)
    paste0("<b>", what, ":</b> ", paste0(v3_plate_lab(s$plate), " (", s$n, if (r %in% c("R1", "R2")) " wells" else "",
                                           ifelse(nzchar(s$wells) & r %in% c("R1", "R2", "R7"), paste0(": ", s$wells), ""), ")", collapse = "; "),
           ". Action: check the images: ", tolower(v3_act[[r]]), ".")
  }
  v3_redflags <- c(v3_redflags,
    v3_by_plate("R1", "Rows or columns with almost no reads, while the same tags work elsewhere (so not a sequencing problem)"),
    v3_by_plate("R2", "Plates with 15 or more wells under 5 reads"))
  x <- v3_fl0[v3_has("R3"), ]
  if (nrow(x)) v3_redflags <- c(v3_redflags, paste0("<b>Negative controls with 50+ reads (", nrow(x), "):</b> ",
    paste0(x$image_id, " (", x$reason, ")", collapse = "; "), ". Action: check the images: ", tolower(v3_act[["R3"]]), "."))
  x <- v3_fl0[v3_has("R4"), ]
  if (nrow(x)) v3_redflags <- c(v3_redflags, paste0("<b>Positive controls failed or with an insect on top (", nrow(x), "):</b> ",
    paste0(x$image_id, " (", x$reason, ")", collapse = "; "), "."))
  x <- v3_fl0[v3_has("R5"), ]
  if (nrow(x)) {
    x$bin <- sub(".*contaminant ([^ ;]+).*", "\\1", x$reason)
    s <- x %>% dplyr::group_by(bin) %>% dplyr::summarise(n = n(), plates = paste(unique(plate), collapse = ", "),
                                           taxon = sub(".*\\((.*)\\).*", "\\1", dplyr::first(reason)), .groups = "drop")
    v3_redflags <- c(v3_redflags, paste0("<b>Likely contaminant passing as the specimen:</b> ",
      paste0(s$bin, " (", s$taxon, ") is the main sequence of ", s$n, " PASS wells on ", s$plates, collapse = "; "),
      ". These may be empty wells or tiny insects whose own DNA did not amplify. Action: check the images before these go to BOLD."))
    v3_hold <- c(v3_hold, paste0(nrow(x), " PASS wells whose main sequence is a suspected contaminant: ", paste(x$image_id, collapse = ", ")))
  }
  x <- v3_fl0[v3_has("R6"), ]
  if (nrow(x)) v3_redflags <- c(v3_redflags, paste0("<b>Plates with under 70% confident specimens:</b> ",
    paste0(v3_plate_lab(x$plate), " (", x$reason, ")", collapse = "; "), ". Action: check the whole plate and the lab sheet (shared extraction run?)."))
  x <- v3_fl0[v3_has("R7"), ]
  if (nrow(x)) v3_redflags <- c(v3_redflags, paste0("<b>Anopheles outside CAMP (", nrow(x), " wells):</b> ",
    paste(head(x$image_id, 20), collapse = ", "), "."))
}
v3_info <- character(0)   # explanations that are not red flags
v3_f50 <- v3_categories %>% dplyr::filter(category_decision == "FAILED") %>%
  left_join(sample_stats %>% dplyr::select(Label, Count), by = c("pid" = "Label")) %>% dplyr::filter(Count >= 50)
if (nrow(v3_f50)) {
  v3_wolb_only <- sum(v3_f50$category %in% 15 & v3_f50$pid %in% get0("qc_tsv_wolb", ifnotfound = data.frame(pid = character(0)))$pid)
  v3_info <- c(v3_info, paste0("<b>FAILED wells with 50+ raw reads:</b> ", nrow(v3_f50), "; ", v3_wolb_only,
    " of them contain only Wolbachia DNA (a normal kind of failure)", if (nrow(v3_f50) > v3_wolb_only) paste0("; the other ",
    nrow(v3_f50) - v3_wolb_only, " by reason: ", paste0(names(table(v3_f50$reason[!(v3_f50$category %in% 15)])), " ",
    table(v3_f50$reason[!(v3_f50$category %in% 15)]), collapse = "; ")) else "", "."))
}
if (exists("v3_bold") && nrow(v3_bold) && any(v3_bold$bip_review != ""))
  v3_hold <- c(v3_hold, paste0(sum(v3_bold$bip_review != ""), " BIP corrections with 2-3 fixes to review before BOLD (bold_changes_", batch_no, ".csv)"))
v3_n_flags <- length(v3_redflags)
v3_verdict <- if (v3_n_flags == 0) "No red flags: the batch looks healthy." else
  paste0(v3_n_flags, " point", if (v3_n_flags > 1) "s" else "", " to check before anything goes out (below).")

cat('<div id="v3-summary" style="border:1px solid #999; padding:10px; margin:10px 0">')
cat("<h3>Batch summary</h3>")
cat(paste0("<p>Batch <b>", batch_no, "</b>. QC version ", Sys.getenv("QC_VERSION", "unknown"), "; rules ", v3_rules(),
           "; steps ", paste(v3_steps(), collapse = ","), ". Run ", format(Sys.time(), "%Y-%m-%d %H:%M"), ".<br>",
           "Input (", batch_path, "): ", paste(c(network_tsv, full_fasta), collapse = ", "), "</p>"))
cat(paste0("<p style='font-size:110%'><b>", v3_verdict, "</b></p>"))
cat("<p><b>Batch health</b> (normal ranges from batches 60-64, Revio; older batches may differ for reasons that are not problems):</p>")
cat(v3_h(v3_health))
if (!is.null(v3_umi) && nrow(v3_umi)) {
  cat("<details", if (nrow(v3_umi_low)) " open" else "", "><summary><b>UMI plates</b> (specimen wells only, internal BSN plates and test runs left out; low = under 50% PASS or median reads under a quarter of the batch median)</summary>")
  cat(v3_h(v3_umi %>% dplyr::mutate(low = ifelse(low, "<b>low</b>", ""))))
  cat("</details>")
}
if (length(v3_redflags)) { cat("<p><b>Points to check</b></p><ol>"); cat(paste0("<li>", v3_redflags, "</li>", collapse = "")); cat("</ol>") }
if (length(v3_info)) cat(paste0("<p>", v3_info, "</p>", collapse = ""))
cat("<p><b>Hold back from BOLD until checked:</b> ", if (length(v3_hold)) paste(v3_hold, collapse = "; ") else "nothing flagged", ".</p>")
cat("<p><b>Specimens by decision</b> (every specimen well in the mBRAVE stats files):</p>"); cat(v3_h(v3_dec))
cat(paste0("<p>To BOLD: <b>", v3_bold_n, "</b> (PASS, not internal or BGE plates, not test runs).</p>"))
if (nrow(v3_not_bold)) { cat("<p>PASS but not for BOLD:</p>"); cat(v3_h(v3_not_bold)) }
cat("<p><b>Categories</b>:</p>"); cat(v3_h(v3_cats))
if (exists("v3_n")) cat(paste0("<p><b>Stop codons (BIP)</b>: main sequences (5+ reads) still with a stop codon after BIP ", v3_n["main_stop"],
                               "; replaced by a stop-free sequence ", v3_n["main_replaced"], "; category 20 (possible NUMT, ON_HOLD) ",
                               v3_n["possible_numt"], ". PASS barcodes that change on BOLD: ", if (exists("v3_bold")) nrow(v3_bold) else 0,
                               " (bold_changes_", batch_no, ".csv).</p>"))
if (exists("v3_fail_tab")) { cat("<p><b>Not categorised</b> (FAILED / EXCLUDED, with reason):</p>"); cat(v3_h(as.data.frame(v3_fail_tab))) }

cat("<h4>Image checks</h4>")
if (file.exists(v3_flag_csv)) {
  v3_fl <- read.csv(v3_flag_csv, stringsAsFactors = FALSE)
  v3_warn <- file.path(output_path, paste0(batch_no, "_image_flags_WARNING.txt"))
  if (file.exists(v3_warn)) cat(paste0("<p><b>", paste(readLines(v3_warn), collapse = " "), "</b></p>"))
  cat(paste0("<p>", sum(v3_fl$kind != "plate"), " wells and ", sum(v3_fl$kind == "plate"), " whole plates to check. Internal and BGE ",
             "plates (BSN, TOL-, BGE*, EDTA) are left out. Open <a href='", v3_view1, "'>", v3_view1, "</a> (flagged wells) and <a href='",
             v3_view2, "'>", v3_view2, "</a> (flagged wells on their plates); images load from the image server, so you need ",
             "network access. Full list: ", basename(v3_flag_csv), ".</p>"))
  v3_rl <- unlist(strsplit(v3_fl$rules, ";"))
  v3_ri <- v3_rules_info %>% dplyr::mutate(flagged = vapply(rule, function(r) sum(v3_rl == r), numeric(1)),
                                    plates = vapply(rule, function(r) paste(head(unique(v3_fl$plate[grepl(r, v3_fl$rules)]), 6), collapse = ", "), character(1))) %>%
    dplyr::filter(flagged > 0) %>% dplyr::select(rule, flagged, plates, why, look_for)
  colnames(v3_ri) <- c("Rule", "Flagged", "Plates (first 6)", "Why it was flagged", "What to look for in the image")
  if (nrow(v3_ri)) cat(v3_h(v3_ri)) else cat("<p>Nothing flagged.</p>")
  if (nrow(v3_fl)) {
    cat("<details><summary>Flagged wells and plates (first 100)</summary>")
    cat(v3_h(head(v3_fl %>% dplyr::select(image_id, rules, reads, qc, reason), 100)))
    cat("</details>")
  }
} else {
  cat(paste0("<p>Image flags were not produced", if (length(v3_flag_log)) paste0(": ", paste(tail(v3_flag_log, 3), collapse = " ")) else "", ".</p>"))
}
cat("</div>")
cat('<script>document.addEventListener("DOMContentLoaded", function() { var s = document.getElementById("v3-summary"); var h = document.getElementById("header"); if (s && h) { h.parentNode.insertBefore(s, h.nextSibling); } });</script>')
```
"""
t = t.rstrip("\n") + summary_chunk
print("  [ok]   report: batch summary at the top (appended chunk)")
# 5. Old batch formats (pilot, 6 Dec 2026) ------------------------------------------------------------------------
# batch3 has no LYSATE negatives, so lysate_n_cont has 0 rows and `x$col <- "value"` stops the QC; dplyr::mutate() works on 0 rows
sub("old batches: control tables with no rows (e.g. no LYSATE negatives in batch3)",
    """lysate_n_cont$sample_type <- "l_n_cont"
empty_n_cont$sample_type <- "e_n_cont"
sample_stats$sample_type <- "sample"
p_cont_stats$sample_type <- "p_cont\"""",
    """# version 3.0, full rerun: dplyr::mutate() also works when a table has no rows (batch3 has no LYSATE negatives)
lysate_n_cont <- lysate_n_cont %>% dplyr::mutate(sample_type = "l_n_cont")
empty_n_cont <- empty_n_cont %>% dplyr::mutate(sample_type = "e_n_cont")
sample_stats <- sample_stats %>% dplyr::mutate(sample_type = "sample")
p_cont_stats <- p_cont_stats %>% dplyr::mutate(sample_type = "p_cont")""")

# batch3: the UMI plate heatmaps were stored by list position (plot_list[[umi]] with a number), which failed with
# 'attempt to select more than one element'; store them by name instead
sub("old batches: UMI plate heatmaps stored by name",
    """  plot_list_countsUMI[[umi]] <- plot
}
names(plot_list_countsUMI) <- unique_umi_plates""",
    """  plot_list_countsUMI[[as.character(umi)]] <- plot   # version 3.0, full rerun: by name (was a list position)
}""")

_m = re.findall(r'^author: "[^"]*"\n', t, flags=re.M)
if len(_m) == 1:
    sub("report: no author name in the header (Lyndall, 6 Dec 2026)", _m[0], "")
else:
    problems.append(f"report: no author name in the header: expected 1 match, found {len(_m)}")

sub("other_sequences: R&D label parapred_pair",
    '''"main_f_used", "sec_f_used", "pass_far", "pass_reason")), note)''',
    '''"main_f_used", "sec_f_used", "parapred_pair", "pass_far", "pass_reason")), note)''')

sub("stats files: '#' is data, not a comment (batch3: Group '#N/A' on FRBX_025_rpt and BSN_052 rows)",
    """    read.table(paste(patch, f, sep = ""), sep = "\\t", header = TRUE, fill = TRUE) %>%
      dplyr::select(""",
    """    # version 3.0, full rerun: comment.char = "" so a field starting with '#' (Group '#N/A') keeps the rest of the row
    read.table(paste(patch, f, sep = ""), sep = "\\t", header = TRUE, fill = TRUE, comment.char = "") %>%
      dplyr::select(""")

# -------------------------------------------------------------------------------------------------------------------
sub("version marker", "# Settings from the environment (version 3.0, full rerun:",
    "# version 3.0, full rerun\n# Settings from the environment (version 3.0, full rerun:")
if problems:
    sys.exit("NOT patched, file left unchanged:\n  " + "\n  ".join(problems))
if check_only:
    print("Check passed: every edit matches. Nothing written (--check).")
    sys.exit(0)
open(dst, "w").write(t)
print(f"Patched: {dst}")
