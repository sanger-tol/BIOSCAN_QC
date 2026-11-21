# Categories count the strongest secondary sequence

Branch: `dev` (version 3.0 work). File changed: `QCBioscan_rerun.Rmd`, chunk `categorise_data`. Applied with `apply_secondaryfix.py`.
**This changes QC results:** most affected specimens move between PASS categories (4 → 6, 5 → 7); a few move from PASS to ON_HOLD (9 or 10), those whose missed secondary is from a different family or order and has more than 5 reads.

## The problem

The categories depend on `best_secondary_read_count`, the read count of the strongest secondary sequence: for example, a secondary with more than 5 reads puts a specimen in ON_HOLD (categories 9–10). The script took it as the second row after sorting by contig:

```r
qc_tsv_arthropod_sec_read <- qc_tsv_arthropod_primary %>% group_by(pid) %>%
  arrange(Contig_ID) %>%
  slice_head(n = 2) %>% filter(assignment == "secondary") %>%
  dplyr::select(pid, rep_count_primary)
```

mBRAVE numbers contigs in read order: in batch10, all 1,096 wells with 3 or more sequences have contig 2 as the second strongest. But in the QC this goes wrong in some wells, for two reasons:

1. **`Contig_ID` is text** (it comes from the FASTA headers), so it sorts "1", "10", "11", …, "2". In a well with 10 or more sequences, the first two rows are contigs 1 and 10.
2. **Sequences removed earlier** (non-arthropod, under 5 reads, chimeras), or a primary replaced by a secondary, can leave a weaker secondary in second place.

## Effect

In batch10 (QC run of 4 Nov on the unchanged test copy):

- in 62 of the 1,920 wells with secondaries, the secondary counted was not the strongest;
- in 27 of them, the strongest secondary has more than 5 reads but the one counted had 5 or fewer, so the specimen was treated as having only minor secondaries;
- 24 of those 27 are PASS. With the correct count most move to category 6 or 7 (still PASS); only those whose strongest secondary is from a different family or order with more than 5 reads (`tax_conflict_read_count > 5`) move to category 9 or 10 (ON_HOLD).

Across all batches (`contig_sort_check.py`, 21 Nov 2026; 138 QC batch folders, which include some duplicate reruns): of 137,425 specimens with a secondary, the QC counted a weaker secondary than the strongest in 8,105. In 2,403 this changes the category, and **2,301 of them are currently PASS** (category 4: 1,500; 5: 759; 6: 19; 7: 23) and would become ON_HOLD. These are already on the portal and BOLD.

Examples: HIRW_011_B5 (counted 5 reads, strongest 26), HIRW_013_E4 (5 vs 35), HIRW_011_H4 (5 vs 34).

## The fix

```r
qc_tsv_arthropod_sec_read <- qc_tsv_arthropod_primary %>% group_by(pid) %>%
  filter(assignment == "secondary") %>%
  slice_max(as.numeric(rep_count_primary), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(pid, rep_count_primary)
```

A specimen with no secondary still gets 0, as before (the existing `replace_na`).

The order and family conflict checks further down (`o_primary[1] != o_primary[2]`) sort by reads first (`arrange(-rep_count_primary)`), so they are not affected. They feed only the conflicts table, not the categories.

## Testing

`job_secondaryfix.sh` renders batch43_0 and batch10 with dev before and after the fix, from the raw mBRAVE copies in `bip_qc_test`. `compare_secondaryfix.py` then lists every specimen whose category or decision changed, and checks that each one is a case where the old code counted a weaker secondary than the strongest.

Expected:

- **Should change:** `filtered_metadata`, `BOLDfiltered_metadata`, `qc_portal`, the `retained_*` percentages, and the `best_secondary_read_count` column in `all_arthropod_sequences` and `conflicts` (both are written after that column is added; every other column must be identical).
- **Should stay the same:** `wolbachia`, `tar_nem_rot_ann`, `plate_assignment`.
- **Every** changed specimen must be "explained by the fix".

| Batch | Category changes | Explained by the fix | Not explained |
|---|---|---|---|
| batch43_0 | 17 (15 stay PASS: 4→6, 5→7; 2 PASS→ON_HOLD) | 17 | 0 |
| batch10 | 26 (25 stay PASS; 1 PASS→ON_HOLD) | 26 | 0 |

Explained = `best_secondary_read_count` changed for that specimen. The specimens that go ON_HOLD are exactly those whose strongest secondary is from a different family or order (`tax_conflict_read_count` > 5). `wolbachia`, `tar_nem_rot_ann` and `plate_assignment` are identical.

`all_arthropod_sequences` and `conflicts` also differ, checked row by row with `rowdiff.py`:

- batch43_0: 7 rows fewer, all from WFEN_081_D10, whose rows were all duplicated before. Its main sequence is contig 2 and contigs "11" and "12" sort first as text, so the old code kept two secondary rows and the merge duplicated the specimen. Category unchanged.
- batch10: 10 specimens whose same contig is listed both as primary and as secondary (most also keep a contig 1 primary with no taxonomy). With two primary rows, the family/order conflict check uses whichever primary row comes first, so it depends on row order, which the fix changes; some of these move in or out of `conflicts` (1,159 → 1,154 rows). Only 3 change category, all explained by the fix. This order dependence existed before and is a separate issue (two primary rows per specimen after the no-taxonomy replacement step), to be fixed on its own.

Across all batches (Feb 2026 rerun outputs, 134 batches with affected specimens): 2,301 PASS specimens change category; 1,885 stay PASS (4→6, 5→7) and 416 go to ON_HOLD (280 from category 4, 136 from 5), each with a missed secondary from a different family or order with more than 5 reads.
