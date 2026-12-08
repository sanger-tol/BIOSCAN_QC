# Tranche 1 of QC version 3.0: category fixes

Branch: `tranche1-fixes` (from `dev`). File changed: `QCBioscan_rerun.Rmd`. Applied with `apply_tranche1.py`, which inserts the functions in `categories_v3.R`.
Status: test run on batch43_0, batch10 and batch61 (started 26 Nov 2026). Nothing goes to `main` until the team approves.

Not in this tranche: the stop-codon step (BIP), the new categories 19 and 20, and the photo-review list. Specimens that would fit 19 or 20 stay in 9 or 10 (ON_HOLD).

## What changes

### Categories

| Category | Main sequence reads | Other sequences | Result |
| --- | --- | --- | --- |
| 1 | more than 200 | none at all, including weak ones | PASS |
| 2 | 50 to 200 | none at all | PASS |
| 3 | 5 to 49 | none at all | PASS |
| 4 | more than 200 | only weak, all within 2% | PASS |
| 5 | 50 to 200 | only weak, all within 2% | PASS |
| 6 | more than 200 | only weak, at least one more than 2% away | PASS |
| 7 | 50 to 200 | only weak, at least one more than 2% away | PASS |
| 8 | 50 or more | real secondaries all within 2% | PASS |
| 9 | more than 200 | at least one real secondary more than 2% away | ON_HOLD |
| 10 | 50 to 200 | at least one real secondary more than 2% away | ON_HOLD |
| 11 | 5 to 49 | real secondaries, all within 2% | ON_HOLD |
| 12 | 5 to 49 | at least one real secondary more than 2% away | ON_HOLD |
| 13 | none | no sequence obtained | FAILED |
| 14 | fewer than 5 | | FAILED |
| 15 | | only non-arthropod sequences | FAILED |
| 16 | | control mosquito well | EXCLUDED |
| 17 (new) | 5 to 49 | only weak, all within 2% | PASS |
| 18 (new) | 5 to 49 | only weak, at least one more than 2% away | PASS for now (to be agreed) |

- **Real sequence:** 5 or more reads. Exactly 5 reads counts as real.
- **Weak sequence:** fewer than 5 reads.
- **Family names are not used for the categories** (decided 26 Nov 2026). The previous code used mBRAVE family/order to decide conflicts, and a missing name counted as no conflict. mBRAVE gives a family consistently when it gives one, but leaves it out for many sequences (see the family-consistency checks in `taxonomy_check/`). Every other sequence, real or weak, is now compared with the primary sequence by the 2% overlap distance. Family and order are still recorded (`other_family`) as a label.
- **2%:** the overlap distance. Differences are counted only over the part both sequences cover, so a shorter sequence is not penalised for its length. The overlap must be at least 500 bases and at least 80% of the shorter sequence. A pair that overlaps too little counts as more than 2%. The old category 8 check used Levenshtein distance over the whole length: it aligns end to end, so every base of length difference counts as a difference.
- **What counts as an "other sequence":** another arthropod or unidentified sequence in the well. Non-arthropod sequences, chimeric secondaries and the control mosquito are removed earlier in the QC, as before, and do not count.

### New outputs

- `qc_categories_<batch>.csv` has every specimen in the batch, with its category (1–18), decision (PASS, ON_HOLD, FAILED or EXCLUDED), report card text and reason.
- `other_sequences_<batch>.csv` has one row per other sequence of every categorised specimen: real or weak, reads, taxonomy, OTU, different family (yes/no), and the distance and overlap to the main sequence (for possible category 8 specimens).
- `filtered_metadata_<batch>.csv` gets new columns:
  - `n_real_secondaries`
  - `real_max_reads`
  - `real_other_family`
  - `real_max_pct`
  - `real_all_within_2pct`
  - `n_weak_sequences`
  - `weak_max_reads`
  - `weak_other_family`
- `qc_version.txt` gives the git version and render time.
- `qc_portal_<batch>.csv` has the same columns as before. FAILED and EXCLUDED specimens now get the text for 13–16 instead of "Sequencing failed", which is kept only where no reason was recorded.

## Code fixes in this tranche

| # | Step | Before | Effect | Found |
| --- | --- | --- | --- | --- |
| 1 | 2.7 | All sequences under 5 reads were deleted before the categories were assigned. | Categories 1–3 ("no secondary sequence") and 4–7 ("secondaries with 5 or fewer reads") could not be told apart. Weak sequences were not recorded. | 21–24 Nov 2026 |
| 2 | 2.4 | The replacement of a main sequence with no taxonomy sorted by `-distance`, so it picked the MOST different secondary. The intended choice, as in the code comment, is the most similar sequence. | Specimens with an unidentified main sequence could get a less similar secondary as their main sequence. | 24 Nov 2026 |
| 3 | 2.4 | `filter(!(pid %in% keep_no_tax))` compared specimen IDs with a whole table and removed nothing. | These specimens kept two primary rows, and the new main sequence was also still a secondary (the duplicate rows seen in the 6/7 work). | 23 Nov 2026 |
| 4 | 2.4 | A secondary with fewer than 5 reads could replace the main sequence. | The specimen was then deleted at step 2.7, although its old main sequence had enough reads. Now only secondaries with 5 or more reads can replace it. | 24 Nov 2026 |
| 5 | 2.5 | The non-arthropod main sequence was replaced by matching the chosen secondary on its OTU. | Two secondaries with the same OTU both became primary. They are now matched on the contig. | 24 Nov 2026 |
| 6 | 2.6 | Every well with a control-mosquito sequence (CAMP plates) was rebuilt from ONE row, its strongest other sequence. | All other secondaries in those wells were not kept, so the well could look like a single sequence (1–3). Now nothing is removed except category 16 wells; the mosquito counts like any other sequence (revised 27 Nov). | 24 Nov 2026 |
| 7 | 2.6 | A well whose main sequence was the mosquito but which was not on a CAMP plate did not keep its main sequence row. | The well disappeared without a reason. Now (revised 27 Nov) mosquito rows are kept everywhere and count like any arthropod sequence; a mosquito primary with 200+ reads, or with no other arthropod of 5+ reads, is category 16; every well with mosquito reads is recorded. | 24 Nov 2026 |
| 8 | 2.9 | Category 6/7 tested only for different-family secondaries over 5 reads. A same-family secondary with 5 or more reads still went to 6/7 (PASS). | 15–23% of specimens were in 6/7 rather than the category Table 1 describes. | 22 Nov 2026 |
| 9 | 2.9 | The category 8 check used Levenshtein distance over the whole length. | Sequences of different lengths looked more than 2% apart although they were identical where they overlap. Category 8 is now assigned directly, using the overlap distance. | 22 Nov 2026 |
| 10 | report | The category heatmaps used 12 unnamed colours. | When a batch had no category 8 (for example batch61), categories 9–12 were drawn in the colours of 8–11. The colours are now named per category, including 17 and 18. | 24 Nov 2026 |

## Found but NOT fixed in this tranche (for later)

Checked on batch10, batch43_0 and batch61 on 24 Nov 2026.

| Problem | How often | Decision |
| --- | --- | --- |
| Rows are matched between the mBRAVE table and the FASTA on `pid_OTU_reads_genus`; two contigs with the same OTU, reads and genus collide and the merge duplicates rows | 185, 100 and 195 specimens (2–5%), mostly weak sequences of 2–5 reads | Separate step after tranche 1 (match on the contig). Tranche 1 counts other sequences once per contig, so its categories should not be affected. |
| A well is removed if its main sequence is the positive control with 1 read, even with arthropod secondaries | No secondary ever has more reads than the main sequence (0 wells in three batches), so these wells have nothing with 5 or more reads | Harmless; no fix. Recorded as category 14 with this reason. |
| The control mosquito is counted on CAMP plates only | 3 rows in three batches (NTML, DCTC) | Tranche 1 already removes the rows and keeps the well; only the report count is CAMP-only. Low priority. |
| Repeat plates (`_rpt`) are dropped | | Later (CHANGELOG, planned). |
| Stop codons in the main sequence | | Tranche 2 (BIP). |

## How it was tested

1. `test_categories_v3.R` runs toy cases for every category (exactly 5 reads, shorter secondary, overlap too short, main without a family, weak extras next to a category 8 secondary).
2. `job_tranche1.sh` renders batch43_0, batch10 and batch61 (copies of the mBRAVE files), then runs `compare_tranche1.py` against the Feb 2026 rerun and against dev HEAD before tranche 1. Results are added below once the job has run.

## Log

| Date | Change |
| --- | --- |
| 24 Nov 2026 | Tranche 1 written: weak sequences recorded, strict 1-3, 17/18, category 8 assigned directly, 13-16 written with reasons, code fixes in steps 2.4, 2.5, 2.6, heatmap colours. |
| 25 Nov 2026 | Checked found-not-fixed items: row-ID collisions (separate step later), positive-control rule (harmless), mosquito outside CAMP (covered). |
| 26 Nov 2026 | 2% overlap distance replaces mBRAVE family/order for all categories (family kept as a label, `other_family`). Every other sequence, real and weak, is compared with the primary. Exactly 2% counts as similar. Unit tests updated (family ignored when sequences are identical; no names but far apart goes to 9). |
| 26 Nov 2026 | Control mosquito: a mosquito primary with 200+ reads is category 16 on every plate, not only CAMP plates. |
| 26 Nov 2026 | Patch applied on the farm to branch tranche1-fixes (all 11 edits matched the real dev file; not committed). Test job submitted (job_tranche1.sh), QC version 1311cf6-dirty. |
| 26 Nov 2026, 17:42 | Unit tests (test_categories_v3.R): 20 of 20 cases passed, all categories 1-12, 17, 18, including exactly 5 reads, a shorter secondary, an overlap too short to compare, identical sequences with different family names, and no names but far apart. Rendering of batch43_0 started. |
| 26 Nov 2026, 17:50 | batch43_0 rendered without errors (8 minutes). |
| 26 Nov 2026, 19:34 | batch10 rendered without errors (1 h 45 min). batch61 started. |
| 26 Nov 2026 | batch43_0 compared with the Feb 2026 rerun (2,207 specimens, all present in both): PASS 1,896 -> 1,393, ON_HOLD 190 -> 693, FAILED 121 -> 117 (13: 51, 14: 60, 15: 6), EXCLUDED 0 -> 4 (16). Main moves: 1 -> 6 (533, weak extras now visible, still PASS); 6 -> 9 (387) and 4 -> 9 (52), 7 -> 10 (51): real secondaries more than 2% from the primary; 3 -> 18 (51, PASS); category 8 now assigned (16); 11 -> 3 (4, exactly 5 reads). No categorised specimen became FAILED. To check: what the new ON_HOLD secondaries are (reads, distance, carry-over). |
| 26 Nov 2026, 20:01 | Job finished (2 h 20 min in total; batch61 took 27 min). No render errors. |
| 27 Nov 2026 | batch10 vs Feb 2026 (8,423 specimens, all in both): PASS 7,625 -> 6,326, ON_HOLD 527 -> 1,826 (1,307 PASS -> ON_HOLD, 15.5%), FAILED 271 (13: 95, 14: 142, 15: 34). batch61 (8,884): PASS 8,099 -> 6,673, ON_HOLD 509 -> 1,935 (1,434 PASS -> ON_HOLD, 16.1%), FAILED 276 -> 260 + 16 EXCLUDED. Same pattern as batch43_0: 6 -> 9 and 7 -> 10 (real secondaries more than 2% away); 1 -> 6 and 1 -> 4 (weak extras now visible, still PASS); category 8 99 and 103. Matches the earlier 6/7 projection (1,145 and 1,319). dev HEAD vs Feb differs by under 10 specimens per batch. No categorised specimen became FAILED. |
| 26 Nov 2026 | batch43_0, the 508 PASS -> ON_HOLD specimens (onhold_profile.py): 1,407 real secondaries more than 2% from the primary. 99% are the same family (10 have a different family/order label); 42% have the same species name as the primary; 35% are possible NUMTs (stop codons in every frame); 6% are carry-over from a well on the same plate (best candidate only, so a minimum). 56% have under 5% of the primary's reads; distances mostly 3-10%. Per specimen: 121 fully explained by carry-over or possible NUMT; 95 more have only same-species far secondaries; 83 more have only far secondaries under 5% of the primary's reads; 209 remain. Conclusion: most new ON_HOLD specimens look like variants or NUMTs of the same insect rather than a second insect; tranche 2 labelling (NUMT, carry-over, category 19) is expected to release many of them. |
| 27 Nov 2026 | Output checks, all three batches: qc_categories has every specimen once (2,207 / 8,423 / 8,884) and the same specimens as qc_portal; no specimen without a category or reason; category in filtered_metadata always equals qc_categories. Reasons for 13-16 as expected (e.g. batch61: no reads 131, no sequence in mBRAVE 24, primary under 5 reads 78, only a chimera 5, positive control 1, non-arthropod only 21, mosquito 16). other_sequences: 4,791-5,488 real and 9,166-14,336 weak sequences per large batch; only 10-12% of real secondaries are within 2% of the primary; 8-15 real pairs per batch too short to compare. 40 R distances re-checked in Python: 38 identical, 2 differ only for pairs about 25% apart (same decision). |
| 27 Nov 2026 | PASS -> ON_HOLD breakdown (onhold_profile.py --fast, carry-over by shared 15-base pieces only, so a minimum). batch10: 1,307 specimens, 3,169 far secondaries; 99% same family; 41% same species name; 34% possible NUMT; 7% carry-over; 56% under 5% of the primary's reads. Per specimen: 347 carry-over/NUMT only, 295 same species only, 225 under 5% only, 440 remaining; 35 with a different family. batch61: 1,434 specimens, 3,695 far secondaries; 98% same family; 30% same species; 31% possible NUMT; 8% carry-over; 51% under 5%. Per specimen: 326 / 214 / 266 / 628 remaining; 50 with a different family. |
| 27 Nov 2026 | Review comments (line manager) on the control mosquito: it serves as a control, so wells with mosquito reads should not be hidden, and a mosquito primary with another insect of 5+ reads is two arthropods and should follow the usual rules. Step 2.6 changed: mosquito rows are no longer deleted and no other sequence is promoted to primary; every well with mosquito reads is recorded (mosquito_reads in filtered_metadata and qc_categories; "control mosquito" note in other_sequences). Only rule kept: a mosquito primary with 200+ reads, or with no other arthropod of 5+ reads, is category 16 (EXCLUDED). Test batches have few mosquito wells (batch43_0: 7, batch10: 0, batch61: 18), so batch43_0 and batch61 are re-run to check the change. Commit postponed until then. |
| 30 Nov 2026 | Re-run of batch43_0 and batch61 with the revised mosquito step (job 617631): no errors, unit tests passed, decision totals unchanged; every well with mosquito reads listed with mosquito_reads (batch43_0: 7, batch61: 18). CAMP_166_E12 (mosquito secondary, 12 reads) now ON_HOLD (9); weak mosquito secondaries stay in their usual category (e.g. CAMP_222_D9, 6, PASS). Two wells (NTML_014_E6, DCTC_075_F11) were category 16 although the mosquito primary had only 1 read (it became primary after the non-arthropod replacement in step 2.5). Rule refined: category 16 needs the mosquito primary to have 5 or more reads; with fewer, the well is a failed well (14, primary under 5 reads). |
| 27 Nov 2026 | Decision: commit tranche 1 to dev (branch tranche1-fixes, merged into dev, tag v3.0.0-rc1); categories not used for the portal or BOLD until tranche 2. |
| 27 Nov 2026 | What the far secondaries differ by (120 random pairs, batch10 and batch61): median 24 differences over about 655 bases, almost all substitutions (median 0 gap bases; only 8 of 120 mostly gaps). So they are not homopolymer sequencing slips in low-read consensus sequences; they are genuinely different sequences, typically 3-5% apart. The possible-NUMT share falls with read count (batch43_0: 42% at 5-9 reads, 15% at 50+). |

To do after the test: report and portal wording in `categories_v3.R` to match the category text agreed at the ops meeting (does not change categories).

## Results

Test run 26 Nov 2026 (job 430977, QC version 1311cf6-dirty on branch tranche1-fixes), compared with the Feb 2026 rerun.

| | batch43_0 | batch10 | batch61 |
| --- | --- | --- | --- |
| Specimens (same in both runs) | 2,207 | 8,423 | 8,884 |
| PASS (Feb 2026 -> tranche 1) | 1,896 -> 1,393 | 7,625 -> 6,326 | 8,099 -> 6,673 |
| ON_HOLD | 190 -> 693 | 527 -> 1,826 | 509 -> 1,935 |
| PASS -> ON_HOLD | 508 (23%) | 1,307 (15.5%) | 1,434 (16.1%) |
| ON_HOLD -> PASS | 5 | 8 | 8 |
| Category 8 | 0 -> 16 | 0 -> 99 | 0 -> 103 |
| FAILED / EXCLUDED | 121 / 0 -> 117 / 4 | 271 / 0 -> 271 / 0 | 276 / 0 -> 260 / 16 |
| Render time | 8 min | 1 h 45 min | 27 min |

- Unit tests: 20 of 20 passed. All output files complete and consistent (see Log).
- The extra ON_HOLD specimens are the old 6/7 issue: real secondaries more than 2% from the primary that were passed as 6/7 because they were the same family. 98-99% of these secondaries are the same family; 30-42% have the same species name; 31-35% are possible NUMTs; 6-8% are carry-over from the same plate (minimum). They differ from the primary mostly by substitutions (median 24 over about 655 bases), not by sequencing slips.
- Decision (27 Nov 2026): commit tranche 1 to dev. Its categories are not used for the portal or BOLD until tranche 2 (stop codons with BIP, NUMT and carry-over labels, categories 19/20) is in, so that ON_HOLD numbers do not rise and fall again.
