## Version 3.2 (agreed 17 Dec 2026): the control mosquito never passes

The control mosquito (*Anopheles gambiae*) is a spiked specimen. A well whose specimen is the mosquito must be EXCLUDED, never PASS, on every plate.

### Rule

1. **Recognition.** A sequence is the control mosquito if any of these apply:
   - its BIN is BOLD:AAA3436;
   - mBRAVE names it *Anopheles gambiae* (s.s. or s.l.) (new);
   - it is Culicidae and 99% or more identical to the control reference;
   - it is *Anopheles* and 93% or more identical to the reference (new).

   The comparison needs 500 or more bases. Wild *Anopheles* stay ordinary sequences.
2. **Reads.** The control mosquito reads of a well are the total over all its control mosquito sequences. They were the largest single sequence.
3. **Wells:**

   | Control mosquito reads | Result |
   |---|---|
   | 200 or more | Whole well EXCLUDED (category 16), whatever else is in it (new) |
   | 5 or more, no other arthropod sequence with 5 or more reads | EXCLUDED (16), as before |
   | Fewer than 5, nothing else | FAILED (14), as before |
   | Otherwise (other insect present, fewer than 200 control reads) | Control mosquito sequences removed, other insect categorised as usual, as before |

   The control mosquito is never the barcode.

### Why

**Photo review (Lyndall, 17 Dec 2026)** of every QC v3.1 PASS well with control mosquito reads: 515 specimens, 370 with a photo.

| Control mosquito reads | Clean insect | Insect + mosquito part | Mosquito | Two specimens | Unclear |
|---|---|---|---|---|---|
| 1 | 204 | 0 | 0 | 0 | 3 |
| 2–4 | 42 | 3 | 0 | 0 | 0 |
| 5–49 | 52 | 19 | 0 | 0 | 0 |
| 50–199 | 24 | 9 | 0 | 0 | 0 |
| 200 or more | **0** | 4 | **8** | **2** | 0 |

- **What 200+ means:** at that level the photos show only the spiked mosquito, the mosquito with another insect, or mosquito parts.
- **Below 200:** no photo showed the mosquito as the specimen.
- **Clean insects lost at a lower cut-off:**

  | Cut-off | Clean insects lost |
  |---|---|
  | 150+ | 3 |
  | 100+ | 9 |
  | 50+ | 24 |

  No lower cut-off would have caught an extra mosquito or two-specimen well.
- **Mosquito wells:** every well whose photo showed the mosquito passed on a weak insect sequence of 6–26 reads, or 221 reads in CAMP_243_E2, next to about 250 control mosquito reads. In QC v3.1 the control mosquito was set aside whatever its reads.

**Recognition gap (QC v3.1):** 17 sequences in 15 wells were not matched.
- 16 sequences named *A. gambiae* s.s. or s.l., and one *Anopheles* sp. (CAMP_064_B6).
- All have 5–21 reads, are full length, carry their own OTU labels and are 91–98% identical to the control.
- All are on CAMP, MOZZ or BSN plates.
- They counted as "another family". 11 of those wells passed, mostly as category 21.

**Wild *Anopheles*** (my alignment, not the QC's):

| Species | Identity to the control | Partner |
|---|---|---|
| *A. claviger* | 86% | CARM, BAYS |
| *A. maculipalpis* | 88% | AYDI |
| *Anopheles* sp., NTBF_032_D1 | 89% | NTBF |
| *A. atroparvus* | 90% | TOL-BGKU |

The 93% threshold keeps 3 points clear of them.

### Expected effect on the QC v3.1 results

Estimated from the v3.1 outputs; the v3.2 run gives the actual numbers.

- **28 wells become EXCLUDED (16).** All are CAMP or MOZZ, with 200 or more control mosquito reads:
  - 16 were PASS (categories 17, 19, 6, 21, 3 and 7), including CAMP_255_F9 (batch68);
  - 12 were ON_HOLD.
- **No change to the other 753 wells with 200 or more control mosquito reads:** they were already 16.
- **No change to other partners:** their 70 wells with 200 or more reads were already EXCLUDED.
- **15 wells are recategorised:** the newly matched *A. gambiae* copies are removed (11 were PASS, 4 ON_HOLD).
- **Lists:**
  - `v3_1/checks/v32_mosquito_200_changes.csv`;
  - `v3_1/checks/v32_newly_matched_mosquito.csv`;
  - `v3_1/checks/anopheles_pass_photo_review_results.csv`.

### Code

- `tranche1/control_mosquito.R`: new functions `v3_control_match()` (recognition) and `v3_mosquito_excluded()` (well rule), and the setting `v3_control_spike_reads` (200).
- `tranche1/apply_tranche1.py`, step 2.6:
  - uses both functions;
  - `mosquito_reads` is now the total, with a new column `mosquito_largest_sequence`;
  - new list `removed_mosquito_200`, with its own reason in `qc_categories` ("control mosquito well: 200 or more control mosquito reads (spiked specimen in the well)") and its own outcome in `control_mosquito_<batch>.csv`.
- `tranche1/categories_v3.R`: category 16 explanation.
- **Tests:**
  - `tranche1/test_control_mosquito.R` now tests `v3_control_match()` on 77 sequences (the 17 v3.1 misses added as controls; wild *Anopheles* as other), the name and BIN cases, and 10 well cases of `v3_mosquito_excluded()`;
  - `tests/control_mosquito_test.fasta`: 16 sequences added.
- **README:** version 3.2 section, step 2.6 and Table 1 category 16.
- **Run:** full rerun into `v3_2` (`prepare_v32.sh`, then `job_v3_array.sh`).
