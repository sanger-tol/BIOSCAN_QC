**QC v3.2 full rerun (17–18 Dec 2026, run folder `v3_2`).**

- **Before the run:**
  - unit tests passed: `test_control_mosquito.R` (90 tests) and `test_categories_v3.R`;
  - the dev clone was re-patched with `prepare_v32.sh` (both checks OK; 66 lines changed in the Rmd);
  - QC_STEPS were unchanged from v3.1.
- **Recognition on the test sequences** (identity as computed by the QC):

  | Sequences | Identity to the control |
  |---|---|
  | Spiked control | 91.3–100% |
  | Other mosquitoes | 84.6–89.6% (closest: *A. atroparvus*) |

  - Matched by: BIN 26, name 19, 99% identity 6, *Anopheles* 93% identity 1 (CAMP_064_B6).
- **Run:** 77 batches, all finished; 654,112 wells, the same wells in every batch as v3.1.
- **Check against v3.1** (`tranche1/v3run/v32_run_check.py`; output `v3_2/checks/`):

  | Change v3.1 → v3.2 | Wells | Result |
  |---|---|---|
  | 200+ control mosquito reads → EXCLUDED (16) | 28 | 16 were PASS (17: 8, 19: 3, 6: 2, 3: 1, 7: 1, 21: 1), 12 were ON_HOLD (12: 5, 10: 2, 9: 2, 18: 2, 11: 1) |
  | Newly matched *A. gambiae* copy (5+ reads) removed | 10 | 21 → 6 (6), 21 → 19 (3), 21 → 1 (1); all stay PASS |
  | Newly matched weak copy (1–4 reads) removed | 33 | 6 → 1 (29), 6 → 4 (3), 7 → 2 (1); all stay PASS |
  | Any other well | 0 | no change |

  - **The weak copies:** each of the 33 wells has exactly one newly matched control mosquito sequence of 1–4 reads:
    - 27 by the name *A. gambiae*;
    - 6 by the 93% *Anopheles* rule (mBRAVE names *A. funestus* or *Anopheles* sp.).
  - Not in the pre-run estimate, which covered only copies of 5 or more reads. Explained in `v3_2/checks/v32_unexpected_explained.csv`.
  - **Overall:** PASS −16, ON_HOLD −12, EXCLUDED +28.
- **Safety checks:**
  - no PASS well has 200 or more control mosquito reads;
  - no PASS well has an *A. gambiae* or BOLD:AAA3436 main sequence.
- **Wells with control mosquito reads, by decision:**

  | Decision | v3.1 | v3.2 |
  |---|---|---|
  | EXCLUDED | 781 | 809 |
  | PASS | 537 | 615 |
  | ON_HOLD | 99 | 91 |
  | FAILED | 43 | 53 |

  - More wells now have control mosquito reads recorded because more copies are recognised.
- **Partners (decision 17 Dec 2026):** the rule is the same on every plate, with no partner condition.
  - Category 16 outside CAMP, MOZZ, BSN and the EDTA plate: 5 wells (SNST 3, an AYDI test-run well, FACE_114_E3), the same as v3.1.
  - These are listed for review in `v32_category16_outside_campus.csv`.
- **Scripts:** `tranche1/v3run/v32_run_check.py`, with the expected lists in `tranche1/v3run/v32_expected/`.
