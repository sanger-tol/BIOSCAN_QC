# Tranche 1 split: 1a (as documented) and 1b (design changes)

Written 2 December 2026. Status: plan, not started. Nothing pushed yet.

## Why

Tranche 1 mixes two kinds of change. Compared with the February 2026 rerun, its differences cannot be
attributed: some are bugs the original QC had, some are new rules. Splitting it lets each batch be compared
three ways:

| Comparison | Shows |
|---|---|
| February 2026 rerun vs 1a | what the original QC got wrong (bugs only) |
| 1a vs 1b | the effect of the new rules only |
| February 2026 rerun vs 1b | the whole change, as now |

## What goes where

### 1a: the QC as documented (README Table 1, glossary and code comments), bugs fixed

Bug fixes (all already written in tranche 1, kept unchanged):

- Step 2.4 no-taxonomy main: most similar secondary (not most different); old main replaced properly (no
  two primary rows); replacement needs 5+ reads.
- Step 2.5 non-arthropod main: replacement matched on contig, not OTU.
- Step 2.6 control mosquito: wells no longer rebuilt from one row; other sequences and the main row kept.
- Report heatmap colours named by category.
- Categories 13-16 written with a reason (`qc_categories_<batch>.csv`), as Table 1 lists them.
- Outputs: `other_sequences_<batch>.csv` (weak sequences recorded), `mosquito_reads`, `qc_version.txt`.

Categories, following the text:

| Category | 1a rule (as the text says) |
|---|---|
| 14 | main sequence fewer than 5 reads (FAILED) |
| 1-3 | no other sequence at all (Table 1: "no secondary sequence detected"); 5+ reads (3 = 5 to 49) |
| 4/5 | other sequences all minor (5 or fewer reads), none conflicting |
| 6/7 | other sequences all minor, at least one conflicting |
| 8 | main 50+ reads; real secondaries (more than 5 reads) all non-conflicting and within 2% divergence |
| 9/10 | main 50+ reads; any other real secondary (more than 5 reads) |
| 11 | main 5-49 reads; other sequences all minor and non-conflicting |
| 12 | main 5-49 reads; any real secondary, or a conflicting minor one |
| 16 | control mosquito well: every remaining arthropod sequence is the control mosquito |

Definitions in 1a:

- **Minor secondary:** 5 or fewer reads (Table 1 and the README wording "5 or fewer"; as on dev).
- **Conflicting:** different family or order (what the code and Table 1 use); a missing name is not a
  conflict (original behaviour).
- **2% divergence (category 8):** the overlap distance (500 bases and 80% of the shorter sequence), because
  the Levenshtein salvage did not measure divergence (see the three example wells). This is a measurement fix,
  not a rule change, and is stated as such.
- **Control mosquito:** mosquito rows removed on every plate (not only CAMP), the rest of the well kept and
  categorised as usual; a well with nothing but mosquito is 16. This is the first tranche 1 version, before
  the 27 Nov review.
- No categories 17 or 18: a 5-49 read main with only minor secondaries goes to 11 or 12 (ON_HOLD), as the
  text says.

### 1b: design changes (on top of 1a)

- **2% overlap distance for every category instead of family/order** (decided 26 Nov): 4/5 vs 6/7, 8 vs 9/10,
  11 vs 12.
- **5 reads is a real sequence** for secondaries (agreed 21 Nov): minor means fewer than 5.
- **Categories 17 and 18** (5-49 read main with only weak extras: PASS).
- **Revised control-mosquito rule** (27 Nov review): mosquito counts like any arthropod; category 16 only if
  the mosquito is the main sequence with 5+ reads and (200+ reads or no other arthropod with 5+ reads).

1b is exactly the current tranche 1.

## Decisions (2 Dec 2026, Lyndall)

- **Minor = fewer than 5 reads; 5 reads is a real sequence** (team decision), in 1a as well as 1b.
- **Conflicting = more than 2% different**, as the README glossary defines it ("[more than 2% sequence
  divergence]"); the code's family/order comparison was the deviation. So the 2% overlap distance for every
  category moves into 1a.
- **Category 8 by overlap distance:** yes.
- **Control mosquito in 1a: remove the mosquito rows** (every plate), keep and categorise the rest. Category 16
  only if the mosquito had 5 or more reads and nothing else with 5 or more reads is left; a 1-4 read mosquito
  well with nothing else is 14 (fewer than 5 reads).
- **No categories 17/18 in 1a.**

Effect on the split: with "conflicting = more than 2%" and "5 reads real", 1a and 1b now differ only in:

| | 1a (as documented) | 1b (design changes) |
|---|---|---|
| 5-49 read main, only weak extras (under 5) | 11 if all within 2%, else 12 (ON_HOLD) | 17 / 18 (PASS) |
| 5-49 read main, real secondaries all within 2% | 12 (Table 1: "any other secondary reads present") | 11 |
| Control mosquito | rows removed, rest categorised | mosquito counts as an arthropod; 16 only if main with 5+ reads and (200+ reads or no other 5+ read arthropod) |

Categories 1-10 are the same in both.

## 1b: what to do about same-family secondaries more than 2% away (2 Dec 2026)

Under 1a (the documented 2% rule) many specimens go PASS -> ON_HOLD: 3,249 across the three test batches
(batch10 1,307, batch43_0 508, batch61 1,434). From onhold_profile_<batch>.csv (their real secondaries more than
2% from the primary): median distance about 4%, median share 4.4% of the primary's reads, and almost all not
labelled as a different family. Image checks suggested these specimens are generally a single insect.

Specimens that would return to PASS under each candidate rule (all their far secondaries meet it):

| Rule for a far secondary not to count | batch10 | batch43_0 | batch61 | All (of 3,249) |
|---|---|---|---|---|
| Not a different family/order (label; missing names count as not different) | 1,272 | 498 | 1,384 | 3,154 (97%) |
| Explained: same species or BIN, possible NUMT (stop codon) or carry-over from the plate | 727 | 253 | 623 | 1,603 (49%) |
| Weak relative to the primary: 10% of its reads or fewer | 892 | 322 | 830 | 2,044 (63%) |
| Not a different family AND 10% of the primary's reads or fewer | 861 | 315 | 793 | 1,969 (61%) |
| Within 3% / within 5% | 139 / 537 | 69 / 194 | 193 / 577 | 401 / 1,308 |

Suggested for 1b (to agree): a real secondary more than 2% away does not put a specimen ON_HOLD if it is the
same family as the primary (both named) and has 10% or fewer of the primary's reads, or if it is explained
(same species/BIN, possible NUMT, carry-over). A strong same-family secondary (more than 10% of the reads) or a
different family still holds the specimen: those can be two specimens in the well. Missing family names do not
count as same family. Counts with "both named" still to be measured (the profile file does not keep names).

### Image check of the gap (2 Dec 2026, Lyndall; `tranche1/samefamily_test/samefamily_check.csv`)

60 batch 10 specimens from the 1,185 rescued by the family label but not by the 10% read rule (15 per read-share
band: 10-20%, 20-50%, 50-100%, secondary stronger than the main). Result: one insect in all 60 (32 whole
specimens, 28 legs). With 0 of 32 whole specimens showing two insects, the rate of visible second insects in this
group is probably under about 9% (rule of three). Legs cannot show a second insect, so the 28 legs say nothing
either way.

Legs are over-represented in this problem (organism part from the sts manifest):

| Batch | Legs among all specimens | Legs among PASS -> ON_HOLD | Legs in the gap | ON_HOLD rate: legs vs whole |
|---|---|---|---|---|
| batch10 | 10.2% | 19.7% | 33.3% | 31% vs 14% |
| batch43_0 | 1.2% | 2.6% | 4.9% | 52% vs 24% |
| batch61 | 5.2% | 9.1% | 6.8% | 29% vs 16% |

Within one partner the effect holds (HIRW, batch 10: legs 34% ON_HOLD vs whole 17%; NTGC, batch 61: 48% vs 9%),
so it is not only which partners send legs. In batch 10 the far secondaries of leg samples are much more often
carry-over (the main sequence of another well on the same plate: 24% vs 3% for whole specimens) and more often
the same species or BIN. Likely reason: a leg gives little DNA, so DNA from other specimens handled at the same
time (same trap, same tools, neighbouring wells) makes up a larger share and reaches 5 or more reads.

Implication for 1b: the evidence supports letting same-family secondaries (both named) pass whatever their read
share, rather than the 10% read rule; carry-over is a further reason a far secondary should not count. To agree.

### Is "same family" more than chance? Source test (2 Dec 2026)

`tranche1/samefamily_test/secondary_source.py` on the 26 Nov tranche 1 outputs (`<batch>/qc_t1`). All far real
secondaries (5+ reads, more than 2% from the primary) in the 3,249 PASS -> ON_HOLD specimens. Distances use the
QC's overlap_distance (a C copy, checked identical to the Python version on 160 pairs).

Source of each far secondary (first that applies):

| Source | batch43_0 | batch10 | batch61 | All |
|---|---|---|---|---|
| Carry-over: within 2% of the main sequence of another well on the same plate | 77 | 278 | 407 | 762 (9%) |
| Within 2% of a main sequence elsewhere in the batch | 22 | 137 | 173 | 332 (4%) |
| Possible NUMT (stop codons in every frame) | 488 | 1,031 | 1,013 | 2,532 (31%) |
| Unexplained | 820 | 1,723 | 2,102 | 4,645 (56%) |
| Total | 1,407 | 3,169 | 3,695 | 8,271 |

Same family by chance: if far secondaries were random pieces of plate-mates, 10% (batch43_0), 22% (batch10) and
17% (batch61) would share the primary's family. Observed: 99%, 99% and 98% (unexplained ones only: 100%).

Distance: for each specimen, up to 40 other wells in the batch whose main sequence is the same family but another
BIN or species. p = share of them at least as close to the primary as the far secondary. Median p = 0 in every
batch: most far secondaries are closer to the primary than any other species of its family in the batch.

Per specimen (worst far secondary decides):

| | batch43_0 | batch10 | batch61 | All |
|---|---|---|---|---|
| All far secondaries carry-over, batch or possible NUMT | 128 | 409 | 376 | 913 |
| Unexplained ones all closer than 95% of other same-family species (p 5% or less) | 232 | 696 | 719 | 1,647 |
| At least one unexplained as far as other species (p over 5%) | 47 | 119 | 253 | 419 |
| Not measurable (no family name, not comparable, under 10 same-family insects) | 101 | 83 | 86 | 270 |

Reading: the far secondaries are not random same-family insects. Most are carry-over, possible NUMTs, or sequences
that sit closer to the primary than other species do (the primary's own species: variants or undetected NUMTs).
About 13% of these specimens (419) have a secondary that looks like another species of the same family; these are
where a second insect is possible. Limits: carry-over is only found if the source well's main sequence is in the
batch; p depends on which species of the family the batch contains.

Possible 1b rule from this (to agree): a far secondary does not hold the specimen if it is carry-over, matches a
main sequence elsewhere in the batch, is a possible NUMT, or is closer to the primary than 95% of other same-family
species in the batch. Otherwise (as far as another species, different family, or not measurable) the specimen is held.

Second image check (`samefamily_test/image_check2.csv`, 114 specimens): group 1, the family gap in batch43_0 and
batch61 (8 per read-share band, 64); group 2, a positive control: 30 specimens (any category) with a secondary from a
different order at 25% or more of the main's reads, to see whether photos show a second insect when one is
expected; group 3, 20 specimens whose unexplained far secondary looks like another species (p over 25%, 20%+ of the
reads). Score one insect Y/N; for legs, whether all legs look like one specimen.

### Second image check result (2 Dec 2026, Lyndall; `samefamily_test/image_check2.csv`)

Y = one insect, N = more than one, U = no image or too poor to judge, EMPTY = well looks empty.

| Group | Y | N | U | EMPTY |
|---|---|---|---|---|
| 1 Family gap, batch43_0 (32) | 30 | 2 | 0 | 0 |
| 1 Family gap, batch61 (32) | 32 | 0 | 0 | 0 |
| 2 Positive control: secondary from a different order, 25%+ of the main's reads (30) | 22 | 2 | 6 | 0 |
| 3 Far secondary looks like another species of the family (20) | 18 | 0 | 1 | 1 |

- Positive control: only 2 of 24 judgeable photos show a second insect, although every well has a different-order
  sequence with 25% or more of the main's reads. So the photos rarely show a second source of DNA even when one is
  certain (it may be a parasitoid, gut content, a fragment or DNA carried over, which a photo cannot show). The image
  checks (0 of 60 in batch 10, 2 of 64 here) are therefore weak evidence of one insect; the rule has to rest on the
  sequences.
- The 2 two-insect wells in the gap (NTML_018_D12, NTML_020_G2, batch43_0) both have a main sequence with no family
  name and a secondary about 21% away with 80-100% of the main's reads that matches another well's main sequence
  (elsewhere in the batch; carry-over from the plate). They were in the gap only because a missing name counted as
  "not a different family". So a sequence match to another well does not prove that no second insect is present.
- Legs: 3 leg samples scored, all from one specimen. EMPTY: NBGW_046_D12 (springtail main, 249 reads).

Specimens (of 3,249) that return to PASS under each candidate 1b rule (all far secondaries must meet it):

| A far secondary does not hold the specimen if | batch43_0 | batch10 | batch61 | All | Two-insect wells passed |
|---|---|---|---|---|---|
| A: same family, both named | 435 | 1,167 | 1,334 | 2,936 | 0 of 2 |
| B: A and (possible NUMT or closer than 95% of other same-family species) | 315 | 902 | 919 | 2,136 | 0 of 2 |
| C: A and (NUMT, species-like, carry-over or batch match) | 319 | 1,010 | 1,031 | 2,360 | 0 of 2 |
| D: NUMT, species-like, carry-over or batch match (no family needed) | 360 | 1,105 | 1,095 | 2,560 | 1 of 2 (NTML_020_G2) |

Third image check prepared (`samefamily_test/image_check3.csv`, 50 specimens not checked before): a positive
control without host-parasitoid or predator-prey pairs. Real secondary with 50% or more of the main's reads, main and
secondary both named and both stop-free (no possible NUMT), neither in a parasitoid or parasite family (parasitoid
wasps, Tachinidae, Pipunculidae, Conopidae, Bombyliidae, Acroceridae, Sarcophagidae, Cecidomyiidae, Phoridae,
Ceratopogonidae, Strepsiptera, mites, lice, fleas) nor a predator family (Empididae, Hybotidae, Dolichopodidae,
Asilidae, Scathophagidae, Coccinellidae, Anthocoridae, Nabidae, Reduviidae, Carabidae, Staphylinidae, Cantharidae,
ants, social and hunting wasps, lacewings, Odonata, spiders, harvestmen). P1: different order (28); P2: same order,
different family (22). Up to 10 per batch and group. These are the wells where a second whole insect is most likely.

Result (Lyndall, 2 Dec): Y 17, N 20, U 12, EMPTY 1. P1 (different order): 8 of 20 judgeable show two insects
(40%); P2 (same order, different family): 12 of 17 (71%); together 20 of 37 (54%, 95% interval 37-71%). Of the
12 unknown, 7 are noted "large insect, could be a smaller one hidden from view"; 3 of the Y wells have other material
or moth scales in the well. This revises the reading of check 2: its positive control was dominated by
host-parasitoid and predator-prey pairs. When those are excluded, the photos show a second insect in about half the
wells where one is likely; they miss some (hidden behind a large insect, off-centre, poor image).

Same read share compared (secondary 50% or more of the main's reads, whole specimens, judgeable):

| Wells | Two insects seen | 95% interval |
|---|---|---|
| Different family or order, no parasitoid/predator (check 3) | 20 of 37 (54%) | 37-71% |
| Family gap, checks 1 and 2 (bands C and D) | 2 of 42 (5%) | 1-16% |
| Family gap, all bands | 2 of 93 (2%) | 0.3-8% |

Both gap wells with two insects have a main sequence with no family name. Split by names (whole specimens, all
bands): both families named 0 of 67 with two insects (0 of 17 at 50%+ of the reads); a name missing 2 of 26. Under
rule A (both named) the named wells pass and the unnamed ones stay on hold. Allowing for the photos missing
about half, the rate of two insects among named same-family far secondaries is low, while a strong secondary from
another family often is a second insect. This supports rule A: hold different-family (and unnamed) secondaries, do
not hold named same-family ones.

D is not safe on its own. A (the family label with both names required) keeps both two-insect wells on hold; B and
C are stricter versions. To agree.

## How (code)

One switch, so both rule sets run from the same code and can be compared on the same batch:
`QC_RULES = "documented"` (1a) or `"v3"` (1b), read from the environment in the Rmd, default `documented`
until the team agrees 1b. Recorded in `qc_version.txt`.

1. `categories_v3.R`: add `v3_assign_documented()` (table above) next to `v3_assign()`; explanations and
   portal wording for 1a taken from the current README Table 1 (on dev); `v3_decision()` without 17/18 in 1a.
2. Minor/weak cut-off as a setting: secondaries with `reads <= 5` (1a) or `reads < 5` (1b) go to the weak set
   (step 2.7 block in `apply_tranche1.py`). Main sequence under 5 reads is 14 in both.
3. Step 2.6 in `apply_tranche1.py`: two branches, 1a (remove mosquito rows everywhere, keep the rest, 16 if
   nothing else) and 1b (current code).
4. `test_categories_v3.R`: run the 20 existing cases under 1b (unchanged expectations) and add 1a expectations
   for the same cases, plus cases that separate the two: exactly-5-read secondary, same-family secondary more
   than 2% away, different-family secondary within 2%, missing family name, 5-49 read main with weak extras
   (11/12 in 1a, 17/18 in 1b), mosquito main with 150 reads + insect 7 reads.
5. `job_tranche1.sh`: run batch43_0, batch10 and batch61 twice (1a and 1b) into separate folders.
6. `compare_tranche1.py`: three comparisons (Feb vs 1a, 1a vs 1b, Feb vs 1b), each change labelled with its
   cause (which bug or which rule).

## Git

On branch `tranche1-fixes` (not pushed yet), two commits:

1. **Tranche 1a**: bug fixes and the documented rules, `QC_RULES` switch with `documented` as default.
   Local tag `v3.0.0-t1a`.
2. **Tranche 1b**: the `v3` rule set behind the switch (no change to the default). Local tag `v3.0.0-t1b`.

Push the branch to GitHub for review; merge into dev only after the team approves (nothing to main).

## Before starting

- Finish the open check from the mosquito re-run (job 617631): NTML_014_E6 and DCTC_075_F11 should be
  category 14.
- Agree the five 1a definitions above (minor = 5 or fewer, conflict = family/order with missing = no conflict,
  category 8 by overlap distance, mosquito removed everywhere, no 17/18).

## Effort

Code and unit tests: about half a day. Farm: three batches twice, about 1-2 hours of job time. Then the three
comparisons and the notes.

## Known issue carried into both

Row ID collisions (`pid_OTU_reads_genus`, 2-5% of specimens, mostly weak sequences): a bug in the original,
recorded, does not change tranche 1 categories; fixed separately.
