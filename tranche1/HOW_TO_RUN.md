# Tranche 1: steps

Each tranche is made on a short branch off `dev`, tested, merged into `dev` and tagged. `main` is not touched until the team approves.

| Tranche | Branch | Tag after testing | Contents |
| --- | --- | --- | --- |
| 1 | `tranche1-fixes` | `v3.0.0-rc1` | code fixes, categories 1–18 |
| 2 | `tranche2-stopcodon` | `v3.1.0-rc1` | BIP stop-codon step, categories 19/20, review list |

## 0. Farm: before you start

```bash
mkdir -p /lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload   # scp needs the folder to exist
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_qc_test
mkdir -p logs                                  # LSF writes the log here; it must exist before bsub
ls -d batch43_0/baseline batch10/baseline batch61/baseline              # the mBRAVE copies the job uses
ls -d batch43_0/qc_sec_fix batch10/qc_sec_fix batch61/qc_dev            # dev HEAD runs, for the second comparison
ls -d /lustre/scratch126/tol/teams/lawniczak/projects/bioscan/bioscan_qc/qc_reports_rerun_Feb2026/{batch43_0,batch10,batch61}
git -C /lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC log --oneline -3   # dev should include 1311cf6
bjobs                                          # no other QC render running (they share /tmp/env_vars.txt)
```

Run with no conda environment active. Do not edit the dev clone while the job is running.

## 1. Mac → farm

```bash
scp -r ~/data_checks/BIOSCAN_QC_dev/tranche1 ~/data_checks/BIOSCAN_QC_dev/CHANGELOG.md \
    lp20@farm22:/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload/
```

## Split into 1a and 1b (2 Dec 2026): re-apply the patch

The Rmd on branch `tranche1-fixes` still holds the earlier (uncommitted) tranche 1 patch. The patch script
regenerates it, so restore the file and patch again with the new scripts:

```bash
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
git checkout tranche1-fixes
git checkout -- QCBioscan_rerun.Rmd          # back to dev's version (the old patch is regenerated below)
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
python3 $U/tranche1/apply_tranche1.py QCBioscan_rerun.Rmd --check
python3 $U/tranche1/apply_tranche1.py QCBioscan_rerun.Rmd
cp $U/tranche1/apply_tranche1.py $U/tranche1/categories_v3.R $U/tranche1/test_categories_v3.R \
   $U/tranche1/compare_tranche1.py tranche1/
cp $U/tranche1/docs/changes/*.md docs/changes/
cp $U/CHANGELOG.md CHANGELOG.md
```

Then the unit tests (both rule sets) and the two runs, 1a first (outputs in `<batch>/qc_t1a` and `<batch>/qc_t1b`):

```bash
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_qc_test
cp $U/tranche1/job_tranche1.sh .
bsub -q normal -n 1 -M 2000 -R "select[mem>2000] rusage[mem=2000]" -o logs/test_v3.%J.out \
  "module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1 && Rscript $U/tranche1/test_categories_v3.R"
RULES=documented bsub < job_tranche1.sh      # tranche 1a; when finished:
RULES=v3 bsub < job_tranche1.sh              # tranche 1b; also prints 1a vs 1b
```

Run the two jobs one after the other, not at the same time (the QC writes /tmp/env_vars.txt).

## Rule A added to 1b (2 Dec 2026): re-apply, test, re-run 1b only

Upload from the Mac (as in step 1), then on the farm:

```bash
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
git checkout -- QCBioscan_rerun.Rmd
python3 $U/tranche1/apply_tranche1.py QCBioscan_rerun.Rmd --check
python3 $U/tranche1/apply_tranche1.py QCBioscan_rerun.Rmd
cp $U/tranche1/apply_tranche1.py $U/tranche1/categories_v3.R $U/tranche1/test_categories_v3.R tranche1/
cp $U/tranche1/docs/changes/*.md docs/changes/ && cp $U/CHANGELOG.md CHANGELOG.md
grep -c "same_family_named" QCBioscan_rerun.Rmd          # should be above 0

cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_qc_test
bsub -q normal -n 1 -M 2000 -R "select[mem>2000] rusage[mem=2000]" -o logs/test_v3.%J.out \
  "module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1 && Rscript $U/tranche1/test_categories_v3.R"
# 27 cases x 2 rule sets = 54 PASS lines, then ALL TESTS PASSED

for b in batch43_0 batch10 batch61; do mv $b/qc_t1b $b/qc_t1b_noruleA; done   # keep the 1b run without rule A
cp $U/tranche1/job_tranche1.sh .
RULES=v3 bsub < job_tranche1.sh
```

After it finishes, the effect of rule A alone (run as a small job):

```bash
bsub -q normal -n 1 -M 2000 -R "select[mem>2000] rusage[mem=2000]" -o logs/ruleA_cmp.%J.out \
  "module load HGI/softpack/users/jd45/bioinfo_JN/1 && for b in batch43_0 batch10 batch61; do python $U/tranche1/compare_tranche1.py \$b/qc_t1b_noruleA \$b/qc_t1b \$b noruleA; done"
```

## Steps 1c and 1d (2 Dec 2026): measured runs for each agreed rule

New in `categories_v3.R`: `QC_STEPS` (v3 rules only) switches on `infer15` (1c: inferred families within 5%, 15% cap
on rule A) and `release10` (1d: other family under 10% of reads, no parasitoid/predator family, released into 19).
17 and 18 are merged into 17. Outputs: `qc_t1c`, `qc_t1d`; each run also compares with the step before.

Upload from the Mac (categories_v3.R, apply_tranche1.py, test_categories_v3.R, job_tranche1.sh, HOW_TO_RUN.md,
CHANGELOG.md), then on the farm:

```bash
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_qc_test
bsub -q normal -n 1 -M 2000 -R "select[mem>2000] rusage[mem=2000]" -o logs/test_v3.%J.out \
  "module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1 && Rscript $U/tranche1/test_categories_v3.R"
# expect 93 PASS lines (31 cases x 3 rule sets) and ALL TESTS PASSED
```

When the 1b run (job 316289) has finished, re-patch the dev clone and run 1c, then 1d (one at a time):

```bash
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
git checkout -- QCBioscan_rerun.Rmd
python3 $U/tranche1/apply_tranche1.py QCBioscan_rerun.Rmd --check && python3 $U/tranche1/apply_tranche1.py QCBioscan_rerun.Rmd
cp $U/tranche1/apply_tranche1.py $U/tranche1/categories_v3.R $U/tranche1/test_categories_v3.R tranche1/ && cp $U/CHANGELOG.md .
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_qc_test && cp $U/tranche1/job_tranche1.sh .
RULES=v3 STEPS=infer15 bsub < job_tranche1.sh               # 1c -> <batch>/qc_t1c
RULES=v3 STEPS=infer15,release10 bsub < job_tranche1.sh     # 1d -> <batch>/qc_t1d, after 1c has finished
```

## Tranche 2 (2 Dec 2026): BIP step, measured after 1d

`apply_tranche2.py` adds the BIP stop-codon step on top of tranche 1 (only active with `STEPS=infer15,release10,bip`).
The job reads `<batch>/bip_corrected` and `<batch>/bip/bip_corrections*.csv` (already in place) and writes `<batch>/qc_t2`.

Upload from the Mac (categories_v3.R, apply_tranche1.py, apply_tranche2.py, test_categories_v3.R, job_tranche1.sh,
HOW_TO_RUN.md, CHANGELOG.md). Unit tests first (as above; 3 Dec: expect 119 PASS lines). Re-patch only once 1d is RUNNING or finished (`bjobs`), so
1d still runs on the Rmd it was queued with:

```bash
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
git checkout -- QCBioscan_rerun.Rmd
python3 $U/tranche1/apply_tranche1.py QCBioscan_rerun.Rmd --check && python3 $U/tranche1/apply_tranche1.py QCBioscan_rerun.Rmd
python3 $U/tranche1/apply_tranche2.py QCBioscan_rerun.Rmd --check && python3 $U/tranche1/apply_tranche2.py QCBioscan_rerun.Rmd
cp $U/tranche1/apply_tranche1.py $U/tranche1/apply_tranche2.py $U/tranche1/categories_v3.R $U/tranche1/test_categories_v3.R tranche1/ && cp $U/CHANGELOG.md .
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_qc_test && cp $U/tranche1/job_tranche1.sh .
RULES=v3 STEPS=infer15,release10,bip bsub -w "done(<1d job id>)" < job_tranche1.sh   # -> <batch>/qc_t2
```

## 2. Farm: new branch, check, patch (not committed yet)

```bash
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
git status                                   # must be clean
git checkout dev && git pull
git checkout -b tranche1-fixes
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
python3 $U/tranche1/apply_tranche1.py QCBioscan_rerun.Rmd --check    # every line [ok], "Check passed"
```

Stop here if any line says `expected 1 match(es), found 0`. Nothing has been written; send me the output.

```bash
python3 $U/tranche1/apply_tranche1.py QCBioscan_rerun.Rmd            # "Patched"
mkdir -p docs/changes tranche1
cp $U/tranche1/docs/changes/tranche1_category_fixes.md docs/changes/
cp $U/tranche1/apply_tranche1.py $U/tranche1/categories_v3.R $U/tranche1/test_categories_v3.R \
   $U/tranche1/compare_tranche1.py tranche1/
cp $U/CHANGELOG.md CHANGELOG.md
git --no-pager diff --stat
```

## 3. Farm: test run (about 6–7 hours; batch43_0 first, it stops early if that fails)

```bash
cp $U/tranche1/job_tranche1.sh /lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_qc_test/
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_qc_test
bsub < job_tranche1.sh
bjobs
# when finished:
grep -E '^>>>|^!!!|PASS |FAIL |ALL TESTS|^Finished' logs/tranche1.*.out
sed -n '/=== batch43_0/,$p' logs/tranche1.*.out
```

Send me the comparison output. Do not commit yet.

## 4. After we have looked at the results: commit, merge into dev, tag

```bash
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
git add QCBioscan_rerun.Rmd CHANGELOG.md docs/changes/tranche1_category_fixes.md tranche1/
git commit -m "QC v3.0 tranche 1: category fixes, categories 13-18, overlap distance for category 8

- weak sequences (<5 reads) recorded, not deleted; 1-3 = no other sequence; 4-7, new 17/18
- 5 reads = real; category 8 direct with overlap distance (500 bp, 80%)
- 13-16 FAILED/EXCLUDED written with reasons (qc_categories_<batch>.csv)
- code fixes: step 2.4 (most different secondary, two primary rows), 2.5 (OTU match),
  2.6 (mosquito wells keep all secondaries), heatmap colours
- new outputs: other_sequences_<batch>.csv, qc_version.txt
See docs/changes/tranche1_category_fixes.md"
git push -u origin tranche1-fixes
git checkout dev && git merge --no-ff tranche1-fixes && git push origin dev
git tag -a v3.0.0-rc1 -m "Tranche 1 (category fixes), tested on batch43_0, batch10, batch61" && git push origin v3.0.0-rc1
```

## Version 3.1 (16 Dec 2026): tests, re-patch, full rerun into v3_1

What changed: `categories_v3.R` (steps cap15 official, release_inferred, quarter18 -> category 18, split19 -> 21/22,
tie-break, chimera flag), `apply_tranche1.py` (v3_summary gets v3_main and the steps), `apply_v3run.py`
(qc_categories: weak18_* and main_chimera_label), `test_categories_v3.R` (version 3.1 checks), `v3run/job_v3_array.sh`
(default QC_STEPS), README Table 1, CHANGELOG section (`changelog_v31_entry.md`). Patch chain checked locally on dev HEAD:
apply_tranche1 11 ok, apply_tranche2 4 ok, apply_v3run 26 ok, 0 problems.

1. Mac terminal: upload (no images)

```bash
rsync -av --exclude '*.jpg' --exclude '*.png' --exclude '*_full_images' --exclude '__pycache__' ~/data_checks/BIOSCAN_QC_dev/tranche1 ~/data_checks/BIOSCAN_QC_dev/README.md lp20@farm22:/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload/
```

2. Farm: unit tests (small job). Expect every line PASS and "ALL TESTS PASSED" at the end.

```bash
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
mkdir -p /lustre/scratch126/tol/teams/lawniczak/users/lp20/v3_1/logs
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/v3_1
bsub -q normal -n 1 -M 2000 -R "select[mem>2000] rusage[mem=2000]" -o logs/test_v31.%J.out "module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1 && Rscript $U/tranche1/test_categories_v3.R"
grep -c "^PASS" logs/test_v31.*.out
grep "FAIL\|ALL TESTS" logs/test_v31.*.out
```

3. Farm: re-patch the dev clone (only after the tests pass; nothing is committed)

```bash
bash $U/tranche1/v3run/prepare_v31.sh
```

4. Farm: batch list for the new run (new batches are picked up if their folders are in mbrave_batch_data;
check the printed list and that there are no PROBLEMS before --write)

```bash
MBRAVE=/lustre/scratch126/tol/teams/lawniczak/projects/bioscan/bioscan_qc/mbrave_batch_data
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/v3_1
python3 $U/tranche1/v3run/make_inputs.py $MBRAVE .
python3 $U/tranche1/v3run/make_inputs.py $MBRAVE . --write
```

5. Farm: submit (one element per batch, 20 at a time)

```bash
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/v3_1
cp $U/tranche1/v3run/job_v3_array.sh .
N=$(($(wc -l < batches_v3.tsv) - 1))
bsub -J "v31[1-$N]%20" < job_v3_array.sh
bjobs | head
```

6. After the run: commit on tranche1-fixes once the results are checked (not before).

## Version 3.2 (17 Dec 2026): control mosquito rule, full rerun into v3_2

What changed: `control_mosquito.R` (`v3_control_match`: BIN BOLD:AAA3436, mBRAVE name *Anopheles gambiae*, Culicidae
99%+ or *Anopheles* 93%+ identical to the control; `v3_mosquito_excluded`: 200+ control mosquito reads exclude the whole
well), `apply_tranche1.py` (step 2.6 uses both; `mosquito_reads` is the total, new `mosquito_largest_sequence`; new
reason for 16), `categories_v3.R` (category 16 explanation), `test_control_mosquito.R` and
`tests/control_mosquito_test.fasta` (77 sequences, 10 well cases), README (version 3.2 section, step 2.6, Table 1),
CHANGELOG section (`changelog_v32_entry.md`), `v3run/prepare_v32.sh`, `v3run/v32_run_check.py` with the expected lists
in `v3run/v32_expected/`, `v3run/job_v3_array.sh` (refuses to run without the 3.2 code). QC_STEPS are unchanged.
Patch chain checked locally on dev HEAD: apply_tranche1, apply_tranche2 and apply_v3run all ok, 0 problems.

QC v3.1 must be committed first (`prepare_commit_v31.sh`, then commit), so the v3.1 run stays traceable.

1. Mac terminal: upload (no images)

```bash
rsync -av --exclude '*.jpg' --exclude '*.png' --exclude '*_full_images' --exclude '__pycache__' ~/data_checks/BIOSCAN_QC_dev/tranche1 ~/data_checks/BIOSCAN_QC_dev/README.md lp20@farm22:/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload/
```

2. Farm: unit tests (small job). Both must end with "ALL ... TESTS PASSED".

```bash
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
mkdir -p /lustre/scratch126/tol/teams/lawniczak/users/lp20/v3_2/logs
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/v3_2
bsub -q normal -n 1 -M 2000 -R "select[mem>2000] rusage[mem=2000]" -o logs/test_v32.%J.out "module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1 && cd $U/tranche1 && Rscript test_control_mosquito.R && Rscript test_categories_v3.R"
grep "FAIL\|ALL\|matched by" logs/test_v32.*.out
```

3. Farm: re-patch the dev clone (only after the tests pass; nothing is committed)

```bash
bash $U/tranche1/v3run/prepare_v32.sh
```

4. Farm: batch list for the new run

```bash
MBRAVE=/lustre/scratch126/tol/teams/lawniczak/projects/bioscan/bioscan_qc/mbrave_batch_data
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/v3_2
python3 $U/tranche1/v3run/make_inputs.py $MBRAVE .
python3 $U/tranche1/v3run/make_inputs.py $MBRAVE . --write
```

5. Farm: submit (one element per batch, 20 at a time)

```bash
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20/v3_2
cp $U/tranche1/v3run/job_v3_array.sh .
N=$(($(wc -l < batches_v3.tsv) - 1))
bsub -J "v32[1-$N]%20" < job_v3_array.sh
```

6. Farm: check against v3.1 (expected: only the 28 wells with 200+ control mosquito reads move to 16, plus the 15
wells with a newly matched A. gambiae copy; "ALL CHECKS OK")

```bash
module load HGI/softpack/users/jd45/bioinfo_JN/1
cd /lustre/scratch126/tol/teams/lawniczak/users/lp20
python $U/tranche1/v3run/v32_run_check.py v3_1 v3_2 $U/tranche1/v3run/v32_expected v3_2/checks
```

7. After the checks: commit on tranche1-fixes and push the branch (not main).
