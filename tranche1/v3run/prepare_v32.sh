#!/bin/bash
# Put QC version 3.2 (control mosquito rule) into the dev clone (17 Dec 2026). Run on the farm after the upload from
# the Mac, AFTER QC v3.1 is committed (prepare_commit_v31.sh, then git commit):
#   bash $U/tranche1/v3run/prepare_v32.sh
# 1. rebuilds the committed Rmd from 1311cf6 with the committed patch scripts and checks it is identical (proves the recipe);
# 2. builds the new Rmd with the uploaded scripts (control_mosquito.R and apply_tranche1.py changed for 3.2);
# 3. only if both checks pass: puts the new Rmd, scripts, test data, README and the CHANGELOG entry in the dev clone.
# Nothing is committed: shows git status and the size of the changes.
set -euo pipefail
R=/lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
T=$(mktemp -d /tmp/lp20_v32.XXXX)
cd "$R"
[ "$(git rev-parse --abbrev-ref HEAD)" = "tranche1-fixes" ] || { echo "Not on tranche1-fixes: stopping"; exit 1; }
git show HEAD:QCBioscan_rerun.Rmd > "$T/committed.Rmd"   # to a file: grep -q on a pipe fails under pipefail
grep -q "v3_hold18" "$T/committed.Rmd" || { echo "QC v3.1 is not committed yet: commit it first"; exit 1; }
git show 1311cf6:QCBioscan_rerun.Rmd > "$T/base.Rmd"
mkdir -p "$T/old" "$T/new"
for f in apply_tranche1.py apply_tranche2.py apply_v3run.py categories_v3.R plates_v3.R control_mosquito.R; do
  git show HEAD:tranche1/$f > "$T/old/$f" 2>/dev/null || true
  cp "$U/tranche1/$f" "$T/new/$f"
done
for v in old new; do
  python3 "$T/$v/apply_tranche1.py" "$T/base.Rmd" "$T/$v.t1.Rmd" > "$T/$v.log"
  python3 "$T/$v/apply_tranche2.py" "$T/$v.t1.Rmd" "$T/$v.t2.Rmd" >> "$T/$v.log"
  python3 "$T/$v/apply_v3run.py" "$T/$v.t2.Rmd" "$T/$v.Rmd" >> "$T/$v.log"
  echo "$v: $(grep -c '\[ok\]' "$T/$v.log") steps ok, $(grep -c -i 'expected\|problem' "$T/$v.log") problems"
done
if cmp -s "$T/old.Rmd" "$T/committed.Rmd"; then echo "CHECK 1 OK: committed Rmd rebuilt exactly from 1311cf6"
else echo "CHECK 1 FAILED: committed Rmd differs from the rebuild; nothing changed"; diff "$T/old.Rmd" "$T/committed.Rmd" | head -10; exit 1; fi
for k in v3_control_match v3_mosquito_excluded removed_mosquito_200 mosquito_largest_sequence v3_hold18 release_inferred main_chimera_label "version 3.0, full rerun"; do
  grep -q "$k" "$T/new.Rmd" || { echo "CHECK 2 FAILED: $k missing in the new Rmd; nothing changed"; exit 1; }
done
echo "CHECK 2 OK: new Rmd has the version 3.2 control mosquito rule and all version 3.1 steps"
echo "--- difference committed Rmd -> new (lines): $(diff "$T/committed.Rmd" "$T/new.Rmd" | grep -c '^[<>]' || true)"
cp "$T/new.Rmd" QCBioscan_rerun.Rmd
cp "$U"/tranche1/{apply_tranche1.py,categories_v3.R,control_mosquito.R,test_control_mosquito.R} tranche1/
cp "$U/tranche1/tests/control_mosquito_test.fasta" tranche1/tests/
cp "$U"/tranche1/v3run/{prepare_v32.sh,job_v3_array.sh,v32_run_check.py} tranche1/v3run/
mkdir -p tranche1/v3run/v32_expected && cp "$U"/tranche1/v3run/v32_expected/*.csv tranche1/v3run/v32_expected/
cp "$U/tranche1/changelog_v32_entry.md" tranche1/
cp "$U/tranche1/HOW_TO_RUN.md" tranche1/
cp "$U/README.md" README.md
python3 - "$U/tranche1/changelog_v32_entry.md" <<'PY'
import sys
entry = open(sys.argv[1]).read().strip() + "\n\n"
t = open("CHANGELOG.md").read()
if "## Version 3.2 (agreed 17 Dec 2026" in t:
    sys.exit("CHANGELOG already has the version 3.2 section: not added again")
a = "## Version 3.1 (agreed 16 Dec 2026"
if a not in t:
    sys.exit("anchor not found in CHANGELOG.md: version 3.2 section not added")
open("CHANGELOG.md", "w").write(t.replace(a, entry + a, 1))
print("CHANGELOG: version 3.2 section added")
PY
echo "--- git status"; git status --short
echo "Done: dev clone has version 3.2 (not committed). Work files in $T"
