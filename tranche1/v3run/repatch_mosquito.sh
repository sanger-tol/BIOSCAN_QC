#!/bin/bash
# Re-patch the dev clone's QCBioscan_rerun.Rmd with the control mosquito change (10 Dec 2026). Run on the farm:
#   bash $U/tranche1/v3run/repatch_mosquito.sh
# 1. rebuilds the committed Rmd from 1311cf6 with the committed patch scripts and checks it is identical (proves the
#    recipe); 2. builds the new Rmd with the new apply_tranche1.py and control_mosquito.R; 3. shows the difference;
# 4. only if both checks pass: puts the new Rmd and the new scripts in the dev clone (nothing committed).
set -euo pipefail
R=/lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
T=$(mktemp -d /tmp/lp20_repatch.XXXX)
cd "$R"
git show 1311cf6:QCBioscan_rerun.Rmd > "$T/base.Rmd"
mkdir -p "$T/old" "$T/new"
for f in apply_tranche1.py apply_tranche2.py apply_v3run.py categories_v3.R plates_v3.R; do git show HEAD:tranche1/$f > "$T/old/$f"; done
cp "$T/old/"* "$T/new/"
cp "$U/tranche1/apply_tranche1.py" "$U/tranche1/control_mosquito.R" "$T/new/"
for v in old new; do
  python3 "$T/$v/apply_tranche1.py" "$T/base.Rmd" "$T/$v.t1.Rmd" > "$T/$v.log"
  python3 "$T/$v/apply_tranche2.py" "$T/$v.t1.Rmd" "$T/$v.t2.Rmd" >> "$T/$v.log"
  python3 "$T/$v/apply_v3run.py" "$T/$v.t2.Rmd" "$T/$v.Rmd" >> "$T/$v.log"
  echo "$v: $(grep -c '\[ok\]' "$T/$v.log") steps ok, $(grep -c -i 'expected\|problem' "$T/$v.log") problems"
done
git show HEAD:QCBioscan_rerun.Rmd > "$T/committed.Rmd"
if cmp -s "$T/old.Rmd" "$T/committed.Rmd"; then echo "CHECK 1 OK: committed Rmd rebuilt exactly from 1311cf6"; else echo "CHECK 1 FAILED: committed Rmd differs from the rebuild; nothing changed"; diff "$T/old.Rmd" "$T/committed.Rmd" | head -20; exit 1; fi
echo "--- difference committed -> new (lines):"; diff "$T/old.Rmd" "$T/new.Rmd" | grep -c '^[<>]' || true
diff "$T/old.Rmd" "$T/new.Rmd" | grep '^[<>]' | cut -c1-140 | tail -8 || true
grep -q "v3_control_identity" "$T/new.Rmd" && grep -q "version 3.0, full rerun" "$T/new.Rmd" || { echo "CHECK 2 FAILED"; exit 1; }
echo "CHECK 2 OK: new Rmd has the control mosquito step and the full-rerun patch"
cp "$T/new.Rmd" QCBioscan_rerun.Rmd
cp "$U/tranche1/apply_tranche1.py" "$U/tranche1/control_mosquito.R" "$U/tranche1/test_control_mosquito.R" tranche1/
mkdir -p tranche1/tests && cp "$U/tranche1/tests/control_mosquito_test.fasta" tranche1/tests/
git status --short
echo "Done: dev clone re-patched (not committed). Work files in $T"
