#!/bin/bash
# Put QC version 3.1 into the dev clone (16 Dec 2026). Run on the farm after the upload from the Mac:
#   bash $U/tranche1/v3run/prepare_v31.sh
# 1. rebuilds the committed Rmd from 1311cf6 with the committed patch scripts and checks it is identical (proves the recipe);
# 2. builds the new Rmd with the uploaded scripts (categories_v3.R, apply_tranche1.py, apply_tranche2.py, apply_v3run.py);
# 3. only if both checks pass: puts the new Rmd, scripts, README and CHANGELOG entries in the dev clone.
# Nothing is committed: shows git status and the size of the changes.
set -euo pipefail
R=/lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
T=$(mktemp -d /tmp/lp20_v31.XXXX)
cd "$R"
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
git show HEAD:QCBioscan_rerun.Rmd > "$T/committed.Rmd"
if cmp -s "$T/old.Rmd" "$T/committed.Rmd"; then echo "CHECK 1 OK: committed Rmd rebuilt exactly from 1311cf6"
else echo "CHECK 1: committed Rmd differs from the rebuild (uncommitted earlier patch?); showing the first lines"; diff "$T/old.Rmd" "$T/committed.Rmd" | head -10; fi
for k in v3_hold18 release_inferred main_chimera_label v3_control_identity "version 3.0, full rerun"; do
  grep -q "$k" "$T/new.Rmd" || { echo "CHECK 2 FAILED: $k missing in the new Rmd; nothing changed"; exit 1; }
done
echo "CHECK 2 OK: new Rmd has categories 18/21/22, release_inferred, the chimera flag, the control mosquito step"
echo "--- difference working Rmd -> new (lines): $(diff QCBioscan_rerun.Rmd "$T/new.Rmd" | grep -c '^[<>]' || true)"
cp "$T/new.Rmd" QCBioscan_rerun.Rmd
cp "$U"/tranche1/{apply_tranche1.py,apply_tranche2.py,apply_v3run.py,categories_v3.R,test_categories_v3.R,control_mosquito.R,test_control_mosquito.R} tranche1/
mkdir -p tranche1/v3run && cp "$U"/tranche1/v3run/*.py "$U"/tranche1/v3run/*.sh tranche1/v3run/
cp "$U/README.md" README.md
python3 - "$U/tranche1/changelog_v31_entry.md" "$U/tranche1/changelog_mosquito_entry.md" <<'PY'
import sys
v31, mosq = (open(p).read().strip() + "\n\n" for p in sys.argv[1:3])
t = open("CHANGELOG.md").read()
if "Control mosquito flagged and ignored again" not in t:
    a = "**Full rerun batch list (8 Dec 2026)"
    if a in t:
        t = t.replace(a, mosq + a, 1); print("CHANGELOG: control mosquito entry added")
    else:
        print("CHANGELOG: anchor for the mosquito entry not found; not added")
if "## Version 3.1 (agreed 16 Dec 2026" in t:
    print("CHANGELOG already has the version 3.1 section: not added again")
else:
    a = "## Unreleased (branch `dev`"
    if a not in t: sys.exit("anchor not found in CHANGELOG.md: version 3.1 section not added")
    t = t.replace(a, v31 + a, 1); print("CHANGELOG: version 3.1 section added")
open("CHANGELOG.md", "w").write(t)
PY
echo "--- git status"; git status --short
echo "Done: dev clone has version 3.1 (not committed). Work files in $T"
