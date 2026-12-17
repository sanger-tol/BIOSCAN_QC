#!/bin/bash
# Get the dev clone ready to commit QC version 3.1 (17 Dec 2026). Run on the farm after the upload from the Mac:
#   bash $U/tranche1/v3run/prepare_commit_v31.sh
# 1. copies the run-check scripts (v31_run_check.py, v31_barcode_check.py) into tranche1/v3run/;
# 2. adds the v3.1 run entry to CHANGELOG.md (once only), under the version 3.1 section;
# 3. adds .DS_Store to .gitignore so Mac files are never committed;
# 4. shows git status and the size of the changes. Nothing is committed.
set -euo pipefail
R=/lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
cd "$R"
git rev-parse --abbrev-ref HEAD | grep -qx "tranche1-fixes" || { echo "Not on tranche1-fixes: stopping"; exit 1; }
grep -q "v3_hold18" QCBioscan_rerun.Rmd || { echo "The Rmd has no version 3.1 code: run prepare_v31.sh first"; exit 1; }
mkdir -p tranche1/v3run
cp "$U"/tranche1/v3run/v31_run_check.py "$U"/tranche1/v3run/v31_barcode_check.py "$U"/tranche1/v3run/prepare_commit_v31.sh tranche1/v3run/
cp "$U"/tranche1/HOW_TO_RUN.md tranche1/
grep -qx ".DS_Store" .gitignore 2>/dev/null || echo ".DS_Store" >> .gitignore
rm -f tranche1/.DS_Store
python3 - "$U/tranche1/changelog_v31_run_entry.md" <<'PY'
import sys
entry = open(sys.argv[1]).read().strip() + "\n\n"
t = open("CHANGELOG.md").read()
if "QC v3.1 full rerun (job 797725" in t:
    sys.exit("CHANGELOG already has the run entry: not added again")
a = "### Checks behind version 3.1"
if a not in t:
    sys.exit("anchor not found in CHANGELOG.md: run entry not added")
open("CHANGELOG.md", "w").write(t.replace(a, entry + a, 1))
print("CHANGELOG: v3.1 run entry added")
PY
echo "--- git status"; git status --short
echo "--- changes (lines)"; git --no-pager diff --stat | tail -3
