#!/bin/bash
# Get the dev clone ready to commit QC version 3.2 (18 Dec 2026). Run on the farm after the v3.2 run and its check:
#   bash $U/tranche1/v3run/prepare_commit_v32.sh
# 1. copies the final run check (v32_run_check.py) and this script into tranche1/v3run/;
# 2. adds the v3.2 run entry to CHANGELOG.md (once only), at the end of the version 3.2 section;
# 3. shows git status and the size of the changes. Nothing is committed.
set -euo pipefail
R=/lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
cd "$R"
[ "$(git rev-parse --abbrev-ref HEAD)" = "tranche1-fixes" ] || { echo "Not on tranche1-fixes: stopping"; exit 1; }
grep -q "v3_control_match" QCBioscan_rerun.Rmd || { echo "The Rmd has no version 3.2 code: run prepare_v32.sh first"; exit 1; }
cp "$U"/tranche1/v3run/v32_run_check.py "$U"/tranche1/v3run/prepare_commit_v32.sh tranche1/v3run/
cp "$U"/tranche1/changelog_v32_run_entry.md tranche1/
python3 - "$U/tranche1/changelog_v32_run_entry.md" <<'PY'
import sys
entry = open(sys.argv[1]).read().strip() + "\n\n"
t = open("CHANGELOG.md").read()
if "QC v3.2 full rerun (17" in t:
    sys.exit("CHANGELOG already has the v3.2 run entry: not added again")
if "## Version 3.2 (agreed 17 Dec 2026" not in t:
    sys.exit("CHANGELOG has no version 3.2 section: run prepare_v32.sh first")
a = "## Version 3.1 (agreed 16 Dec 2026"
if a not in t:
    sys.exit("anchor not found in CHANGELOG.md: run entry not added")
open("CHANGELOG.md", "w").write(t.replace(a, entry + a, 1))
print("CHANGELOG: v3.2 run entry added")
PY
echo "--- git status"; git status --short
echo "--- changes (lines)"; git --no-pager diff --stat | tail -3
