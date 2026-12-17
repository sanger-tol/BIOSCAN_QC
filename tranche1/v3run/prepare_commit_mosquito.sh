#!/bin/bash
# Put the control-mosquito change, image check 8 and the updated README / Figure 5 into the dev clone, and add the
# CHANGELOG entry. Nothing is committed: shows git status and the README / CHANGELOG differences for checking.
#   bash $U/tranche1/v3run/prepare_commit_mosquito.sh
set -euo pipefail
R=/lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
cd "$R"
grep -q "v3_control_identity" QCBioscan_rerun.Rmd || { echo "Rmd not re-patched: run repatch_mosquito.sh first"; exit 1; }
cp "$U/README.md" README.md
mkdir -p docs/figures && cp "$U/docs/figures/release_rule_10pct.png" docs/figures/
mkdir -p tranche1/samefamily_test
cp "$U/tranche1/samefamily_test/image_check8.csv" "$U/tranche1/samefamily_test/image_check8_scoring.csv" \
   "$U/tranche1/samefamily_test/make_image_check8.py" tranche1/samefamily_test/
python3 - "$U/tranche1/changelog_mosquito_entry.md" <<'PY'
import sys
entry = open(sys.argv[1]).read().strip() + "\n\n"
t = open("CHANGELOG.md").read()
if "Control mosquito flagged and ignored again" in t:
    sys.exit("CHANGELOG already has the entry: not added again")
anchor = "**Full rerun batch list (8 Dec 2026)"
if anchor not in t:
    sys.exit("anchor not found in CHANGELOG.md: entry not added")
open("CHANGELOG.md", "w").write(t.replace(anchor, entry + anchor, 1))
print("CHANGELOG entry added")
PY
echo "--- git status"; git status --short
echo "--- README changes"; git diff README.md | grep '^[-+]' | grep -v '^[-+][-+]' | cut -c1-200
echo "--- CHANGELOG: lines added $(git diff CHANGELOG.md | grep -c '^+[^+]')"
