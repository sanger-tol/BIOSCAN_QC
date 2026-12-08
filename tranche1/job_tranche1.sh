#!/bin/bash
# Tranche 1 (QC version 3.0 category fixes): render the patched QC on COPIES of three batches and compare with
# (a) the Feb 2026 rerun and (b) dev HEAD before tranche 1. The mBRAVE originals are never touched: each batch
# uses the copy already in bip_qc_test/<batch>/baseline. Batches run one after another (the QC writes
# /tmp/env_vars.txt, so two renders must not share a node at the same time). About 6-7 hours in total.
# Submit from bip_qc_test with no conda environment active:  bsub < job_tranche1.sh
#BSUB -J qc_tranche1
#BSUB -q normal
#BSUB -n 1
#BSUB -R "select[mem>4000] rusage[mem=4000] span[hosts=1]"
#BSUB -M 4000
#BSUB -o logs/tranche1.%J.out
#BSUB -e logs/tranche1.%J.err

set -uo pipefail
WORK="${WORK:-/lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_qc_test}"   # pilot: WORK=.../v3_pilot
REPO=/lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
FEB=/lustre/scratch126/tol/teams/lawniczak/projects/bioscan/bioscan_qc/qc_reports_rerun_Feb2026
cd "$WORK"
mkdir -p rmd logs

# the patched working copy on branch tranche1-fixes (not yet committed)
cp "$REPO/QCBioscan_rerun.Rmd" rmd/tranche1.Rmd
grep -q "version 3.0, tranche 1" rmd/tranche1.Rmd || { echo "!!! the dev clone is not patched with tranche 1"; exit 1; }
export QC_VERSION="$(git -C "$REPO" describe --always --dirty) (branch $(git -C "$REPO" rev-parse --abbrev-ref HEAD))"
echo ">>> QC version: $QC_VERSION"

module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1
echo ">>> unit tests $(date)"
Rscript "$U/tranche1/test_categories_v3.R" || { echo "!!! unit tests failed: not rendering"; exit 1; }
[ -f "$U/tranche1/test_plates_v3.R" ] && { Rscript "$U/tranche1/test_plates_v3.R" || { echo "!!! plate tests failed: not rendering"; exit 1; }; }

# Rule set (split agreed 2 Dec 2026): documented = tranche 1a (default), v3 = tranche 1b. Outputs go to qc_t1a / qc_t1b.
#   RULES=documented bsub < job_tranche1.sh        RULES=v3 bsub < job_tranche1.sh
export QC_RULES="${RULES:-documented}"
# Optional 1b steps (agreed 2 Dec 2026), each a measured run:  STEPS=infer15 (1c)   STEPS=infer15,release10 (1d)
#   STEPS=infer15,release10,bip (tranche 2: needs apply_tranche2.py and <batch>/bip_corrected + <batch>/bip)
export QC_STEPS="${STEPS:-}"
case "$QC_RULES" in documented) OUT=qc_t1a ;; v3) OUT=qc_t1b ;; *) echo "!!! RULES must be documented or v3"; exit 1 ;; esac
PREV=""
case "$QC_RULES:$QC_STEPS" in
  documented:) ;;
  v3:) PREV=qc_t1a ;;
  v3:infer15) OUT=qc_t1c; PREV=qc_t1b ;;
  v3:infer15,release10) OUT=qc_t1d; PREV=qc_t1c ;;
  v3:infer15,release10,bip) OUT=qc_t2; PREV=qc_t1d ;;   # tranche 2: BIP-corrected copy, stop-codon step, category 20
  v3:infer5,release10,bip) OUT=qc_v3; PREV=qc_t2 ;;     # full rerun: official rules (inferred names, release, BIP; no 15% cap)
  *) echo "!!! STEPS must be empty, infer15, infer15,release10, infer15,release10,bip or infer5,release10,bip (with RULES=v3)"; exit 1 ;;
esac
# tranche 2 reads the BIP-corrected copy (<batch>/bip_corrected) and BIP's table (<batch>/bip/bip_corrections*.csv)
BIP=0; case ",$QC_STEPS," in *,bip,*) BIP=1 ;; esac
if [ $BIP = 1 ]; then
  grep -q "version 3.0, tranche 2" rmd/tranche1.Rmd || { echo "!!! the dev clone is not patched with tranche 2 (apply_tranche2.py)"; exit 1; }
fi
OUT="${OUTNAME:-$OUT}"   # pilot: OUTNAME=qc_pilotA (never overwrites the test runs)
echo ">>> QC rules: $QC_RULES, steps: ${QC_STEPS:-none} -> <batch>/$OUT"

run() {  # run <batch>
  export batch_path="$WORK/$1/baseline/"
  if [ $BIP = 1 ]; then
    export batch_path="$WORK/$1/bip_corrected/"
    export BIP_CORRECTIONS_DIR="$WORK/$1/bip/"
    ls "$BIP_CORRECTIONS_DIR"/bip_corrections*.csv > /dev/null 2>&1 || { echo "!!! no bip_corrections*.csv in $BIP_CORRECTIONS_DIR"; return 1; }
  fi
  export output_path="$WORK/$1/$OUT/"
  export batch_no="$1"
  rm -f "$batch_path"/renamed_* "$batch_path"/failed_* "$batch_path"/filtered_*
  rm -rf "$output_path" && mkdir -p "$output_path"
  echo ">>> render $1 $(date)"
  Rscript -e "rmarkdown::render(input = '$WORK/rmd/tranche1.Rmd', output_format = 'html_document', output_file = paste0('QCBioscan_rerun_', Sys.getenv('batch_no'), '.html'), output_dir = Sys.getenv('output_path'), intermediates_dir = Sys.getenv('output_path'), knit_root_dir = Sys.getenv('output_path'))" \
    || { echo "!!! render failed: $1"; return 1; }
}

# smallest batch first: stop if it fails, so a problem does not cost three renders.
# To re-run only some batches:  BATCHES="batch43_0 batch61" bsub < job_tranche1.sh
BATCHES="${BATCHES:-batch43_0 batch10 batch61}"
first=1
for L in $BATCHES; do
  if [ $first = 1 ]; then run $L || exit 1; first=0; else run $L; fi
done

module load HGI/softpack/users/jd45/bioinfo_JN/1   # Python with pandas (the R softpack has none)
for L in $BATCHES; do
  [ -f "$L/$OUT/qc_categories_$L.csv" ] || { echo "!!! no output for $L"; continue; }
  echo "=== $L: February 2026 rerun vs $OUT"
  [ -d "$FEB/$L" ] && python "$U/tranche1/compare_tranche1.py" "$FEB/$L" "$L/$OUT" "$L" feb2026 \
                   || echo "!!! no Feb 2026 rerun folder for $L"
  for D in qc_sec_fix qc_dev; do   # dev HEAD before tranche 1 (batch43_0 / batch10: qc_sec_fix, batch61: qc_dev)
    [ -d "$L/$D" ] && python "$U/tranche1/compare_tranche1.py" "$L/$D" "$L/$OUT" "$L" devhead
  done
  # the step before this one, once it exists: the effect of this step alone (1a vs 1b, 1b vs 1c, 1c vs 1d, 1d vs 2)
  if [ -n "$PREV" ] && [ -f "$L/$PREV/qc_categories_$L.csv" ]; then
    echo "=== $L: $PREV vs $OUT (this step only)"
    python "$U/tranche1/compare_tranche1.py" "$L/$PREV" "$L/$OUT" "$L" "${PREV#qc_}"
  fi
done
echo "Finished $(date)"
