#!/bin/bash
# QC version 3.0 full rerun: one LSF array element per batch (BIP -> QC -> image flags -> comparison with Feb 2026).
# Batches come from a list made by make_inputs.py (batches_v3.tsv, or batches_pilot.tsv for the pilot); element N
# runs line N+1. Every batch has its own folder, its own copy of the QC script and its own temporary files, so
# elements can run in parallel. The mBRAVE originals are only read (input/ and splits/ hold symbolic links).
#
# Submit from the run folder, giving the array size and how many may run at once, e.g. for the pilot:
#   LIST=batches_pilot.tsv bsub -J "v3pilot[1-5]%5" < job_v3_array.sh
# Per batch it writes <run>/<batch>/bip_work, bip_corrected, bip, rmd, qc_v3 and logs/v3.<job>.<index>.out
#BSUB -q normal
#BSUB -n 2
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
#BSUB -M 8000
#BSUB -o logs/v3.%J.%I.out
#BSUB -e logs/v3.%J.%I.err

set -uo pipefail
RUN="${RUN:-$PWD}"
LIST="${LIST:-batches_v3.tsv}"
REPO=/lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
FEB=/lustre/scratch126/tol/teams/lawniczak/projects/bioscan/bioscan_qc/qc_reports_rerun_Feb2026
BIPDIR=/lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_comparison
BIP2=$BIPDIR/bip2_v110_patched.py
REF=$BIPDIR/BIP_ref/reference_seqs_327K.fasta
export BIP_LEN_MAX=673
R_MOD=HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1
PY_MOD=HGI/softpack/users/jd45/bioinfo_JN/1

I="${LSB_JOBINDEX:?run as an array job}"
LINE=$(sed -n "$((I + 1))p" "$RUN/$LIST")
B=$(echo "$LINE" | cut -f1); NSPLIT=$(echo "$LINE" | cut -f4); CMP_ONLY=$(echo "$LINE" | cut -f5)
[ -n "$B" ] || { echo "!!! no line $((I + 1)) in $LIST"; exit 1; }
W="$RUN/$B"
echo ">>> $B (element $I, $NSPLIT splits, comparison only: $CMP_ONLY) on $(hostname) $(date)"
grep -q "version 3.0, full rerun" "$REPO/QCBioscan_rerun.Rmd" || { echo "!!! the dev clone is not patched for the full rerun"; exit 1; }
grep -q "v3_control_match" "$REPO/QCBioscan_rerun.Rmd" || { echo "!!! the dev clone does not have QC version 3.2 (control mosquito rule): run prepare_v32.sh"; exit 1; }
[ -d "$W/input" ] || { echo "!!! $W/input missing: run make_inputs.py --write first"; exit 1; }
[ -d "$W/qc_v3" ] && { echo "!!! $W/qc_v3 already exists: not overwriting (move it away to re-run)"; exit 1; }

# ---- 1. BIP, per split, 5+ read sequences only --------------------------------------------------------------------
module load "$PY_MOD"
mkdir -p "$W/bip_work" "$W/bip_corrected" "$W/bip"
cp "$U"/tranche1/bip_scripts/{prepare_batch.py,apply_bip.py,stopcodon.py} "$W/bip_work/"
git -C "$BIPDIR/BIP_v110" rev-parse HEAD > "$W/bip/bip_commit.txt"
for ((s = 0; s < NSPLIT; s++)); do
  S="s$s"
  ( cd "$W/bip_work" && python prepare_batch.py "$W/splits/$S" "$W/bip_work" "$S" --min-reads 5 ) || { echo "!!! BIP prepare failed: $B $S"; exit 1; }
  mkdir -p "$W/bip_work/$S/bip/out"
  if [ -s "$W/bip_work/$S/bip/flagged.fasta" ]; then
    ( cd "$W/bip_work/$S/bip/out" && python "$BIP2" ../flagged.fasta "$REF" 640,673 > bip_log.txt 2>&1 ) || { echo "!!! BIP failed: $B $S"; exit 1; }
  fi
  ( cd "$W/bip_work" && python apply_bip.py "$W/bip_work" "$S" ) || { echo "!!! apply_bip failed: $B $S"; exit 1; }
  cp "$W/bip_work/$S/corrected/"* "$W/bip_corrected/"
  cp "$W/bip_work/$S/bip/bip_corrections.csv" "$W/bip/bip_corrections_$S.csv"
done
echo "bip_corrected: $(ls $W/bip_corrected/*.fas | wc -l) fas, $(ls $W/bip_corrected/*.tsv | wc -l) tsv, $(ls $W/bip_corrected/*_stats.txt | wc -l) stats"

# ---- 2. QC render ------------------------------------------------------------------------------------------------
module load "$R_MOD"
mkdir -p "$W/rmd" "$W/qc_v3"
cp "$REPO/QCBioscan_rerun.Rmd" "$W/rmd/qc.Rmd"
export QC_VERSION="$(git -C "$REPO" describe --always --dirty --tags) (branch $(git -C "$REPO" rev-parse --abbrev-ref HEAD))"
# version 3.1 (16 Dec 2026): official steps, unchanged in version 3.2 (the control mosquito rule is not a step);
# QC_STEPS can be set when submitting to run another set
export QC_RULES=v3 QC_STEPS="${QC_STEPS:-infer5,cap15,release10,release_inferred,bip,quarter18,split19}" BIP_CORRECTIONS_DIR="$W/bip/"
export batch_path="$W/bip_corrected/" output_path="$W/qc_v3/" batch_no="$B"
export V3_TOOLS="$U/tranche1"   # flag_for_images.py and generate_plates.py, run from the report (system python3, standard library only)
echo ">>> render $B $(date); QC $QC_VERSION; steps $QC_STEPS"
Rscript -e "rmarkdown::render(input = '$W/rmd/qc.Rmd', output_format = 'html_document', output_file = paste0('QCBioscan_v3_', Sys.getenv('batch_no'), '.html'), output_dir = Sys.getenv('output_path'), intermediates_dir = Sys.getenv('output_path'), knit_root_dir = Sys.getenv('output_path'))" \
  || { echo "!!! render failed: $B"; exit 1; }

# ---- 3. comparison with the Feb 2026 rerun (image flags and viewers are made inside the report) -----------------
module load "$PY_MOD"
ls "$W/qc_v3/${B}_image_flags.csv" > /dev/null 2>&1 || echo "!!! no image flags for $B (see the Image checks part of the report)"
if [ -d "$FEB/$B" ]; then   # batches whose name differs from Feb 2026 (merged groups, batch64_wasp_removed) go to the concordance step
  echo "=== $B: February 2026 rerun vs qc_v3"
  python "$U/tranche1/compare_tranche1.py" "$FEB/$B" "$W/qc_v3" "$B" feb2026 || echo "!!! comparison failed: $B"
else
  echo "(no single Feb 2026 folder for $B: compared in the concordance step)"
fi
echo ">>> done $B $(date)"
