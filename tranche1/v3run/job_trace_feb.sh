#!/bin/bash
#BSUB -J trace_feb_lost
#BSUB -o trace_feb_lost_%J.out
#BSUB -e trace_feb_lost_%J.err
#BSUB -n 1
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000]"
#BSUB -q normal
# Re-run the February 2026 QC report (main branch, unchanged) on batch23, batch7 and batch22 with a trace of the
# 111 wells it reported as "Sequencing failed" that QC v3 categorises. Outputs only in $U/trace_feb/<batch>.
set -u
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
REPO=/lustre/scratch126/tol/teams/lawniczak/users/lp20/BIOSCAN_QC
V3=/lustre/scratch126/tol/teams/lawniczak/users/lp20/v3_full   # <batch>/input = links to the raw mBRAVE files only (make_inputs.py)
OUT=$U/trace_feb
module load HGI/softpack/users/jd45/bioinfo_JN/1
mkdir -p "$OUT"
git -C "$REPO" rev-parse main > "$OUT/feb_rmd_commit.txt"
git -C "$REPO" show main:QCBioscan_rerun.Rmd > "$OUT/QCBioscan_rerun_main.Rmd"
for B in batch23 batch7 batch22; do
  mkdir -p "$OUT/$B"
  python "$U/tranche1/v3run/trace_feb_lost.py" "$OUT/QCBioscan_rerun_main.Rmd" "$U/tranche1/v3run/lost_wells_feb.csv" \
    "$B" "$OUT/$B/qc_traced.Rmd" "$OUT/$B/trace_$B.csv" || exit 1
done
module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1
for B in batch23 batch7 batch22; do
  export batch_path="$V3/$B/input/" output_path="$OUT/$B/" batch_no="$B"
  ls "$batch_path"
  echo ">>> $B $(date)"
  Rscript -e "rmarkdown::render(input = '$OUT/$B/qc_traced.Rmd', output_file = 'traced_$B.html', output_dir = '$OUT/$B', intermediates_dir = '$OUT/$B', knit_root_dir = '$OUT/$B')" \
    || echo "!!! render failed: $B (trace up to the failure is still in trace_$B.csv)"
done
echo "done $(date)"
