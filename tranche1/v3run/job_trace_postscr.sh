#!/bin/bash
#BSUB -J trace_postscr
#BSUB -o trace_postscr_%J.out
#BSUB -e trace_postscr_%J.err
#BSUB -n 1
#BSUB -M 16000
#BSUB -R "select[mem>16000] rusage[mem=16000]"
#BSUB -q normal
# Re-run the script that made the February 2026 results (bioscan_qc/code/QCBioscan_postSCR_v1.Rmd, copied, unchanged)
# on batch23, reading the same mBRAVE folder it read in February (it uses the stop-codon tool's renamed_* files there),
# with a trace of the 85 wells it reported as "Sequencing failed". The mBRAVE folder is only read. Outputs only in
# $U/trace_postscr/batch23.
set -u
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
QC=/lustre/scratch126/tol/teams/lawniczak/projects/bioscan/bioscan_qc
OUT=$U/trace_postscr
B=batch23
module load HGI/softpack/users/jd45/bioinfo_JN/1
mkdir -p "$OUT/$B"
cp "$QC/code/QCBioscan_postSCR_v1.Rmd" "$OUT/QCBioscan_postSCR_v1.Rmd"
md5sum "$OUT/QCBioscan_postSCR_v1.Rmd" > "$OUT/postscr_rmd_md5.txt"
python "$U/tranche1/v3run/trace_feb_lost.py" "$OUT/QCBioscan_postSCR_v1.Rmd" "$U/tranche1/v3run/lost_wells_feb.csv" \
  "$B" "$OUT/$B/qc_traced.Rmd" "$OUT/$B/trace_$B.csv" || exit 1
module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1
export batch_path="$QC/mbrave_batch_data/$B/" output_path="$OUT/$B/" batch_no="$B"
ls "$batch_path"
echo ">>> $B $(date)"
Rscript -e "rmarkdown::render(input = '$OUT/$B/qc_traced.Rmd', output_file = 'traced_$B.html', output_dir = '$OUT/$B', intermediates_dir = '$OUT/$B', knit_root_dir = '$OUT/$B')" \
  || echo "!!! render failed: $B (trace up to the failure is still in trace_$B.csv)"
echo "done $(date)"
