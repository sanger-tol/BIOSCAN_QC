#!/bin/bash
# Pilot A, step 1: BIP v1.1.0 on the 5 pilot batches, 5+ read sequences only, into a NEW folder (v3_pilot).
# The mBRAVE originals are only read; earlier test folders (bip_qc_test, bip_qc_test_v110) are not touched.
# Per batch: prepare_batch.py --min-reads 5 (copies the raw mBRAVE files, flags stop codons) -> BIP -> apply_bip.py
# (corrected copy + bip/bip_corrections.csv). batch61 has 4 splits: each split separately, then the 4 corrected
# splits side by side in batch61/bip_corrected (as in the tranche 2 test).
# Submit from v3_pilot:  bsub < job_pilot_bip.sh      (about 30-60 minutes)
#BSUB -J v3_pilot_bip
#BSUB -q normal
#BSUB -n 2
#BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
#BSUB -M 8000
#BSUB -o logs/pilot_bip.%J.out
#BSUB -e logs/pilot_bip.%J.err

set -euo pipefail
WORK=/lustre/scratch126/tol/teams/lawniczak/users/lp20/v3_pilot
U=/lustre/scratch126/tol/teams/lawniczak/users/lp20/tranche1_upload
MBRAVE=/lustre/scratch126/tol/teams/lawniczak/projects/bioscan/bioscan_qc/mbrave_batch_data
SPLIT61=/lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_qc_test/mbrave_split_links
BIPDIR=/lustre/scratch126/tol/teams/lawniczak/users/lp20/bip_comparison
BIP2=$BIPDIR/bip2_v110_patched.py
REF=$BIPDIR/BIP_ref/reference_seqs_327K.fasta
COI_LENGTHS=640,673
export BIP_LEN_MAX=673

module load HGI/softpack/users/jd45/bioinfo_JN/1
echo "Started $(date) on $(hostname)"; python --version; which vsearch
test -s "$REF"; test -s "$BIP2"
cd "$WORK"
cp "$U"/tranche1/bip_scripts/{prepare_batch.py,apply_bip.py,stopcodon.py} "$WORK"/
git -C "$BIPDIR/BIP_v110" rev-parse HEAD > "$WORK/bip_commit.txt"

run_one () {   # $1 = mBRAVE folder, $2 = label
  echo ">>> $2 $(date)"
  [ -d "$2" ] && { echo "!!! $WORK/$2 already exists: not overwriting"; return 1; }
  python prepare_batch.py "$1" "$WORK" "$2" --min-reads 5
  mkdir -p "$2/bip/out"
  ( cd "$2/bip/out" && python "$BIP2" ../flagged.fasta "$REF" "$COI_LENGTHS" > bip_log.txt 2>&1 )
  tail -5 "$2/bip/out/bip_log.txt"
  python apply_bip.py "$WORK" "$2"
}

for b in batch3 batch10 batch18 batch23; do
  run_one "$MBRAVE/$b" "$b"
  ln -s corrected "$b/bip_corrected"
done
for s in 0 1 2 3; do run_one "$SPLIT61/batch61_s$s" "batch61_s$s"; done
mkdir -p batch61/bip_corrected batch61/bip
for s in 0 1 2 3; do
  cp batch61_s$s/corrected/* batch61/bip_corrected/
  cp batch61_s$s/bip/bip_corrections.csv batch61/bip/bip_corrections_s$s.csv
done
echo "=== file check (QC needs 1 or 4 of each)"
for b in batch3 batch10 batch18 batch23 batch61; do
  echo "$b: $(ls $b/bip_corrected/*.fas | wc -l) fas, $(ls $b/bip_corrected/*.tsv | wc -l) tsv, $(ls $b/bip_corrected/*_stats.txt | wc -l) stats"
done
echo "Finished $(date)"
