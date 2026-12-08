"""
Step 1. Copy one batch's raw mBRAVE files into a test folder and flag every sequence with a stop codon.

    python prepare_batch.py <mbrave batch folder> <work folder> <label> [--min-reads N]

--min-reads N (version 3.0 full rerun: 5): only sequences with N or more reads are sent to BIP; weaker ones are
recorded in flags.csv but not flagged (agreed 6 Dec 2026: BIP for 5+ read sequences only). Default 0 = all, as in
the earlier tests.

Never writes to the mBRAVE folder. Creates:
    <work>/<label>/baseline/     copy of the raw mBRAVE files (.tsv, .fas, umi stats), unchanged
    <work>/<label>/corrected/    same files; the .fas is written later by apply_bip.py
    <work>/<label>/bip/flagged.fasta   sequences with no stop-free reading frame (BIP input)
    <work>/<label>/bip/flags.csv       one row per sequence in the batch
"""
import csv
import os
import shutil
import sys

from stopcodon import has_stop_free_orf, mbrave_fields, raw_mbrave_files, read_fasta, write_fasta


def main(src, work, label, min_reads=0):
    fas, tsv, stats = raw_mbrave_files(src)
    if len(fas) != 1 or len(tsv) != 1 or len(stats) != 3:
        sys.exit(f"{src}: expected 1 .fas, 1 network .tsv and 3 umi stats files, found {fas} {tsv} {stats}")
    root = os.path.join(work, label)
    for sub in ("baseline", "corrected", "bip"):
        os.makedirs(os.path.join(root, sub), exist_ok=True)
    for name in tsv + stats:
        for sub in ("baseline", "corrected"):
            shutil.copy2(os.path.join(src, name), os.path.join(root, sub, name))
    shutil.copy2(os.path.join(src, fas[0]), os.path.join(root, "baseline", fas[0]))

    recs = read_fasta(os.path.join(src, fas[0]))
    flagged, rows = [], []
    for i, (h, s) in enumerate(recs):
        ok = has_stop_free_orf(s)
        key = f"S{i:06d}"
        m = mbrave_fields(h)
        try:
            reads = float(m.get("rep_count") or 0)
        except ValueError:
            reads = 0
        sent = (not ok) and reads >= min_reads
        rows.append({"key": key, "label": label, "fas_file": fas[0], **m, "length": len(s),
                     "has_stop_free_orf": ok, "sent_to_bip": sent, "header": h})
        if sent:
            # BIP needs a '|' in the header; keep it to exactly three fields
            flagged.append((f"{key}|{label}|{m['pid']}", s.upper()))
    write_fasta(os.path.join(root, "bip", "flagged.fasta"), flagged)
    with open(os.path.join(root, "bip", "flags.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{label}: {len(recs)} sequences, {len(flagged)} sent to BIP (stop codon in every frame, enough reads) -> bip/flagged.fasta")


if __name__ == "__main__":
    mr = int(sys.argv[sys.argv.index("--min-reads") + 1]) if "--min-reads" in sys.argv else 0
    main(sys.argv[1], sys.argv[2], sys.argv[3], mr)
