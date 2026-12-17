"""
Equal-read ties (16 Dec 2026). Reads only.

    python3 BIOSCAN_QC_dev/tranche1/v3run/equal_read_ties.py      (run from data_checks on the Mac)

A tie = an other sequence with 5+ reads that has as many reads as the main sequence (other_sequences_<batch>.csv, class
real, reads >= main_reads), so which one is the specimen was decided by order, not reads. Split by whether the two are
within 2% (same barcode) and whether the main is at mBRAVE's 250-read cap (both capped: the real counts are unknown).
Wells of all 74 batches of v3_full2, with their QC v3.1 (estimated) category. Writes v3_full2/ties/equal_read_ties.csv.
"""
import glob
import os

import pandas as pd

os.makedirs("v3_full2/ties", exist_ok=True)
w = pd.read_csv("v3_full2/v31_estimate/wells_v31.csv.gz", dtype=str)
R = []
for f in sorted(glob.glob("v3_full2/*/qc_v3/other_sequences_*.csv")):
    b = f.split("/")[1]
    if b == "PCR1_volume_test":
        continue
    o = pd.read_csv(f, dtype=str, keep_default_na=False,
                    usecols=["pid", "Contig_ID", "class", "reads", "main_reads", "within_2pct", "pass_reason", "distance_pct"])
    o = o[o["class"] == "real"].copy()
    o["reads"] = pd.to_numeric(o.reads); o["main_reads"] = pd.to_numeric(o.main_reads)
    R.append(o[o.reads >= o.main_reads].assign(batch=b))
t = pd.concat(R).merge(w.drop(columns="main_reads"), on=["batch", "pid"], how="left")
t.to_csv("v3_full2/ties/equal_read_ties.csv", index=False)
t["apart"] = t.within_2pct.map({"TRUE": "within 2%"}).fillna("more than 2% apart")
t["cap"] = (t.main_reads >= 250).map({True: "both at the 250 cap", False: "under the cap"})
print("other sequences with as many reads as the main:", len(t), "| more reads than the main:", int((t.reads > t.main_reads).sum()))
wl = t.sort_values("apart").drop_duplicates(["batch", "pid"])
print("wells:", len(wl), "| partner:", int((wl.partner == "True").sum()))
print(pd.crosstab([wl.apart, wl.cap], wl.cat_v31, margins=True).to_string())
far = t[t.apart == "more than 2% apart"].drop_duplicates(["batch", "pid"])
print("\nwells with a tie more than 2% apart, by v3.1 category and result (partner in brackets):")
print(far.groupby(["decision_v31", "cat_v31"]).agg(wells=("pid", "size"), partner=("partner", lambda s: (s == "True").sum())).to_string())
print("\nwhat cleared the tied sequence (far ties):", t[t.apart == "more than 2% apart"].pass_reason.replace("", "not cleared").value_counts().to_dict())
