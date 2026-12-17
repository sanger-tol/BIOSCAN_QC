"""
15% cap on the same-family rule for QC v3.1 (16 Dec 2026). Reads only.

    python3 BIOSCAN_QC_dev/tranche1/v3run/cap15_v31.py      (run from data_checks)

As coded in categories_v3.R (step cap15): a same-family other sequence (5+ reads, more than 2% from the main) is only
cleared when it is comparable (500+ overlapping bases and 80%+ of the shorter) and no more than 15% different. Wells
of v3.1 categories 19, 21 and 22 (inferred family names in the category 21 rule: release_infer_test.py) with at least
one same-family sequence that is more than 15% different, or not comparable, go ON_HOLD: category 9 (main over 200
reads) or 10 (50-200). Writes v3_full2/cap15_v31/{wells.csv, summary.txt}.
Note: a same-family sequence that also has stop codons in every frame (likely NUMT) is cleared as same family in
other_sequences, so its NUMT status is not recorded there; such sequences are counted as capped here.
"""
import os
import pandas as pd

R = "v3_full2"; OUT = f"{R}/cap15_v31"; os.makedirs(OUT, exist_ok=True)
w = pd.read_csv(f"{R}/v31_estimate/wells_v31.csv.gz", dtype=str)
w["partner"] = w.partner == "True"
r = pd.read_csv(f"{R}/release_infer_test/release_wells.csv", dtype=str)
mv = set(zip(r.batch[r.would_pass == "True"], r.pid[r.would_pass == "True"]))
w["cat"] = [("21" if (b, p) in mv else c) for b, p, c in zip(w.batch, w.pid, w.cat_v31)]
w["main_reads"] = pd.to_numeric(w.main_reads)
rows = []
for b in sorted(w.batch.unique()):
    o = pd.read_csv(f"{R}/{b}/qc_v3/other_sequences_{b}.csv", dtype=str, keep_default_na=False)
    o = o[(o["class"] == "real") & (o.within_2pct != "TRUE")]
    # same family with inferred names (main_f_used / sec_f_used), whatever pass_reason says
    same = (o.main_f_used != "None") & (o.sec_f_used != "None") & (o.main_f_used == o.sec_f_used)
    d = pd.to_numeric(o.distance_pct, errors="coerce")
    capped = same & ((o.comparable != "TRUE") | d.isna() | (d > 15))
    x = o[capped].assign(batch=b, not_comparable=(o.comparable != "TRUE") | d.isna())
    rows.append(x[["batch", "pid", "Contig_ID", "reads", "main_reads", "distance_pct", "not_comparable", "same_family_named"]])
C = pd.concat(rows)
g = C.groupby(["batch", "pid"]).agg(capped_seqs=("pid", "size"), any_not_comparable=("not_comparable", "any")).reset_index()
m = w[w.cat.isin(["19", "21", "22"])].merge(g, on=["batch", "pid"], how="inner")
m["to"] = m.main_reads.apply(lambda x: "9" if x > 200 else "10")
m.to_csv(f"{OUT}/wells.csv", index=False)
out = []
say = lambda *a: (print(*a), out.append(" ".join(map(str, a))))
for c, x in m.groupby("cat"):
    say(f"category {c}: {len(x):,} wells ({x.partner.sum():,} partner) held by the cap; to 9: {(x.to=='9').sum():,}, to 10: {(x.to=='10').sum():,};"
        f" only because not comparable: {(x.any_not_comparable & (x.capped_seqs==1)).sum():,}")
say(f"all: {len(m):,} wells ({m.partner.sum():,} partner)")
open(f"{OUT}/summary.txt", "w").write("\n".join(out) + "\n")
