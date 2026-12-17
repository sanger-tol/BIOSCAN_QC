"""
Two checks for the release rule and strong same-family extras (16 Dec 2026). Reads only.

    python3 BIOSCAN_QC_dev/tranche1/v3run/release_infer_test.py      (run from data_checks)

1. Release rule with borrowed family names: QC v3 category 9 and 10 wells (main 50+ reads, held). An extra (5+ reads,
   more than 2% away) that holds the well today (pass_reason empty) would be released if, using the family names the
   QC already works out with the 5% borrowing (main_f_used, sec_f_used in other_sequences), both have a family, the
   families differ and the extra has under 10% of the main's reads. A well would pass (v3.1 category 21) when every
   holding extra is released this way. Also counts the holding extras that still have no family after borrowing.
2. Strong same-family extras in QC v3 category 19 wells: extras cleared as same family with 50%+, 100% (equal) or more
   of the main's reads, and how many have both at the mBRAVE cap of 250 reads.
Writes v3_full2/release_infer_test/{release_wells.csv, summary.txt}.
"""
import glob
import pandas as pd

R = "v3_full2"
W = pd.read_csv(f"{R}/v31_estimate/wells_v31.csv.gz", dtype=str)
W["partner"] = W.partner == "True"
key = ["batch", "pid"]
rows, strong = [], []
for b in sorted(W.batch.unique()):
    o = pd.read_csv(f"{R}/{b}/qc_v3/other_sequences_{b}.csv", dtype=str, keep_default_na=False)
    o = o[(o["class"] == "real") & (o.within_2pct != "TRUE")].copy()
    o["share"] = pd.to_numeric(o.reads) / pd.to_numeric(o.main_reads)
    o["batch"] = b
    w = W[W.batch == b]
    h = o[o.pid.isin(w.pid[w.cat_v3.isin(["9", "10"])]) & (o.pass_reason == "")].copy()
    named = (h.main_f_used != "None") & (h.sec_f_used != "None")
    h["no_family"] = ~named
    h["released"] = named & (h.main_f_used != h.sec_f_used) & (h.share < 0.10)
    h["mbrave_named"] = (h.f_primary != "None")
    rows.append(h[key + ["Contig_ID", "reads", "main_reads", "share", "f_primary", "main_f_used", "sec_f_used", "no_family", "released"]])
    s = o[o.pid.isin(w.pid[w.cat_v3 == "19"]) & (o.pass_reason == "same family")]
    strong.append(s[key + ["Contig_ID", "reads", "main_reads", "share", "distance_pct", "same_family_named"]])
H = pd.concat(rows)
g = H.groupby(key).agg(holding=("released", "size"), released=("released", "sum"), no_family=("no_family", "sum")).reset_index()
g["would_pass"] = g.holding == g.released
g["any_no_family"] = g.no_family > 0
g = g.merge(W[key + ["cat_v3", "partner"]], on=key)
g.to_csv(f"{R}/release_infer_test/release_wells.csv", index=False)
out = []
say = lambda *x: (print(*x), out.append(" ".join(map(str, x))))
say("== 1. Release rule with borrowed family names (QC v3 categories 9 and 10) ==")
for c, x in g.groupby("cat_v3"):
    say(f"category {c}: {len(x):,} wells ({x.partner.sum():,} partner) | would pass: {x.would_pass.sum():,} ({x[x.would_pass].partner.sum():,} partner)"
        f" | a holding extra still without a family after borrowing: {x.any_no_family.sum():,} ({x[x.any_no_family].partner.sum():,} partner)")
say(f"holding extras: {len(H):,}; no family after borrowing: {H.no_family.sum():,}; released with borrowed names: {H.released.sum():,}")
S = pd.concat(strong)
S["both_cap"] = (pd.to_numeric(S.reads) >= 250) & (pd.to_numeric(S.main_reads) >= 250)
S = S.merge(W[key + ["partner"]], on=key)
say("== 2. Same-family extras in QC v3 category 19 wells, by share of the main's reads ==")
for lab, m in [("50%+", S.share >= 0.5), ("equal (100%)", S.share == 1), ("more than the main", S.share > 1)]:
    x = S[m]
    say(f"{lab}: {len(x):,} extras in {x.drop_duplicates(key).shape[0]:,} wells ({x.drop_duplicates(key).partner.sum():,} partner); both at the 250 cap: {x.both_cap.sum():,}")
x = S[S.share >= 1]
say("equal or more: distance %", pd.to_numeric(x.distance_pct, errors="coerce").describe()[["50%", "max"]].round(1).to_dict(),
    "| borrowed family name:", (x.same_family_named == "FALSE").sum())
open(f"{R}/release_infer_test/summary.txt", "w").write("\n".join(out) + "\n")
