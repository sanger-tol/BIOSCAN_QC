"""
How many extra sequences each well has, by category (16 Dec 2026). BIOSCAN partner wells only. Reads only.

    python BIOSCAN_QC_dev/tranche1/v3run/extras_per_well.py      (run from data_checks)

Extras = other arthropod sequences in other_sequences_<batch>.csv (weak: 1-4 reads; real: 5+ reads). Kinds: within 2%
of the main; same family (names as used by the QC, mBRAVE or borrowed within 5%); another family; a family name missing;
likely NUMT (pass_reason "possible NUMT"). Main reads from filtered_metadata. mBRAVE caps reads at 250 per sequence and
2,500 per sample, so counts of extras partly depend on those settings.
Writes v3_full2/extras_per_well/{counts_by_category.csv, kinds_by_category.csv, by_main_reads.csv}.
"""
import glob
import os

import pandas as pd

OUT = "v3_full2/extras_per_well"
os.makedirs(OUT, exist_ok=True)
w = pd.read_csv("v3_full2/concordance/wells.csv.gz", dtype=str, usecols=["batch", "pid", "cat", "group"], low_memory=False)
w = w[w.group == "BIOSCAN partner"]
O, Mr = [], []
for b in w.batch.unique():
    o = pd.read_csv(f"v3_full2/{b}/qc_v3/other_sequences_{b}.csv", dtype=str,
                    usecols=["pid", "class", "within_2pct", "main_f_used", "sec_f_used", "pass_reason"])
    O.append(o.assign(batch=b))
    m = pd.read_csv(f"v3_full2/{b}/qc_v3/filtered_metadata_{b}.csv", dtype=str, usecols=["pid", "rep_count_primary"],
                    low_memory=False).drop_duplicates("pid")
    Mr.append(m.assign(batch=b))
o = pd.concat(O).merge(w, on=["batch", "pid"])
mr = pd.concat(Mr)
nm = lambda s: s.notna() & (s != "None") & (s != "")
o["kind"] = "another family"
o.loc[~nm(o.main_f_used) | ~nm(o.sec_f_used), "kind"] = "family name missing"
o.loc[nm(o.main_f_used) & nm(o.sec_f_used) & (o.main_f_used == o.sec_f_used), "kind"] = "same family"
o.loc[o.pass_reason == "possible NUMT", "kind"] = "likely NUMT"
o.loc[o.within_2pct == "TRUE", "kind"] = "within 2%"
# per well counts
cnt = o.pivot_table(index=["batch", "pid"], columns="class", values="kind", aggfunc="size", fill_value=0).reset_index()
w = w.merge(cnt, on=["batch", "pid"], how="left").fillna({"weak": 0, "real": 0})
w["weak"] = w.weak.astype(int); w["real"] = w.real.astype(int); w["total"] = w.weak + w.real
w = w.merge(mr, on=["batch", "pid"], how="left")
w["main_reads"] = pd.to_numeric(w.rep_count_primary, errors="coerce")
cats = ["1", "2", "3", "4", "5", "6", "7", "8", "17", "19", "9", "10", "11", "12", "20"]
w = w[w.cat.isin(cats)]
bins = [-1, 0, 1, 2, 3, 5, 1e9]; labs = ["0", "1", "2", "3", "4-5", "6+"]
rows = []
for c in cats:
    x = w[w.cat == c]
    for col in ["total", "weak", "real"]:
        v = pd.cut(x[col], bins, labels=labs).value_counts(sort=False)
        rows.append(dict(cat=c, extras=col, wells=len(x), mean=round(x[col].mean(), 2), median=x[col].median(),
                         **{f"n_{k}": int(v[k]) for k in labs}))
pd.DataFrame(rows).to_csv(f"{OUT}/counts_by_category.csv", index=False)
k = o[o.cat.isin(cats)].groupby(["cat", "class", "kind"]).size().unstack("kind", fill_value=0)
k.to_csv(f"{OUT}/kinds_by_category.csv")
w["band"] = pd.cut(w.main_reads, [4, 49, 200, 1e9], labels=["5-49", "50-200", "over 200"])
bm = w.groupby("band", observed=True).agg(wells=("pid", "size"), any_extra=("total", lambda s: (s > 0).mean()),
                                          mean_weak=("weak", "mean"), mean_real=("real", "mean"),
                                          any_real=("real", lambda s: (s > 0).mean()))
bm.round(3).to_csv(f"{OUT}/by_main_reads.csv")
print(pd.DataFrame(rows)[lambda d: d.extras == "total"].to_string(index=False))
print(k.to_string())
print(bm.round(3))
print("partner wells with a main:", len(w))
