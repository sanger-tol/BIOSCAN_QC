"""
QC v3.1 (proposed, not yet run): categories estimated from the QC v3 full rerun v3_full2. 15 Dec 2026. Reads only.

    python3 BIOSCAN_QC_dev/tranche1/v3run/v31_estimate.py      (run from data_checks on the Mac)

Proposed changes (deck slide 25): category 17 split into 17 (PASS) and 18 (ON_HOLD: strongest other sequence is another
family or has no family name, with a quarter or more of the main's reads; family names borrowed within 5% included;
from tranche1/cat17_check/cat17_infer_out/cat17_rule_with_inference.csv, held_borrowed); category 19 split by the riskiest
evidence that cleared it: another family under 10% of reads -> 21, else likely NUMT -> 22, else same family -> 19
(from reason_19). All other categories as in QC v3. Wells of all 74 batches (not PCR1_volume_test); BIOSCAN partner
wells as in category_breakdown.py. Writes v3_full2/v31_estimate/.
"""
import glob
import os

import numpy as np
import pandas as pd

OUT = "v3_full2/v31_estimate"
os.makedirs(OUT, exist_ok=True)
OTHER = ("TOL", "BGEP", "BGEG", "BGKU", "BGPT", "BGE", "BSN", "EDTA", "POMS", "KNEP", "JARO", "SNST", "OXHP", "AYDI",
         "CEHN", "MEIE")
p1 = pd.read_csv("all_samples_manifests_corrected_20260814.csv", dtype=str,
                 usecols=["sts_specimen.id", "paper1_exclusion_categories"]).drop_duplicates("sts_specimen.id")
hist = set(p1[(p1.paper1_exclusion_categories == "EXCLUDED") & p1["sts_specimen.id"].str.startswith("FACE")]["sts_specimen.id"])
nm = lambda s: s.notna() & (s != "None") & (s != "") & (s != "NA")
key = ["batch", "pid"]

W, O = [], []
for f in sorted(glob.glob("v3_full2/*/qc_v3/qc_categories_*.csv")):
    b = f.split("/")[1]
    if b == "PCR1_volume_test":
        continue
    q = pd.read_csv(f, dtype=str, keep_default_na=False,
                    usecols=["pid", "category", "category_decision", "reason_19", "specimen_id", "run_variant"])
    md = pd.read_csv(f"v3_full2/{b}/qc_v3/filtered_metadata_{b}.csv", dtype=str, keep_default_na=False,
                     low_memory=False, usecols=["pid", "rep_count_primary"]).drop_duplicates("pid")
    W.append(q.merge(md, on="pid", how="left").assign(batch=b))
    o = pd.read_csv(f"v3_full2/{b}/qc_v3/other_sequences_{b}.csv", dtype=str, keep_default_na=False,
                    usecols=["pid", "class", "reads", "main_reads", "within_2pct", "main_f_used", "sec_f_used",
                             "same_family_named", "pass_reason"])
    O.append(o.assign(batch=b))
w = pd.concat(W, ignore_index=True)
o = pd.concat(O, ignore_index=True)
w["cat_v3"] = w.category.str.replace(r"\.0$", "", regex=True)
sid = w.specimen_id.where(w.specimen_id != "", w.pid)
w["partner"] = (~sid.str.startswith(OTHER) & ~sid.str.startswith(("RRHP_026", "RRHP_027")) & ~sid.isin(hist)
                & ~w.run_variant.isin(["45cycles", "100nL", "50nL"]))
w["main_reads"] = pd.to_numeric(w.rep_count_primary, errors="coerce")

# category 17 -> 17 / 18
r = pd.read_csv("BIOSCAN_QC_dev/tranche1/cat17_check/cat17_infer_out/cat17_rule_with_inference.csv", dtype=str,
                keep_default_na=False)
r["share"] = r.other_reads.astype(float) / r.main_reads.astype(float)
mf = r.main_f_inferred.where(nm(r.main_f_inferred), r.main_f)
of = r.of_inf.where(nm(r.of_inf), r.other_f_inferred)
r["kind"] = np.where(r.rel_inf == "within 2%", "within 2% (same barcode)",
             np.where(r.rel_inf == "same family", "same family, more than 2% away",
             np.where(nm(mf) & nm(of), "another family", "no family name (main or other)")))
r["band"] = pd.cut(r.share, [0, .25, .5, 1e9], right=False,
                   labels=["under a quarter of the main's reads", "a quarter to half", "half or more"]).astype(str)
w = w.merge(r[key + ["held_borrowed", "kind", "band"]], on=key, how="left")
assert (w[w.cat_v3 == "17"].held_borrowed.notna()).all()

w["cat_v31"] = w.cat_v3
w.loc[(w.cat_v3 == "17") & (w.held_borrowed == "True"), "cat_v31"] = "18"
r19 = w.reason_19
i19 = w.cat_v3 == "19"
w.loc[i19 & r19.str.contains("minor other family"), "cat_v31"] = "21"
w.loc[i19 & ~r19.str.contains("minor other family") & r19.str.contains("possible NUMT"), "cat_v31"] = "22"
dec = {"18": "ON_HOLD", "21": "PASS", "22": "PASS"}
w["decision_v31"] = w.cat_v31.map(dec).fillna(w.category_decision)

w[key + ["cat_v3", "cat_v31", "decision_v31", "partner", "main_reads"]].to_csv(f"{OUT}/wells_v31.csv.gz", index=False)

order = ["1", "2", "3", "4", "5", "6", "7", "8", "17", "19", "21", "22", "9", "10", "11", "12", "18", "20", "13", "14",
         "15", "16"]
g = w.groupby(["cat_v31", "decision_v31"]).agg(wells_all=("pid", "size"), wells_partner=("partner", "sum")).reset_index()
med = w[w.partner].groupby("cat_v31").main_reads.median().rename("median_main_reads_partner")
g = g.merge(med, on="cat_v31", how="left")
g["o"] = g.cat_v31.map({k: n for n, k in enumerate(order)})
g = g.sort_values("o").drop(columns="o")
g.to_csv(f"{OUT}/categories_v31.csv", index=False)

# sub-groups of the changed categories
S = []
def sub(cat, part_series):
    x = w[w.cat_v31 == cat].assign(part=part_series)
    t = x.groupby("part").agg(wells_all=("pid", "size"), wells_partner=("partner", "sum")).reset_index()
    t = t.merge(x[x.partner].groupby("part").main_reads.median().rename("median_main_reads_partner"), on="part", how="left")
    t.insert(0, "cat", cat)
    S.append(t.sort_values("wells_partner", ascending=False))

i = w.cat_v31.isin(["17", "18"])
sub("17", w.loc[i, "kind"] + " | " + w.loc[i, "band"])
sub("18", w.loc[i, "kind"] + " | " + w.loc[i, "band"])
# 19: where the same family names came from
of19 = o[(o["class"] == "real") & (o.pass_reason == "same family")]
borrowed = of19[of19.same_family_named == "FALSE"].groupby(key).size()
w = w.set_index(key)
w["borrowed"] = borrowed.reindex(w.index).fillna(0) > 0
w = w.reset_index()
sub("19", pd.Series(np.where(w.borrowed, "at least one family name borrowed within 5%", "both family names from mBRAVE"), index=w.index))
# 21: combination and largest other-family share
rel = o[(o["class"] == "real") & (o.pass_reason == "minor other family")].copy()
rel["share"] = pd.to_numeric(rel.reads) / pd.to_numeric(rel.main_reads)
mx = rel.groupby(key).share.max()
w = w.set_index(key)
w["rel_share"] = mx.reindex(w.index)
w = w.reset_index()
combo = (w.reason_19.str.replace("minor other family", "another family under 10%")
         .str.replace("possible NUMT", "likely NUMT"))
sub("21", combo)
x21 = w[w.cat_v31 == "21"]
b21 = pd.cut(x21.rel_share, [0, .025, .05, .1], right=False,
             labels=["under 2.5% of the main's reads", "2.5-5%", "5-10%"]).astype(str)
t = x21.assign(part="largest other family: " + b21).groupby("part").agg(
    wells_all=("pid", "size"), wells_partner=("partner", "sum")).reset_index()
t.insert(0, "cat", "21 share")
S.append(t)
sub("22", combo)
pd.concat(S).to_csv(f"{OUT}/subgroups_v31.csv", index=False)

# extras per well, BIOSCAN partner wells (same method as extras_per_well.py)
wp = w[w.partner][key + ["cat_v31"]]
op = o.merge(wp, on=key)
op["kind"] = "another family"
op.loc[~nm(op.main_f_used) | ~nm(op.sec_f_used), "kind"] = "family name missing"
op.loc[nm(op.main_f_used) & nm(op.sec_f_used) & (op.main_f_used == op.sec_f_used), "kind"] = "same family"
op.loc[op.pass_reason == "possible NUMT", "kind"] = "likely NUMT"
op.loc[op.within_2pct == "TRUE", "kind"] = "within 2%"
cnt = op.groupby(key + ["class"]).size().unstack("class", fill_value=0).reset_index()
wp = wp.merge(cnt, on=key, how="left").fillna({"weak": 0, "real": 0})
wp["total"] = wp.weak.astype(int) + wp.real.astype(int)
cats = ["4", "5", "6", "7", "8", "17", "19", "21", "22", "9", "10", "11", "12", "18", "20"]
bins = [-1, 0, 1, 2, 3, 5, 1e9]; labs = ["0", "1", "2", "3", "4-5", "6+"]
rows = []
for c in cats:
    x = wp[wp.cat_v31 == c]
    for col in ["total", "weak", "real"]:
        v = pd.cut(x[col], bins, labels=labs).value_counts(sort=False)
        rows.append(dict(cat=c, extras=col, wells=len(x), mean=round(x[col].mean(), 2), median=x[col].median(),
                         **{f"n_{k}": int(v[k]) for k in labs}))
pd.DataFrame(rows).to_csv(f"{OUT}/extras_counts_v31.csv", index=False)
k = op[op.cat_v31.isin(cats)].groupby(["cat_v31", "kind"]).size().unstack("kind", fill_value=0)
k.to_csv(f"{OUT}/extras_kinds_v31.csv")

pd.set_option("display.width", 200); pd.set_option("display.max_rows", 200); pd.set_option("display.max_colwidth", 90)
print(len(w), int(w.partner.sum()))
print(g.to_string(index=False))
print(pd.concat(S).to_string(index=False))
print(pd.DataFrame(rows)[lambda d: d.extras == "total"].to_string(index=False))
print(k)
