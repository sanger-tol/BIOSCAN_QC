"""
What is in each QC v3 category (full rerun v3_full2), 15 Dec 2026. Reads only.

    python BIOSCAN_QC_dev/tranche1/v3run/category_breakdown.py      (run from data_checks)

For every category, the wells split by what put them there, using qc_categories (reason, reason_19), other_sequences
(the other arthropod sequences: reads, % difference, family) and filtered_metadata (main family). Wells of all 74 batches
(not PCR1_volume_test); BIOSCAN partner wells as a second column (no BGE/TOL-/BSN/EDTA/other projects/historical FACE/
RRHP_026-027/test runs). Writes v3_full2/category_breakdown.csv (category, part, wells_all, wells_partner,
pct_of_category_partner, median_main_reads_partner).
"""
import glob

import pandas as pd

OTHER = ("TOL", "BGEP", "BGEG", "BGKU", "BGPT", "BGE", "BSN", "EDTA", "POMS", "KNEP", "JARO", "SNST", "OXHP", "AYDI",
         "CEHN", "MEIE")
p1 = pd.read_csv("all_samples_manifests_corrected_20260814.csv", dtype=str,
                 usecols=["sts_specimen.id", "paper1_exclusion_categories"]).drop_duplicates("sts_specimen.id")
hist = set(p1[(p1.paper1_exclusion_categories == "EXCLUDED") & p1["sts_specimen.id"].str.startswith("FACE")]["sts_specimen.id"])
nm = lambda s: s.notna() & (s != "None") & (s != "")

W, O = [], []
for f in sorted(glob.glob("v3_full2/*/qc_v3/qc_categories_*.csv")):
    b = f.split("/")[1]
    if b == "PCR1_volume_test":
        continue
    q = pd.read_csv(f, dtype=str, usecols=["pid", "category", "reason", "reason_19", "specimen_id", "run_variant"])
    md = pd.read_csv(f"v3_full2/{b}/qc_v3/filtered_metadata_{b}.csv", dtype=str, low_memory=False,
                     usecols=["pid", "f_primary", "rep_count_primary"]).drop_duplicates("pid")
    q = q.merge(md, on="pid", how="left").assign(batch=b)
    o = pd.read_csv(f"v3_full2/{b}/qc_v3/other_sequences_{b}.csv", dtype=str,
                    usecols=["pid", "class", "reads", "main_reads", "f_primary", "within_2pct", "main_f_used",
                             "sec_f_used", "pass_far", "pass_reason"])
    W.append(q); O.append(o.assign(batch=b))
w = pd.concat(W)
o = pd.concat(O)
w["cat"] = w.category.str.replace(r"\.0$", "", regex=True)
sid = w.specimen_id.fillna(w.pid)
w["partner"] = (~sid.str.startswith(OTHER) & ~sid.str.startswith(("RRHP_026", "RRHP_027")) & ~sid.isin(hist)
                & ~w.run_variant.fillna("").isin(["45cycles", "100nL", "50nL"]))
w["main_reads"] = pd.to_numeric(w.rep_count_primary, errors="coerce")
o["reads"] = pd.to_numeric(o.reads)
o["main_reads"] = pd.to_numeric(o.main_reads)
o["share"] = o.reads / o.main_reads
key = ["batch", "pid"]

# other sequences, per well
mf = w.set_index(key).f_primary
o["main_f"] = o.set_index(key).index.map(mf)
o["rel"] = "another family"
o.loc[~nm(o.f_primary) | ~nm(o.main_f), "rel"] = "a family name missing"
o.loc[nm(o.f_primary) & nm(o.main_f) & (o.f_primary == o.main_f), "rel"] = "same family"
o.loc[o.within_2pct == "TRUE", "rel"] = "within 2%"
weak = o[o["class"] == "weak"].sort_values("reads").groupby(key).tail(1).set_index(key)
far_hold = o[(o["class"] == "real") & (o.within_2pct != "TRUE") & (o.pass_far != "TRUE")]
hold = far_hold.groupby(key).agg(maxshare=("share", "max"),
                                 name_missing=("rel", lambda s: (s == "a family name missing").any()))
far_all = o[(o["class"] == "real") & (o.within_2pct != "TRUE")]
c12 = far_all.groupby(key).agg(allpass=("pass_far", lambda s: (s == "TRUE").all()),
                               reasons=("pass_reason", lambda s: "+".join(sorted(set(s.fillna("")) - {""}))))
nweak = o[o["class"] == "weak"].groupby(key).size()


def band(x):
    return pd.cut(x, [0, .1, .25, .5, 1, 1e9], right=False,
                  labels=["under 10% of the main's reads", "10-25% of the main's reads", "25-50% of the main's reads", "50-100% of the main's reads", "more reads than the main"])


w = w.set_index(key)
w["part"] = ""
c = w.cat
w.loc[c.isin(["1", "2", "3"]), "part"] = "main family " + nm(w.f_primary).map({True: "named", False: "missing"})
i = c.isin(["4", "5"])
w.loc[i, "part"] = "number of weak sequences (1-4 reads, all within 2%): " + nweak.reindex(w.index[i]).fillna(0).astype(int).clip(upper=3).astype(str).str.replace("3", "3+")
for cc in ["6", "7", "17"]:
    i = c == cc
    wk = weak.reindex(w.index[i])
    w.loc[i, "part"] = ("strongest weak sequence " + wk.reads.fillna(0).astype(int).astype(str) + " read(s), " + wk.rel.fillna("?"))
i = c.isin(["8", "11"])
w.loc[i, "part"] = "other sequences 5+ reads, all within 2%"
i = c == "19"
w.loc[i, "part"] = w.loc[i, "reason_19"].fillna("?")
i = c.isin(["9", "10"])
h = hold.reindex(w.index[i])
w.loc[i, "part"] = ("held by another family: " + band(h.maxshare).astype(str).str.replace("more reads than the main", "more reads than the main", regex=False)).where(~h.name_missing.fillna(False),
                                                                                                                "a family name missing (release rule needs both names)")
i = c == "12"
x = c12.reindex(w.index[i])
h = hold.reindex(w.index[i])
w.loc[i, "part"] = ("would pass the category 19 checks at 50+ reads: " + x.reasons.fillna("")).where(x.allpass.fillna(False),
                   ("another family: " + band(h.maxshare).astype(str)).where(~h.name_missing.fillna(False), "a family name missing"))
for cc in ["13", "14", "15", "16", "20"]:
    i = c == cc
    w.loc[i, "part"] = w.loc[i, "reason"].fillna("?").str.slice(0, 90)
w = w.reset_index()

g = w.groupby(["cat", "part"]).agg(wells_all=("pid", "size"), wells_partner=("partner", "sum")).reset_index()
med = w[w.partner].groupby(["cat", "part"]).main_reads.median().rename("median_main_reads_partner")
g = g.merge(med, on=["cat", "part"], how="left")
tot = g.groupby("cat").wells_partner.transform("sum")
g["pct_of_category_partner"] = (100 * g.wells_partner / tot).round(1)
order = ["1", "2", "3", "4", "5", "6", "7", "8", "17", "19", "9", "10", "11", "12", "20", "13", "14", "15", "16"]
g["o"] = g.cat.map({k: n for n, k in enumerate(order)})
g = g.sort_values(["o", "wells_partner"], ascending=[True, False]).drop(columns="o")
g = g[["cat", "part", "wells_all", "wells_partner", "pct_of_category_partner", "median_main_reads_partner"]]
g.to_csv("v3_full2/category_breakdown.csv", index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 95); pd.set_option("display.max_rows", 300)
print(g.to_string(index=False))
print("total", g.wells_all.sum(), g.wells_partner.sum())
