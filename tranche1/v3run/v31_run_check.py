"""
Checks of the QC v3.1 full rerun (v3_1, job 797725, 16 Dec 2026) against QC v3 (v3_full2) and the v3.1 estimate.
    python3 BIOSCAN_QC_dev/tranche1/v3run/v31_run_check.py      (run from data_checks; reads only)
Writes v3_1/checks/{wells.csv.gz, summary.txt, estimate_mismatch.csv}.
"""
import glob, os
import numpy as np
import pandas as pd

OUT = "v3_1/checks"; os.makedirs(OUT, exist_ok=True)
OTHER = ("TOL", "BGEP", "BGEG", "BGKU", "BGPT", "BGE", "BSN", "EDTA", "POMS", "KNEP", "JARO", "SNST", "OXHP", "AYDI", "CEHN", "MEIE")
p1 = pd.read_csv("all_samples_manifests_corrected_20260814.csv", dtype=str,
                 usecols=["sts_specimen.id", "paper1_exclusion_categories"]).drop_duplicates("sts_specimen.id")
hist = set(p1[(p1.paper1_exclusion_categories == "EXCLUDED") & p1["sts_specimen.id"].str.startswith("FACE")]["sts_specimen.id"])
log = []
say = lambda *a: (print(*a), log.append(" ".join(map(str, a))))


def load(run):
    W = []
    for f in sorted(glob.glob(f"{run}/*/qc_v3/qc_categories_*.csv")):
        b = f.split("/")[1]
        if b == "PCR1_volume_test":
            continue
        q = pd.read_csv(f, dtype=str, keep_default_na=False)
        W.append(q.assign(batch=b))
    w = pd.concat(W, ignore_index=True)
    w["cat"] = w.category.str.replace(r"\.0$", "", regex=True)
    sid = w.specimen_id.where(w.specimen_id != "", w.pid)
    w["partner"] = (~sid.str.startswith(OTHER) & ~sid.str.startswith(("RRHP_026", "RRHP_027")) & ~sid.isin(hist)
                    & ~w.run_variant.isin(["45cycles", "100nL", "50nL"]))
    return w


n = load("v3_1"); o = load("v3_full2")
say("== Wells ==")
say("v3_1:", len(n), "wells,", n.batch.nunique(), "batches | v3_full2:", len(o), "wells,", o.batch.nunique(), "batches")
new_b = sorted(set(n.batch) - set(o.batch)); say("new batches:", new_b)
per = n.groupby("batch").size().rename("v31").to_frame().join(o.groupby("batch").size().rename("v3"))
diff = per[(per.v3.notna()) & (per.v31 != per.v3)]
say("batches with a different number of wells:", len(diff)); say(diff.to_string() if len(diff) else "")
old = n[~n.batch.isin(new_b)]
m = old.merge(o[["batch", "pid", "cat", "category_decision"]].rename(columns={"cat": "cat_v3", "category_decision": "dec_v3"}),
              on=["batch", "pid"], how="outer", indicator=True)
say("wells only in one run:", m._merge.value_counts().to_dict())
m = m[m._merge == "both"].copy()

# estimate (as on the team table): v31_estimate + release with inferred names + 15% cap
e = pd.read_csv("v3_full2/v31_estimate/wells_v31.csv.gz", dtype=str)
r = pd.read_csv("v3_full2/release_infer_test/release_wells.csv", dtype=str)
mv = set(zip(r.batch[r.would_pass == "True"], r.pid[r.would_pass == "True"]))
e["est"] = [("21" if (b, p) in mv else c) for b, p, c in zip(e.batch, e.pid, e.cat_v31)]
cap = pd.read_csv("v3_full2/cap15_v31/wells.csv", dtype=str); ct = dict(zip(zip(cap.batch, cap.pid), cap.to))
e["est"] = [ct.get((b, p), c) for b, p, c in zip(e.batch, e.pid, e.est)]
m = m.merge(e[["batch", "pid", "est"]], on=["batch", "pid"], how="left")

say("\n== Categories, 74 batches of v3_full2 (partner wells; all wells in brackets) ==")
cats = ["1", "2", "3", "4", "5", "6", "7", "8", "17", "19", "21", "22", "9", "10", "11", "12", "18", "20", "13", "14", "15", "16"]
tab = pd.DataFrame({"v3": m.groupby("cat_v3").partner.sum(), "estimate": m.groupby("est").partner.sum(), "v31": m.groupby("cat").partner.sum(),
                    "v3_all": m.groupby("cat_v3").size(), "est_all": m.groupby("est").size(), "v31_all": m.groupby("cat").size()}).reindex(cats).fillna(0).astype(int)
tab["v31-est"] = tab.v31 - tab.estimate
say(tab.to_string())
dec = lambda c: m.groupby(c).partner.sum()
for d, col in [("v3", "dec_v3"), ("v31", "category_decision")]:
    say(d, "decisions (partner):", m.groupby(col).partner.sum().to_dict(), "| all:", m[col].value_counts().to_dict())
say("\n== v3.1 run vs estimate, well by well ==")
mm = m[m.cat != m.est]
say("wells where the run differs from the estimate:", len(mm), "(partner", int(mm.partner.sum()), ")")
say(pd.crosstab(mm.est, mm.cat).to_string() if len(mm) else "")
mm.to_csv(f"{OUT}/estimate_mismatch.csv", index=False)
say("\n== v3 -> v3.1 moves (all wells) ==")
t = m[m.cat_v3 != m.cat]
say(t.groupby(["cat_v3", "cat"]).size().sort_values(ascending=False).to_string())
exp = {("17", "18"), ("19", "21"), ("19", "22"), ("19", "9"), ("19", "10"), ("9", "21"), ("10", "21")}
un = t[[(a, b) not in exp for a, b in zip(t.cat_v3, t.cat)]]
say("moves outside the expected set:", len(un), un.groupby(["cat_v3", "cat"]).size().to_dict())
say("\n== new columns ==")
say("main_chimera_label TRUE:", (m.main_chimera_label == "TRUE").sum(), "| by decision:", m[m.main_chimera_label == "TRUE"].category_decision.value_counts().to_dict())
c18 = m[m.cat == "18"]
say("category 18:", len(c18), "| weak18_kind:", c18.weak18_kind.value_counts().to_dict(), "| min share:", pd.to_numeric(c18.weak18_share).min())
c17 = m[m.cat == "17"]
say("category 17 weak18_kind:", c17.weak18_kind.value_counts().to_dict(), "| any other/unnamed with share >= 0.25:",
    int(((c17.weak18_kind == "other family or unnamed") & (pd.to_numeric(c17.weak18_share, errors="coerce") >= 0.25)).sum()))
for c in ["19", "21", "22"]:
    say(f"category {c} reason_19:", m[m.cat == c].reason_19.value_counts().to_dict())
say("bold_upload yes:", (m.bold_upload == "yes").sum(), "| PASS:", (m.category_decision == "PASS").sum())
nb = n[n.batch.isin(new_b)]
say("\n== new batches ==")
for b, g in nb.groupby("batch"):
    say(b, len(g), "wells; partner", int(g.partner.sum()), "| decisions:", g.category_decision.value_counts().to_dict())
    say("   categories:", g.cat.value_counts().sort_index(key=lambda s: s.astype(int)).to_dict())
m.drop(columns=["_merge"]).to_csv(f"{OUT}/wells.csv.gz", index=False)
open(f"{OUT}/summary.txt", "w").write("\n".join(log) + "\n")
