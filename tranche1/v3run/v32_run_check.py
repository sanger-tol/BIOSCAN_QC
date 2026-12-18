"""
v32_run_check.py - check the QC v3.2 full rerun (control mosquito rule) against QC v3.1.

    python3 v32_run_check.py <v3_1 run folder> <v3_2 run folder> <folder with the expected lists> <out folder>

Expected lists (made from the v3.1 outputs on 17 Dec 2026, in tranche1/v3run/v32_expected/):
    v32_mosquito_200_changes.csv     wells with 200+ control mosquito reads that were not 16 in v3.1 (must be 16 now)
    v32_newly_matched_mosquito.csv   wells where an A. gambiae copy is newly matched and removed (may be recategorised)
Checks:
    1. same wells in every batch;
    2. every expected 200+ well is EXCLUDED (16);
    3. no other well changes category, except the newly matched ones (listed separately);
    4. no PASS well has 200+ control mosquito reads, or an Anopheles gambiae main sequence (or BIN BOLD:AAA3436).
Writes <out>/v32_vs_v31_changes.csv and prints OK / PROBLEM lines. Standard library and pandas only.
"""
import glob
import os
import sys

import pandas as pd

old_dir, new_dir, exp_dir, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)


def cats(run):
    rows = []
    for f in sorted(glob.glob(os.path.join(run, "*", "qc_v3", "qc_categories_*.csv"))):
        b = f.split(os.sep)[-3]
        d = pd.read_csv(f, dtype=str, usecols=lambda c: c in ("pid", "category", "category_decision", "mosquito_reads",
                                                              "reason"))
        d["batch"] = b
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


o, n = cats(old_dir), cats(new_dir)
problems = []
print(f"v3.1: {o.batch.nunique()} batches, {len(o)} wells; v3.2: {n.batch.nunique()} batches, {len(n)} wells")
ob, nb = o.groupby("batch").size(), n.groupby("batch").size()
diff = (ob - nb).dropna()
missing = sorted(set(ob.index) - set(nb.index))
if missing:
    problems.append(f"batches missing in v3.2: {missing}")
if (diff != 0).any():
    problems.append(f"well counts differ: {diff[diff != 0].to_dict()}")
else:
    print("OK  same wells in every batch")

m = o.merge(n, on=["batch", "pid"], suffixes=("_v31", "_v32"), how="inner")
ch = m[(m.category_v31 != m.category_v32) | (m.category_decision_v31 != m.category_decision_v32)].copy()
e200 = pd.read_csv(os.path.join(exp_dir, "v32_mosquito_200_changes.csv"), dtype=str)
enew = pd.read_csv(os.path.join(exp_dir, "v32_newly_matched_mosquito.csv"), dtype=str)
k = lambda d: set(zip(d.batch, d.pid))
k200, knew = k(e200), k(enew)
ch["expected"] = [("200+ control mosquito reads" if (b, p) in k200 else
                   "newly matched A. gambiae removed" if (b, p) in knew else "UNEXPECTED")
                  for b, p in zip(ch.batch, ch.pid)]
ch.to_csv(os.path.join(out, "v32_vs_v31_changes.csv"), index=False)

got200 = m[[(b, p) in k200 for b, p in zip(m.batch, m.pid)]]
not16 = got200[got200.category_v32 != "16"]
if len(not16):
    problems.append(f"{len(not16)} of {len(got200)} expected 200+ wells are not 16: {not16.pid.head(10).tolist()}")
else:
    print(f"OK  all {len(got200)} expected 200+ control mosquito wells are EXCLUDED (16)")
unexp = ch[ch.expected == "UNEXPECTED"]
if len(unexp):
    problems.append(f"{len(unexp)} unexpected changes (see v32_vs_v31_changes.csv): "
                    f"{unexp.groupby(['category_v31', 'category_v32']).size().sort_values().tail(10).to_dict()}")
else:
    print("OK  no unexpected category changes")
print("Changes v3.1 -> v3.2 by kind:")
print(ch.groupby(["expected", "category_v31", "category_v32"]).size().to_string())

if "mosquito_reads" in n:
    mr = pd.to_numeric(n.mosquito_reads, errors="coerce").fillna(0)
    bad = n[(n.category_decision == "PASS") & (mr >= 200)]
    if len(bad):
        problems.append(f"{len(bad)} PASS wells with 200+ control mosquito reads: {bad.pid.head(10).tolist()}")
    else:
        print("OK  no PASS well has 200 or more control mosquito reads")
    print("Wells with control mosquito reads in v3.2 by decision:",
          n[mr > 0].category_decision.value_counts().to_dict())
# control mosquito wells (16) outside the plates where the spike is used: listed for review, not a problem
# (decision 17 Dec 2026: the rule is the same on every plate; a partner well with only control mosquito DNA is
# carry-over, and these are listed so a new case is seen)
spiked = ("CAMP", "MOZZ", "BSN", "EDTA", "CONTROL")
c16 = n[(n.category == "16") & ~n.pid.str.upper().str.startswith(spiked)]
c16.to_csv(os.path.join(out, "v32_category16_outside_campus.csv"), index=False)
print(f"INFO {len(c16)} category 16 wells outside CAMP/MOZZ/BSN/EDTA (v32_category16_outside_campus.csv):",
      c16.pid.str.extract(r"^([A-Z]+)")[0].value_counts().to_dict())
mains = []
for f in glob.glob(os.path.join(new_dir, "*", "qc_v3", "filtered_metadata_*.csv")):
    b = f.split(os.sep)[-3]
    d = pd.read_csv(f, dtype=str, usecols=lambda c: c in ("pid", "s_primary", "otu_primary"))
    d["batch"] = b
    mains.append(d[d.s_primary.fillna("").str.startswith("Anopheles gambiae") | d.otu_primary.eq("BOLD:AAA3436")])
mains = pd.concat(mains, ignore_index=True) if mains else pd.DataFrame(columns=["batch", "pid"])
mp = mains.merge(n, on=["batch", "pid"])
mp = mp[mp.category_decision == "PASS"]
if len(mp):
    problems.append(f"{len(mp)} PASS wells with an A. gambiae / AAA3436 main sequence: {mp.pid.head(10).tolist()}")
else:
    print("OK  no PASS well has an Anopheles gambiae (or BOLD:AAA3436) main sequence")

for p in problems:
    print("PROBLEM", p)
print("ALL CHECKS OK" if not problems else f"{len(problems)} PROBLEM(S)")
