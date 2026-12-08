"""
How close is the tranche 1 QC to an earlier run, for one batch?

    python3 compare_tranche1.py <earlier folder> <tranche 1 folder> <batch> <name of earlier run>

<earlier folder>: a QC output folder from the old script (e.g. the Feb 2026 rerun, or dev HEAD). Its categories come
from filtered_metadata_<batch>.csv; FAILED specimens from qc_portal_<batch>.csv.
<tranche 1 folder>: output of the patched script (qc_categories_<batch>.csv, filtered_metadata_<batch>.csv).

Prints: decision totals before and after, category counts, every category move (old -> new) with counts, and
PASS <-> ON_HOLD moves by new category. Writes <tranche 1 folder>/changes_vs_<name>_<batch>.csv (one row per
specimen whose category or decision changed, with the new summary columns that explain it). Reads only.
"""
import os
import sys

import pandas as pd

old_dir, new_dir, lab, name = sys.argv[1:5]
pd.set_option("display.width", 200)


def decision(x):
    return {"YES": "PASS"}.get(x, x)


# earlier run
om = pd.read_csv(os.path.join(old_dir, f"filtered_metadata_{lab}.csv"), dtype=str).drop_duplicates("pid")
om = om[om.pid.notna() & (om.pid != "")]
old = pd.DataFrame({"pid": om.pid, "old_cat": om.category, "old_decision": om.category_decision.map(decision)})
op = pd.read_csv(os.path.join(old_dir, f"qc_portal_{lab}.csv"), dtype=str).drop_duplicates("pid")
failed = op[~op.pid.isin(old.pid)]
old = pd.concat([old, pd.DataFrame({"pid": failed.pid, "old_cat": "not categorised",
                                    "old_decision": failed.category_decision.map(decision)})])

# tranche 1 run
nc = pd.read_csv(os.path.join(new_dir, f"qc_categories_{lab}.csv"), dtype=str).drop_duplicates("pid")
nc["new_cat"] = nc.category.fillna("none").str.replace(r"\.0$", "", regex=True)
new = nc.rename(columns={"category_decision": "new_decision"})[["pid", "new_cat", "new_decision", "reason"]]
nm = pd.read_csv(os.path.join(new_dir, f"filtered_metadata_{lab}.csv"), dtype=str).drop_duplicates("pid")
extra = [c for c in ["rep_count_primary", "n_real_secondaries", "real_max_reads", "real_other_family", "real_max_pct",
                     "real_all_within_2pct", "real_other_family", "n_weak_sequences", "weak_max_reads", "weak_all_within_2pct", "weak_other_family",
                     "o_primary", "f_primary", "s_primary"] if c in nm.columns]
new = new.merge(nm[["pid"] + extra], on="pid", how="left")

m = old.merge(new, on="pid", how="outer")
m["old_cat"] = m.old_cat.fillna("absent")
m["new_cat"] = m.new_cat.fillna("absent")
m["old_decision"] = m.old_decision.fillna("absent")
m["new_decision"] = m.new_decision.fillna("absent")

print(f"=== {lab}: tranche 1 vs {name}")
both = int((m.old_cat.ne("absent") & m.new_cat.ne("absent")).sum())
print(f"specimens: {name} {len(old)}, tranche 1 {len(new)}, in both {both}")

order = ["PASS", "ON_HOLD", "FAILED", "EXCLUDED", "absent"]
tot = pd.DataFrame({name: m.old_decision.value_counts(), "tranche 1": m.new_decision.value_counts()}).reindex(order).fillna(0).astype(int)
tot["difference"] = tot["tranche 1"] - tot[name]
print("\n--- decisions")
print(tot.to_string())

key = lambda s: (0, int(s)) if str(s).isdigit() else (1, str(s))
cats = sorted(set(m.old_cat) | set(m.new_cat), key=key)
cc = pd.DataFrame({name: m.old_cat.value_counts(), "tranche 1": m.new_cat.value_counts()}).reindex(cats).fillna(0).astype(int)
print("\n--- categories")
print(cc.to_string())

same = (m.old_cat == m.new_cat).sum()
print(f"\n--- same category in both: {same} of {len(m)} ({100 * same / len(m):.1f}%)")
mv = m[m.old_cat != m.new_cat].groupby(["old_cat", "old_decision", "new_cat", "new_decision"]).size().reset_index(name="n")
mv = mv.sort_values("n", ascending=False)
print("\n--- category moves (old -> new), largest first")
print(mv.to_string(index=False))

ph = m[(m.old_decision == "PASS") & (m.new_decision == "ON_HOLD")]
hp = m[(m.old_decision == "ON_HOLD") & (m.new_decision == "PASS")]
print(f"\n--- PASS -> ON_HOLD: {len(ph)}  (by new category: {ph.new_cat.value_counts().to_dict()})")
print(f"--- ON_HOLD -> PASS: {len(hp)}  (by new category: {hp.new_cat.value_counts().to_dict()})")
fx = m[(m.old_decision.isin(["PASS", "ON_HOLD"])) & (m.new_decision.isin(["FAILED", "EXCLUDED"]))]
xf = m[(m.old_decision.isin(["FAILED", "EXCLUDED", "absent"])) & (m.new_decision.isin(["PASS", "ON_HOLD"]))]
print(f"--- categorised -> FAILED/EXCLUDED: {len(fx)}; FAILED/absent -> categorised: {len(xf)}")
if (m.new_cat == "none").any():
    print(f"--- tranche 1 specimens without a category or reason: {(m.new_cat == 'none').sum()} "
          f"({m[m.new_cat == 'none'].reason.value_counts().to_dict()})")

ch = m[(m.old_cat != m.new_cat) | (m.old_decision != m.new_decision)]
out = os.path.join(new_dir, f"changes_vs_{name}_{lab}.csv")
ch.to_csv(out, index=False)
print(f"\nwrote {out} ({len(ch)} specimens)")
