"""
Test of a combined tightening of rule A (same family), 16 Dec 2026. Reads only.

    python BIOSCAN_QC_dev/tranche1/v3run/ruleA_tiers_test.py      (run from data_checks)

Wells: category 19 wells of v3_full2 cleared by same family only (reason_19 "same family"), with every same-family
extra sequence (v3_full2/concordance/cat19_same_family_secondaries.csv: share of the main's reads, distance %, and
carry_plate = identical (100%, QC v3 sequences) to the main sequence of another specimen on the same partner plate).
Tiers (first that applies):
  1 distance > 15%                                   -> ON_HOLD (same-family label unreliable that far apart)
  2 plate match and share >= 10%                     -> ON_HOLD (traced contaminant strong enough to matter)
  3 share >= 50%, no plate match                     -> flag for review
  4 plate match, share < 10%                         -> PASS with a note
  - otherwise                                        -> PASS (rule A as now)
Photos: earlier scored same-family photos (samefamily_check.csv, image_check2.csv same-family rows) placed in tiers.
Writes v3_full2/ruleA_test/ruleA_tiers_wells.csv and ruleA_tiers_summary.csv.
"""
import pandas as pd

s = pd.read_csv("v3_full2/concordance/cat19_same_family_secondaries.csv", dtype={"pid": str})
s["carry_plate"] = s.carry_plate.astype(str) == "True"
s["plate10"] = s.carry_plate & (s.share >= 0.10)
g = s.groupby(["batch", "pid"]).agg(n_extra=("share", "size"), max_share=("share", "max"), max_dist=("dist", "max"),
                                    plate_any=("carry_plate", "any"), plate10=("plate10", "any")).reset_index()


def tier(r):
    if r.max_dist > 15:
        return "1 >15% away: ON_HOLD"
    if r.plate10:
        return "2 plate match, 10%+ share: ON_HOLD"
    if r.max_share >= 0.5:
        return "3 50%+ share: flag for review"
    if r.plate_any:
        return "4 plate match, <10% share: PASS + note"
    return "PASS (rule A as now)"


g["tier"] = g.apply(tier, axis=1)
w = pd.read_csv("v3_full2/concordance/wells.csv.gz", dtype=str, usecols=["batch", "pid", "group"], low_memory=False)
g = g.merge(w, on=["batch", "pid"], how="left")
g["group"] = g.group.fillna("batch53 (not in Feb comparison)")
g["partner"] = g.group == "BIOSCAN partner"
# overlaps of the three checks (before tiering)
g["c_dist"] = g.max_dist > 15
g["c_plate10"] = g.plate10
g["c_share50"] = g.max_share >= 0.5
summ = g.groupby("tier").agg(wells=("pid", "size"), partner=("partner", "sum")).reset_index()
summ["pct_of_same_family_wells"] = (100 * summ.wells / len(g)).round(2)
g.to_csv("v3_full2/ruleA_test/ruleA_tiers_wells.csv", index=False)
summ.to_csv("v3_full2/ruleA_test/ruleA_tiers_summary.csv", index=False)
print("same-family-only category 19 wells:", len(g), "| BIOSCAN partner:", int(g.partner.sum()))
print(summ.to_string(index=False))
print("overlap of the checks (wells):")
print(pd.crosstab([g.c_dist, g.c_plate10], g.c_share50).to_string())
# photos
p1 = pd.read_csv("BIOSCAN_QC_dev/tranche1/samefamily_test/samefamily_check.csv", dtype=str)
p1 = p1.assign(one=p1.verdict_one_or_two_insects.map({"1": "Y", "2": "N"}))[["pid", "one"]]
p2 = pd.read_csv("BIOSCAN_QC_dev/tranche1/samefamily_test/image_check2.csv", dtype=str)
p2 = p2[p2.main_family == p2.sec_family][["pid", "one_insect_Y_N"]].rename(columns={"one_insect_Y_N": "one"})
ph = pd.concat([p1, p2]).drop_duplicates("pid")
m = ph.merge(g.drop_duplicates("pid")[["pid", "tier", "max_share", "max_dist", "plate_any"]], on="pid", how="left")
print("photos:", len(ph), "| found among same-family-only wells in v3_full2:", m.tier.notna().sum())
print(pd.crosstab(m.tier.fillna("not same-family-only in v3"), m.one.fillna("?")).to_string())
m.to_csv("v3_full2/ruleA_test/ruleA_tiers_photos.csv", index=False)
