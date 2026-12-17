"""
Figure 8: QC categories at each tranche, coloured by where the specimens came from.

    python BIOSCAN_QC_dev/tranche1/docs/figures/make_fig8_category_moves.py      (run from data_checks; reads only)

One panel per run (three test batches, 19,514 specimens). In each panel a specimen is BLACK if its category is the
same as in the original QC (February 2026 rerun); otherwise it is coloured by the tranche that moved it into the
category it has in that panel (the earliest run from which it has stayed in that category without a break).
Original QC FAILED specimens have no category there (shown as "FAILED"); 1a and later give them 13-16.
Inputs: bioscan_qc/qc_reports_rerun_Feb2026/<batch>/filtered_metadata_<batch>.csv and qc_portal_<batch>.csv;
        bip_qc_test/<batch>/<run>/qc_categories_<batch>.csv for qc_t1a, qc_t1b_noruleA, qc_t1b, qc_t1c, qc_t1d, qc_t2.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch

B = ["batch43_0", "batch10", "batch61"]
FEB = "bioscan_qc/qc_reports_rerun_Feb2026"
OUT = os.path.dirname(os.path.abspath(__file__))
RUNS = [("qc_t1a", "1a", "Tranche 1a: bug fixes, rules as documented"),
        ("qc_t1b_noruleA", "1b", "Tranche 1b: weak extras pass (17/18)"),
        ("qc_t1b", "1b", "Tranche 1b + category 19 (same family)"),
        ("qc_t1c", "1c", "Tranche 1c: inferred family names, 15% cap"),
        ("qc_t1d", "1d", "Tranche 1d: release rule (other family <10%)"),
        ("qc_t2", "T2", "Tranche 2: BIP, category 20 (first run)")]
COL = {"orig": "#000000", "1a": "#1F4E9A", "1b": "#2E7D32", "1c": "#C55A11", "1d": "#7030A0", "T2": "#C00000"}
CATS = [str(c) for c in range(1, 21)]
PASS = {"1", "2", "3", "4", "5", "6", "7", "8", "17", "18", "19"}
HOLD = {"9", "10", "11", "12", "20"}

# original QC: categorised specimens from filtered_metadata, the rest FAILED (no category)
fr = []
for b in B:
    f = pd.read_csv(f"{FEB}/{b}/filtered_metadata_{b}.csv", dtype=str, usecols=["pid", "category"]).dropna(subset=["pid"])
    f = f.drop_duplicates("pid")
    t = pd.read_csv(f"bip_qc_test/{b}/qc_t2/qc_categories_{b}.csv", dtype=str, usecols=["pid"])
    m = t.merge(f, on="pid", how="left")
    m["category"] = m.category.fillna("F")
    fr.append(m.assign(batch=b))
d = pd.concat(fr).set_index("pid")[["category"]].rename(columns={"category": "orig"})
d["orig"] = d.orig.str.replace(r"\.0$", "", regex=True)
for folder, _, _ in RUNS:
    c = pd.concat([pd.read_csv(f"bip_qc_test/{b}/{folder}/qc_categories_{b}.csv", dtype=str, usecols=["pid", "category"])
                   for b in B]).drop_duplicates("pid").set_index("pid")
    d[folder] = c.category.reindex(d.index).fillna("F").str.replace(r"\.0$", "", regex=True)
print(f"specimens: {len(d)}")

xs = CATS + ["F"]
xlab = CATS + ["FAILED\n(no cat.)"]
fig, axes = plt.subplots(len(RUNS) + 1, 1, figsize=(13, 2.15 * (len(RUNS) + 1)), sharex=True)
YMAX = 7500


def panel(ax, title, cats, colours, order):
    for xi, cat in enumerate(xs):
        if cat in HOLD:
            ax.axvspan(xi - .5, xi + .5, color="#eeeeee", zorder=0)
        bottom = 0
        sel = cats == cat
        for key in order:
            n = int((sel & (colours == key)).sum())
            if n:
                ax.bar(xi, min(n, YMAX - bottom), bottom=bottom, color=COL[key], width=.75, zorder=2)
                bottom += n
        tot = int(sel.sum())
        if tot:
            ax.text(xi, min(tot, YMAX) + 120, f"{tot:,}" + (" (cut)" if tot > YMAX else ""), ha="center",
                    va="bottom", fontsize=7)
    pas = int(cats.isin(PASS).sum()); hold = int(cats.isin(HOLD).sum())
    ax.set_title(f"{title}   PASS {pas:,}   ON_HOLD {hold:,}", loc="left", fontsize=10)
    ax.set_ylim(0, YMAX + 1100)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8)


panel(axes[0], "Original QC (February 2026 rerun)", d.orig, pd.Series("orig", index=d.index), ["orig"])
order = ["orig", "1a", "1b", "1c", "1d", "T2"]
for k, (folder, tr, title) in enumerate(RUNS):
    cur = d[folder]
    colour = pd.Series("orig", index=d.index)
    moved = cur != d.orig
    # earliest run from which the specimen has stayed in its current category without a break
    first = pd.Series(tr, index=d.index)
    still = pd.Series(True, index=d.index)
    for j in range(k - 1, -1, -1):
        still &= d[RUNS[j][0]] == cur
        first = first.where(~still, RUNS[j][1])
    colour[moved] = first[moved]
    panel(axes[k + 1], title, cur, colour, order)
    moved_n = colour.value_counts().to_dict()
    print(title, {kk: moved_n.get(kk, 0) for kk in order})
axes[-1].set_xticks(range(len(xs)))
axes[-1].set_xticklabels(xlab, fontsize=8)
axes[-1].set_xlabel("QC category (grey background: ON_HOLD categories; 13-16 FAILED/EXCLUDED)")
fig.supylabel("Specimens (three test batches)", fontsize=10)
fig.legend(handles=[Patch(color=COL["orig"], label="same category as the original QC")] +
           [Patch(color=COL[k], label=f"moved here in {lab}") for k, lab in
            [("1a", "1a (bug fixes)"), ("1b", "1b"), ("1c", "1c"), ("1d", "1d"), ("T2", "tranche 2 (BIP)")]],
           loc="upper center", ncol=6, fontsize=8.5, frameon=False, bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(rect=(0, 0, 1, 0.975))
fig.savefig(f"{OUT}/fig8_category_moves.png", dpi=170)
print("wrote", f"{OUT}/fig8_category_moves.png")
