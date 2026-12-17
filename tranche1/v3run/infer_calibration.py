"""
Whole-dataset calibration of the 5% family inference (16 Dec 2026): how often is the closest named main sequence in
the batch the same family, by distance?

    python BIOSCAN_QC_dev/tranche1/v3run/infer_calibration.py [run|plot]     (run from data_checks; reads only)

run: for every batch of the full rerun v3_full2 (not PCR1_volume_test), up to 250 random query wells (seed 5) whose
  main sequence has an mBRAVE family name. For each query, the closest OTHER named main sequence in the batch (another
  specimen: same specimen_id in another run is skipped) is found: candidates by shared 15-mers (k-mers found in more
  than 500 sequences ignored as uninformative), top 8 aligned (align.py banded overlap alignment, 12-mer anchor);
  distance = 100 - % identity, over 500+ aligned bases and 80%+ of the shorter. Records the distance and whether the
  two mBRAVE family names agree. Per-batch files in v3_full2/infer_calibration/parts/ (a batch done is skipped).
plot: infer_calibration.png and infer_calibration_bands.csv (agreement by distance band, 95% Wilson intervals).
"""
import glob
import math
import os
import random
import sys
from collections import defaultdict

import pandas as pd

sys.path.insert(0, "BIOSCAN_QC_dev/tranche1/contamination")
from align import align_identity_banded, clean  # noqa: E402

R = "v3_full2"
OUT = f"{R}/infer_calibration"
os.makedirs(f"{OUT}/parts", exist_ok=True)
mode = sys.argv[1] if len(sys.argv) > 1 else "run"


def fasta(p):
    s, n, buf = {}, None, []
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            if n:
                s[n] = "".join(buf)
            n, buf = line[1:].split()[0], []
        elif line:
            buf.append(line)
    if n:
        s[n] = "".join(buf)
    return s


if mode == "run":
    import time
    t0 = time.time()
    bt = pd.read_csv(f"{R}/batches_v3.tsv", sep="\t", dtype=str)
    for b in bt.batch:
        if b == "PCR1_volume_test" or os.path.exists(f"{OUT}/parts/{b}.csv"):
            continue
        if time.time() - t0 > 140:
            print("stopping for time; rerun to continue"); break
        qd = f"{R}/{b}/qc_v3"
        seqs = {k: clean(v) for k, v in fasta(f"{qd}/filtered_sequences_{b}.fasta").items()}
        md = pd.read_csv(f"{qd}/filtered_metadata_{b}.csv", dtype=str, usecols=["pid", "f_primary"], low_memory=False).drop_duplicates("pid")
        q = pd.read_csv(f"{qd}/qc_categories_{b}.csv", dtype=str, usecols=["pid", "specimen_id"])
        sid = dict(zip(q.pid, q.specimen_id.fillna(q.pid)))
        md = md[md.f_primary.notna() & (md.f_primary != "None") & md.pid.isin(seqs)]
        md = md[md.pid.map(lambda p: len(seqs[p]) >= 500)]
        pids = list(md.pid); fam = dict(zip(md.pid, md.f_primary))
        idx = defaultdict(list)
        for i, p in enumerate(pids):
            s = seqs[p]
            for j in range(0, len(s) - 14, 3):
                idx[s[j:j + 15]].append(i)
        idx = {k: v for k, v in idx.items() if len(v) <= 500}
        random.seed(5)
        rows = []
        for qi in random.sample(range(len(pids)), min(250, len(pids))):
            p = pids[qi]; s = seqs[p]
            hits = defaultdict(int)
            for j in range(len(s) - 14):
                for i in idx.get(s[j:j + 15], ()):
                    if i != qi:
                        hits[i] += 1
            best = None
            for i in sorted(hits, key=hits.get, reverse=True)[:12]:
                o = pids[i]
                if sid.get(o) == sid.get(p):
                    continue
                ident, alen, cov = align_identity_banded(s, seqs[o], k=12)
                if alen < 500 or cov < 0.8:
                    continue
                if best is None or ident > best[0]:
                    best = (ident, o)
            if best:
                rows.append(dict(batch=b, pid=p, family=fam[p], neighbour=best[1], neighbour_family=fam[best[1]],
                                 distance_pct=round(100 * (1 - best[0]), 2), agree=fam[p] == fam[best[1]]))
        pd.DataFrame(rows).to_csv(f"{OUT}/parts/{b}.csv", index=False)
        print(b, len(rows), flush=True)

if mode == "plot":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = pd.concat([pd.read_csv(f) for f in glob.glob(f"{OUT}/parts/*.csv") if os.path.getsize(f) > 5])
    edges = [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20]
    d["band"] = pd.cut(d.distance_pct, edges, right=False)
    g = d.groupby("band", observed=False).agg(n=("agree", "size"), agree=("agree", "sum")).reset_index()

    def wilson(k, n, z=1.96):
        if n == 0:
            return (float("nan"),) * 3
        p = k / n; den = 1 + z * z / n
        c = (p + z * z / (2 * n)) / den; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
        return 100 * p, 100 * (c - h), 100 * (c + h)
    w = [wilson(k, n) for k, n in zip(g.agree, g.n)]
    g["pct"], g["lo"], g["hi"] = [x[0] for x in w], [x[1] for x in w], [x[2] for x in w]
    g.to_csv(f"{OUT}/infer_calibration_bands.csv", index=False)
    lab = [f"{int(a)}-{int(b)}%" for a, b in zip(edges[:-1], edges[1:])]
    fig, ax = plt.subplots(1, 2, figsize=(16, 6), gridspec_kw={"width_ratios": [1.5, 1]})
    x = range(len(g))
    cols = ["#2F6DB5" if e < 5 else "#BDBDBD" for e in edges[:-1]]
    ax[0].bar(x, g.pct, color=cols)
    ax[0].errorbar(x, g.pct, yerr=[(g.pct - g.lo).clip(lower=0), (g.hi - g.pct).clip(lower=0)], fmt="none", ecolor="#14213D", capsize=4)
    for i, r in g.iterrows():
        if r.n:
            ax[0].text(i, min(r.hi, 100) + 1.5, (f"{r.pct:.2f}%" if r.pct >= 99 else f"{r.pct:.1f}%") + f"\nn={int(r.n):,}", ha="center", fontsize=8.5)
    ax[0].axvline(4.5, color="#D9822B", lw=2, ls="--"); ax[0].text(4.6, 18, "5% limit\nused in QC v3", color="#A35A12", fontsize=10)
    ax[0].set_xticks(list(x)); ax[0].set_xticklabels(lab, rotation=30)
    ax[0].set_ylim(0, 112); ax[0].set_ylabel("% where the closest named main has the same family")
    ax[0].set_xlabel("Distance to the closest other named main sequence in the batch")
    ax[0].set_title("A  Same family as the closest named main, by distance", loc="left", fontweight="bold")
    ax[1].hist(d.distance_pct.clip(upper=20), bins=80, color="#9E9E9E"); ax[1].set_yscale("log")
    ax[1].axvline(5, color="#D9822B", lw=2, ls="--")
    within = (d.distance_pct < 5).mean()
    ax[1].set_xlabel("Distance to the closest other named main (%), capped at 20")
    ax[1].set_ylabel("query sequences (log scale)")
    ax[1].set_title(f"B  {len(d):,} sequences: {100 * within:.0f}% have a named neighbour within 5%", loc="left", fontweight="bold")
    for a in ax:
        for sp in ["top", "right"]:
            a.spines[sp].set_visible(False)
    fig.suptitle(f"Calibration of the 5% family inference on the full rerun ({d.batch.nunique()} batches, up to 250 random named mains per batch)",
                 x=0.01, ha="left", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(f"{OUT}/infer_calibration.png", dpi=150)
    print(g[["band", "n", "agree", "pct", "lo", "hi"]].to_string(index=False))
