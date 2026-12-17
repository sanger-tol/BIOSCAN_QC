"""
What are the secondaries that move specimens from PASS to ON_HOLD in tranche 1?

    python3 onhold_profile.py <tranche 1 folder> <batch> <folder with step1_secondary.py and stopcodon.py> [--fast]

Reads changes_vs_feb2026_<batch>.csv, other_sequences_<batch>.csv, all_arthropod_sequences_<batch>.csv and
filtered_metadata_<batch>.csv (all written by the tranche 1 run). For every specimen that went PASS -> ON_HOLD,
takes its real secondaries more than 2% from the primary ("far") and reports:
  reads and share of the primary's reads; distance; same species / same BIN as the primary; family label;
  possible NUMT (stop codons in every frame); carry-over: within 2% of the PRIMARY sequence of another well on the
  same partner plate or UMI plate (overlap distance, 500 bases and 80%).
Per specimen: every far secondary explained (carry-over or possible NUMT) or not. Reads only.
"""
import collections
import os
import sys

import pandas as pd

d, lab, step1 = sys.argv[1:4]
FAST = "--fast" in sys.argv   # carry-over by shared 15-base pieces only (90% or more), no alignment
sys.path.insert(0, step1)
from step1_secondary import overlap_distance  # noqa: E402
from stopcodon import has_stop_free_orf  # noqa: E402

ch = pd.read_csv(os.path.join(d, f"changes_vs_feb2026_{lab}.csv"), dtype=str)
moved = set(ch[(ch.old_decision == "PASS") & (ch.new_decision == "ON_HOLD")].pid)
oth = pd.read_csv(os.path.join(d, f"other_sequences_{lab}.csv"), dtype={"pid": str, "Contig_ID": str})
seqs = pd.read_csv(os.path.join(d, f"all_arthropod_sequences_{lab}.csv"), dtype=str,
                   usecols=["pid", "Contig_ID", "sequence"]).drop_duplicates(["pid", "Contig_ID"])
meta = pd.read_csv(os.path.join(d, f"filtered_metadata_{lab}.csv"), dtype=str).drop_duplicates("pid")
meta = meta[meta.pid.notna()]
clean = lambda s: str(s).replace("-", "").upper()
prim = {r.pid: clean(r.sequence) for r in meta.itertuples()}
prim_s = dict(zip(meta.pid, meta.s_primary)); prim_bin = dict(zip(meta.pid, meta.otu_primary))
plate = dict(zip(meta.pid, meta.partner_plate.fillna("") + "_" + meta.plate_number.fillna("")))
umi = dict(zip(meta.pid, meta["UMI.Plate.ID"]))
by_plate, by_umi = collections.defaultdict(set), collections.defaultdict(set)
for p in prim:
    by_plate[plate[p]].add(p); by_umi[umi[p]].add(p)
K = 15
km = lambda s: {s[i:i + K] for i in range(len(s) - K + 1)}
prim_km = {p: km(s) for p, s in prim.items()}
seqd = {(r.pid, r.Contig_ID): clean(r.sequence) for r in seqs.itertuples()}

far = oth[(oth.pid.isin(moved)) & (oth["class"] == "real") & (oth.within_2pct.astype(str).str.upper() != "TRUE")].copy()
print(f"{lab}: PASS -> ON_HOLD specimens: {len(moved)}; their real secondaries more than 2% away: {len(far)}", flush=True)
out = []
for r in far.itertuples():
    sq = seqd.get((r.pid, r.Contig_ID), "")
    k = km(sq) if sq else set()
    src = "not found"
    for name, cands in [("partner plate", by_plate[plate[r.pid]] - {r.pid}),
                        ("UMI plate", by_umi[umi[r.pid]] - by_plate[plate[r.pid]] - {r.pid})]:
        for c in sorted(cands, key=lambda c: -len(k & prim_km[c]))[:1]:   # best candidate only
            sh = len(k & prim_km[c]) / len(k) if k else 0
            if sh >= 0.9:
                src = name; break
            if sh < 0.5 or FAST:
                continue
            dd, ov = overlap_distance(prim[c], sq)
            if ov >= 500 and ov >= 0.8 * min(len(sq), len(prim[c])) and 100 * dd / ov <= 2:
                src = name; break
        if src != "not found":
            break
    out.append({"pid": r.pid, "reads": r.reads, "main_reads": r.main_reads,
                "share": r.reads / r.main_reads if r.main_reads else None, "pct": r.distance_pct,
                "comparable": str(r.comparable).upper() == "TRUE",
                "other_family": str(r.other_family).upper() == "TRUE",
                "same_species": r.s_primary not in ("None", "", None) and r.s_primary == prim_s.get(r.pid),
                "same_BIN": str(r.otu_primary).startswith("BOLD:") and r.otu_primary == prim_bin.get(r.pid),
                "possible_NUMT": bool(sq) and not has_stop_free_orf(sq), "carry_over": src})
o = pd.DataFrame(out)
o.to_csv(os.path.join(d, f"onhold_profile_{lab}.csv"), index=False)
n = len(o)
pc = lambda x: f"{x} ({100 * x / n:.0f}%)"
print("\n--- far secondaries:", n)
print("reads:", pd.cut(o.reads, [4, 9, 19, 49, 1e9], labels=["5-9", "10-19", "20-49", "50+"]).value_counts().sort_index().to_dict())
print("share of the primary's reads:", pd.cut(o.share, [0, .05, .1, .25, 1e9], labels=["<5%", "5-10%", "10-25%", "25%+"]).value_counts().sort_index().to_dict())
print("distance:", pd.cut(o.pct, [2, 3, 5, 10, 100], labels=["2-3%", "3-5%", "5-10%", ">10%"]).value_counts().sort_index().to_dict(),
      "| not comparable:", int((~o.comparable).sum()))
print("different family/order label:", pc(int(o.other_family.sum())), "| same species:", pc(int(o.same_species.sum())),
      "| same BIN:", pc(int(o.same_BIN.sum())))
print("possible NUMT:", pc(int(o.possible_NUMT.sum())), "| carry-over:", o.carry_over.value_counts().to_dict())
o["explained"] = (o.carry_over != "not found") | o.possible_NUMT
sp = o.groupby("pid").agg(all_expl=("explained", "all"), max_share=("share", "max"), any_other_fam=("other_family", "any"),
                          all_same_sp=("same_species", "all"))
print(f"\n--- per specimen ({len(sp)}):")
print("  every far secondary carry-over or possible NUMT:", int(sp.all_expl.sum()))
print("  ...of the rest, all far secondaries same species as the primary:", int((~sp.all_expl & sp.all_same_sp).sum()))
print("  ...of the rest, strongest far secondary under 5% of the primary's reads:", int((~sp.all_expl & ~sp.all_same_sp & (sp.max_share < .05)).sum()))
print("  remaining (unexplained, 5%+ of primary reads, not same species):", int((~sp.all_expl & ~sp.all_same_sp & (sp.max_share >= .05)).sum()))
print("  any far secondary from a different family/order:", int(sp.any_other_fam.sum()))
