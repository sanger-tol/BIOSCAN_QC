"""
Figures for the tranche 1b / tranche 2 evidence summary (team presentation). Plain style, as in the README figures.

    python BIOSCAN_QC_dev/tranche1/docs/figures/make_figures.py      (run from data_checks; writes PNGs next to this file)

Sources (all read only):
  image checks      BIOSCAN_QC_dev/tranche1/samefamily_test/{samefamily_check,image_check2..6}.csv (Lyndall, strict scoring)
  cascade           bip_qc_test/<batch>/qc_t1/cascade_<batch>.csv (cascade.py, 26 Nov tranche 1 run = 1b without rule A)
  inferred family   bip_qc_test/<batch>/qc_t1/infer_family_calibration_<batch>.csv (infer_family.py)
  decisions         Feb 2026 rerun, tranche 1a (job 234426), tranche 1b without rule A (job 258827): counts from the logs
  BIP               BIP v1.1.0 results (CHANGELOG, 30 Nov - 1 Dec 2026); end trimming from bip_comparison/ (v1.0.1)
"""
import math
import os
from difflib import SequenceMatcher

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

OUT = os.path.dirname(os.path.abspath(__file__))
T = "BIOSCAN_QC_dev/tranche1/samefamily_test"
B = ["batch43_0", "batch10", "batch61"]
GREY, DARK, ACC, RED, LIGHT = "#9e9e9e", "#424242", "#1f5fa8", "#b23a3a", "#d9d9d9"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titleweight": "bold", "axes.titlesize": 11, "font.family": "DejaVu Sans"})


def cp(k, n):
    """Exact binomial 95% interval, in %."""
    cdf = lambda p, kk: sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(kk + 1))
    def bis(fn):
        lo, hi = 0.0, 1.0
        for _ in range(60):
            m = (lo + hi) / 2
            lo, hi = (m, hi) if fn(m) else (lo, m)
        return m
    hi = bis(lambda p: cdf(p, k) > 0.025)
    lo = 0 if k == 0 else bis(lambda p: 1 - cdf(p, k - 1) < 0.025)
    return 100 * lo, 100 * hi


def panel(ax, letter):
    ax.text(-0.02, 1.06, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", ha="right")


def rate_bars(ax, rows, title, accent=()):
    """rows: (label, k, n). Horizontal bars of % with exact 95% interval and 'k of n'."""
    y = list(range(len(rows)))[::-1]
    for yi, (lab, k, n) in zip(y, rows):
        p = 100 * k / n
        lo, hi = cp(k, n)
        ax.barh(yi, p, color=ACC if lab in accent else GREY, height=0.6)
        ax.plot([lo, hi], [yi, yi], color=DARK, lw=1.2)
        ax.plot([lo, lo], [yi - .15, yi + .15], color=DARK, lw=1.2)
        ax.plot([hi, hi], [yi - .15, yi + .15], color=DARK, lw=1.2)
        ax.text(hi + 2, yi, f"{k} of {n}", va="center", fontsize=9,
                color=ACC if lab in accent else DARK, fontweight="bold" if lab in accent else "normal")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlim(0, 100)
    ax.set_xlabel("Photos showing two insects (%), whisker = 95% interval")
    ax.set_title(title, loc="left")


# ---------- image check data (whole specimens, judgeable) ----------
nm = lambda x: isinstance(x, str) and x not in ("None", "", "nan")
c1 = pd.read_csv(f"{T}/samefamily_check.csv", dtype=str)
c1 = c1[c1.organism_part == "whole"].assign(v=lambda d: d.verdict_one_or_two_insects.map({"1": "Y", "2": "N"}),
                                             named=lambda d: d.main_f.apply(nm) & d.f_primary.apply(nm))
ck = {k: pd.read_csv(f"{T}/image_check{k}.csv", dtype=str) for k in (2, 3, 4, 5, 6)}
for k, d in ck.items():
    d["v"] = d.one_insect_Y_N.fillna("").str.strip().str.upper()
    d["whole"] = d.organism_part.fillna("").str.contains("WHOLE")
    d["share"] = pd.to_numeric(d.sec_share_pct, errors="coerce")
    d["named"] = d.main_family.apply(nm) & d.sec_family.apply(nm)
kn = lambda d: (int((d.v == "N").sum()), int(d.v.isin(["Y", "N"]).sum()))
g2 = ck[2][ck[2].whole]
gap = pd.concat([c1[["v", "named"]], g2[g2.group.str.startswith("1_gap")][["v", "named"]]])
other_np = pd.concat([ck[3][ck[3].whole], ck[4][ck[4].whole], ck[5][ck[5].whole]])
band = lambda lo, hi: kn(other_np[(other_np.share >= lo) & (other_np.share < hi)])

# ---------- Figure 1: decisions, step by step ----------
casc = pd.concat([pd.read_csv(f"bip_qc_test/{b}/qc_t1/cascade_{b}.csv", index_col=0) for b in B])
fail = 650 + 18
base_pass, base_hold = 14392, 4454                    # 1b without rule A (job 258827)
steps = [("February 2026 rerun", 17620, 1226, 668, "measured"),
         ("Tranche 1a (as documented)", 14233, 4613, 668, "measured"),
         ("1b: weak extras pass (17/18)", base_pass, base_hold, fail, "measured"),
         ("+ rule A (category 19)", 17325, 1521, fail, "measured"),          # job 316289
         ("+ inferred names, 15% cap", 17227, 1619, fail, "measured"),       # job 340021 (1c)
         ("+ release rule (other family <10%)", 17416, 1430, fail, "measured")]  # job 340072 (1d)
steps.append(("Tranche 2: BIP, category 20,\nNUMT secondaries ignored", 17362, 1484, fail, "measured"))   # job 368395
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw={"width_ratios": [1.6, 1], "wspace": 0.75})
y = list(range(len(steps)))[::-1]
for yi, (lab, p, h, f_, kind) in zip(y, steps):
    a1.barh(yi, p, color=ACC if kind == "measured" else "#7ea6d6", height=0.62)
    a1.barh(yi, h, left=p, color=GREY, height=0.62)
    a1.barh(yi, f_, left=p + h, color=LIGHT, height=0.62)
    a1.text(p / 2, yi, f"{p:,}", ha="center", va="center", color="white", fontsize=9, fontweight="bold")
    a1.text(p + h + f_ + 150, yi, f"{h:,} on hold", ha="left", va="center", color="black", fontsize=9)
a1.set_yticks(y)
a1.set_yticklabels([s[0] + ("" if s[4] == "measured" else " *") for s in steps])
a1.set_xlabel("Specimens (batch43_0, batch10, batch61; 19,514)")
a1.set_title("PASS (blue) and ON_HOLD (grey) at each step", loc="left")
a1.set_xlim(0, 22500)
a1.set_xticks([0, 5000, 10000, 15000, 20000])
a1.set_xticklabels(["0", "5,000", "10,000", "15,000", "20,000"])
panel(a1, "A")
held = casc.loc[~casc["A15+R10+N4"], "still_held_by"].value_counts()
order = ["other family, parasitoid/predator pair", "other family, 10%+ of reads", "same family, over 15% or not comparable",
         "family name missing (not inferable)", "5-49 read main"]
vals = [int(held.get(o, 0)) for o in order]
a2.barh(range(len(order))[::-1], vals, color=GREY, height=0.6)
for yi, v in zip(range(len(order))[::-1], vals):
    a2.text(v + 10, yi, f"{v:,}", va="center", fontsize=9)
a2.set_yticks(range(len(order))[::-1])
a2.set_yticklabels([o.replace(", ", ",\n", 1) for o in order], fontsize=9)
a2.set_xlabel("Specimens still ON_HOLD after every step")
a2.set_title(f"What would still hold them * ({sum(vals):,})", loc="left")
panel(a2, "B")
fig.text(0.01, -0.02, "All steps in A are measured full QC runs. * B: estimate from the 26 Nov tranche 1 run (cascade.py); Figure 7 has the measured 1d breakdown. "
         "Light grey at the end of each bar in A: FAILED/EXCLUDED (668).", fontsize=8, color=DARK)
fig.tight_layout()
fig.savefig(f"{OUT}/fig1_decisions_by_step.png", dpi=200, bbox_inches="tight")

# ---------- Figure 2: rule A (category 19) ----------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.4), gridspec_kw={"width_ratios": [1.5, 0.8, 1]})
rows = [("Same family, both named", *kn(gap[gap.named])),
        ("Family name missing", *kn(gap[~gap.named])),
        ("Other family, 50%+ of reads", *kn(ck[3][ck[3].whole])),
        ("Other order, parasitoid/predator incl.", *kn(g2[g2.group == "2_control_other_order"]))]
rate_bars(axs[0], rows, "Two insects in the photo", accent=("Same family, both named",))
panel(axs[0], "A")
exp, obs = [10, 22, 17], [99, 99, 98]
x = range(3)
axs[1].bar([i - .2 for i in x], exp, width=.4, color=GREY, label="expected by chance")
axs[1].bar([i + .2 for i in x], obs, width=.4, color=ACC, label="observed")
for i in x:
    axs[1].text(i - .2, exp[i] + 2, f"{exp[i]}%", ha="center", fontsize=8)
    axs[1].text(i + .2, obs[i] + 2, f"{obs[i]}%", ha="center", fontsize=8)
axs[1].set_xticks(list(x))
axs[1].set_xticklabels(B)
axs[1].set_ylim(0, 110)
axs[1].set_ylabel("Far secondaries with the main's family (%)")
axs[1].set_title("Same family is not chance", loc="left")
axs[1].legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2)
panel(axs[1], "B")
cal = pd.concat([pd.read_csv(f"bip_qc_test/{b}/qc_t1/infer_family_calibration_{b}.csv") for b in B])
cal["band"] = pd.cut(cal.pct, [-0.01, 2, 5, 8, 10, 15, 100], labels=["0-2", "2-5", "5-8", "8-10", "10-15", ">15"])
g = cal.groupby("band", observed=True).agg(n=("agree", "size"), a=("agree", "mean"))
axs[2].bar(range(len(g)), 100 * g.a, color=[ACC if b in ("0-2", "2-5") else GREY for b in g.index], width=.6)
for i, (n, a) in enumerate(zip(g.n, g.a)):
    axs[2].text(i, 100 * a + 2, f"{100 * a:.0f}%\nn={n:,}", ha="center", fontsize=8)
axs[2].axvline(1.5, color=DARK, ls="--", lw=1)
axs[2].text(1.55, 15, "5% limit", fontsize=8, color=DARK)
axs[2].set_xticks(range(len(g)))
axs[2].set_xticklabels(g.index)
axs[2].set_ylim(0, 118)
axs[2].set_xlabel("Distance to closest named main (%)")
axs[2].set_ylabel("Its family is the right one (%)")
axs[2].set_title("Inferring a missing family name", loc="left")
panel(axs[2], "C")
fig.tight_layout()
fig.savefig(f"{OUT}/fig2_rule_A.png", dpi=200, bbox_inches="tight")

# ---------- Figure 3: release rule (other family, by read share) ----------
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw={"width_ratios": [1.15, 1]})
pts = []
for _, r in c1.iterrows():
    pts.append((100 * float(r.share), float(r.pct), r.v, "same" if r.named else "missing"))
for k, d in ck.items():
    for _, r in d[d.whole & d.v.isin(["Y", "N"])].iterrows():
        if not nm(str(r.sec_distance_pct)) or pd.isna(r.share):
            continue
        rel = "same" if r.named and r.main_family == r.sec_family else ("missing" if not r.named else "other")
        pts.append((r.share, float(r.sec_distance_pct), r.v, rel))
P = pd.DataFrame(pts, columns=["share", "dist", "v", "rel"]).dropna()
mk = {"same": "o", "other": "^", "missing": "s"}
for rel, m in mk.items():
    s = P[(P.rel == rel) & (P.v == "Y")]
    a1.scatter(s.share, s.dist, marker=m, s=18, facecolor="none", edgecolor=GREY, lw=.8, label=f"one insect, {rel} family")
for rel, m in mk.items():
    s = P[(P.rel == rel) & (P.v == "N")]
    if len(s):
        a1.scatter(s.share, s.dist, marker=m, s=40, color=RED, label=f"two insects, {rel} family")
a1.set_xscale("log")
a1.set_xticks([1, 10, 100, 1000])
a1.set_xticklabels(["1%", "10%", "100%", "1000%"])
a1.axvline(10, color=DARK, ls="--", lw=1)
a1.text(10.5, 43, "10%", fontsize=8)
a1.set_xlabel("Secondary's reads as % of the main's reads (log)")
a1.set_ylabel("Distance from the main sequence (%)")
a1.set_title(f"Every photographed whole specimen ({len(P)})", loc="left")
a1.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3)
a1.set_ylim(-2, 46)
panel(a1, "A")
rows = [("under 5%", *band(0, 5)), ("5-10%", *band(5, 10)), ("10-25%", *band(10, 25)),
        ("25-50%", *band(25, 50)), ("50% or more", *band(50, 1e9))]
rate_bars(a2, rows, "Other family, no parasitoid/predator pair", accent=("under 5%", "5-10%"))
a2.set_ylabel("Secondary's share of the main's reads")
panel(a2, "B")
fig.tight_layout()
fig.savefig(f"{OUT}/fig3_release_rule.png", dpi=200, bbox_inches="tight")

# ---------- Figure 4: Decision 4 (possible-NUMT secondaries) ----------
d6 = ck[6]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 3.6), gridspec_kw={"width_ratios": [1.2, 1]})
rows = [("NUMT weaker than the main", *kn(d6[d6.whole & (d6.share <= 100)])),
        ("NUMT stronger than the main", *kn(d6[d6.whole & (d6.share > 100)])),
        ("Named same family (for comparison)", *kn(gap[gap.named])),
        ("Other family, 50%+ (for comparison)", *kn(ck[3][ck[3].whole]))]
rate_bars(a1, rows, "Two insects in the photo (check 6)", accent=("NUMT weaker than the main", "NUMT stronger than the main"))
panel(a1, "A")
cats = ["Whole", "Legs", "Abdomen"]
vals = {v: [int(((d6.organism_part.str.upper().str.contains(c.upper().rstrip("S"))) & (d6.v == v)).sum()) for c in cats]
        for v in ["Y", "U", "N"]}
left = [0] * 3
for v, col, labl in [("Y", ACC, "one insect"), ("U", LIGHT, "can't tell"), ("N", RED, "two insects")]:
    a2.barh(range(3)[::-1], vals[v], left=left, color=col, label=labl, height=.6)
    left = [l + x for l, x in zip(left, vals[v])]
a2.set_yticks(range(3)[::-1])
a2.set_yticklabels(cats)
a2.set_xlabel("Specimens held only by possible-NUMT secondaries (50)")
a2.legend(frameon=False, fontsize=8)
a2.set_title("Scores by sample type", loc="left")
panel(a2, "B")
fig.tight_layout()
fig.savefig(f"{OUT}/fig4_numt_secondaries.png", dpi=200, bbox_inches="tight")

# ---------- Figure 5: BIP ----------
fig, axs = plt.subplots(1, 4, figsize=(20, 4.2))
dec = ["PASS", "ON_HOLD", "FAILED"]
tot, corr = [273, 47, 2], [104, 13, 1]
axs[0].bar(range(3), tot, color=GREY, width=.6, label="main sequence with a stop codon")
axs[0].bar(range(3), corr, color=ACC, width=.6, label="corrected by BIP")
for i in range(3):
    axs[0].text(i, tot[i] + 5, f"{corr[i]} of {tot[i]}", ha="center", fontsize=9)
axs[0].set_xticks(range(3))
axs[0].set_xticklabels(dec)
axs[0].set_ylabel("Main sequences (5+ reads)")
axs[0].set_title("BIP corrects 118 of 322 (37%)", loc="left")
axs[0].legend(frameon=False, fontsize=8)
panel(axs[0], "A")
fx = ["1", "2", "3", "4+ (cap)"]
v = [147, 32, 10, 6]
axs[1].bar(range(4), v, color=[ACC, GREY, GREY, LIGHT], width=.6)
for i, x in enumerate(v):
    axs[1].text(i, x + 2, str(x), ha="center", fontsize=9)
axs[1].axvline(2.5, color=DARK, ls="--", lw=1)
axs[1].text(2.55, 120, "cap = 3", fontsize=8)
axs[1].set_xticks(range(4))
axs[1].set_xticklabels(fx)
axs[1].set_xlabel("Separate fixes needed")
axs[1].set_ylabel("PASS main sequences")
axs[1].set_title("Fixes per correction (blue: ampliseq-supported)", loc="left")
panel(axs[1], "B")
# end trimming and N padding if BIP's ends were used (v1.0.1 run in bip_comparison)
def rd(p):
    out, h = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            h = line[1:].split()[0].split("|")[0]
            out[h] = ""
        elif h:
            out[h] += line
    return out
inp = rd("bip_comparison/bip_input.fasta")
bo = rd("bip_comparison/bip_output/edited_seqs.fasta")
bo.update(rd("bip_comparison/bip_output/problem_seqs.fasta"))
tr, pdg = [], []
for k, s in bo.items():
    if k not in inp:
        continue
    o, b_ = inp[k].upper().replace("-", ""), s.upper()
    ops = SequenceMatcher(None, o, b_, autojunk=False).get_opcodes()
    f0, l0 = ops[0], ops[-1]
    t = (f0[2] - f0[1] if f0[0] == "delete" else 0) + (l0[2] - l0[1] if l0[0] == "delete" and len(ops) > 1 else 0)
    p = ((f0[4] - f0[3]) if f0[0] == "insert" and set(b_[f0[3]:f0[4]]) <= {"N"} else 0) + \
        ((l0[4] - l0[3]) if l0[0] == "insert" and len(ops) > 1 and set(b_[l0[3]:l0[4]]) <= {"N"} else 0)
    tr.append(t)
    pdg.append(p)
bins = [-1, 0, 5, 10, 20, 50, 10000]
labs = ["0", "1-5", "6-10", "11-20", "21-50", ">50"]
ct = pd.cut(pd.Series(tr), bins, labels=labs).value_counts().sort_index()
cpd = pd.cut(pd.Series(pdg), bins, labels=labs).value_counts().sort_index()
xx = range(len(labs))
axs[2].bar([i - .2 for i in xx], ct.values, width=.4, color=GREY, label="bases trimmed off")
axs[2].bar([i + .2 for i in xx], cpd.values, width=.4, color=ACC, label="N added")
axs[2].set_xticks(list(xx))
axs[2].set_xticklabels(labs)
axs[2].set_xlabel("Bases changed at the two ends")
axs[2].set_ylabel(f"Sequences ({len(tr):,})")
axs[2].set_title("If BIP's ends were used (we keep mBRAVE's)", loc="left")
axs[2].legend(frameon=False, fontsize=8)
panel(axs[2], "C")
# D: are multi-fix corrections right? (check_fixes.py: closest unedited stop-free main of the same BIN)
cf = pd.read_csv("bip_qc_test/results/check_fixes.csv")
grp = ["1 fix (sample)", "2-3 fixes", "4+ fixes (cap)"]
res = [("better", ACC, "closer to its own BIN"), ("same", GREY, "no change"), ("worse", RED, "further away")]
left = [0] * 3
for r_, col, lab_ in res:
    vals_ = [int(((cf.group == g_) & (cf.result == r_)).sum()) for g_ in grp]
    axs[3].barh(range(3)[::-1], vals_, left=left, color=col, height=.6, label=lab_)
    for yi, (l_, v_) in zip(range(3)[::-1], zip(left, vals_)):
        if v_:
            axs[3].text(l_ + v_ / 2, yi, str(v_), ha="center", va="center", fontsize=9, color="white" if col != GREY else "black")
    left = [l_ + v_ for l_, v_ in zip(left, vals_)]
axs[3].set_yticks(range(3)[::-1])
axs[3].set_yticklabels(["1 fix (sample)", "2-3 fixes", "4+ fixes (cap)"])
axs[3].set_xlabel("PASS main sequences with a same-BIN reference")
axs[3].set_title("After correction vs before: none worse", loc="left")
axs[3].legend(frameon=False, fontsize=8, loc="lower right")
panel(axs[3], "D")
fig.tight_layout()
fig.savefig(f"{OUT}/fig5_bip.png", dpi=200, bbox_inches="tight")
print("written:", sorted(f for f in os.listdir(OUT) if f.endswith(".png")))
print("steps:", [(s[0], s[1], s[2]) for s in steps])

# ---------- Figure 6: original QC (February 2026 rerun) vs QC v3 1b with category 19 ----------
# counts from job 316289 (compare_tranche1.py, February 2026 rerun vs qc_t1b), three batches summed
moves = [("Still PASS, relabelled: weak extras now recorded\n(1-3 -> 4-7, 17/18)", 6811, GREY),
         ("Still PASS: same-family far secondary\n(4-7 -> 19)", 2933, ACC),
         ("Still PASS: category 8 now assigned\n(4-7 -> 8; never assigned before)", 218, ACC),
         ("FAILED now with a category and reason\n(-> 13-16)", 668, LIGHT),
         ("PASS -> ON_HOLD: far secondary of another\nfamily or unnamed (-> 9, 10, 12)", 316, RED),
         ("ON_HOLD -> PASS: only weak extras\n(11 -> 3, 18)", 21, ACC),
         ("Still ON_HOLD, relabelled (11 -> 12)", 64, GREY)]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 4.6), gridspec_kw={"width_ratios": [1.4, 1]})
y = list(range(len(moves)))[::-1]
for yi, (lab, n, col) in zip(y, moves):
    a1.barh(yi, n, color=col, height=.62)
    a1.text(n + 60, yi, f"{n:,}", va="center", fontsize=9)
a1.set_yticks(y)
a1.set_yticklabels([m[0] for m in moves], fontsize=9)
a1.set_xlabel("Specimens (batch43_0, batch10, batch61)")
a1.set_xlim(0, 7800)
a1.set_title("Original QC vs 1b + category 19: 11,031 of 19,514 change category", loc="left")
panel(a1, "A")
# B: every step compared with the original QC (measured runs; compare_tranche1.py feb2026 lines)
stp = [("1a (as documented)", 3396, 9), ("1b (weak extras pass)", 3249, 21), ("1b + category 19", 316, 21),
       ("1c inferred names, 15% cap", 414, 21), ("1d release rule", 380, 176), ("Tranche 2 (BIP)", 434, 176)]
yy = list(range(len(stp)))[::-1]
for yi, (lab, out_, in_) in zip(yy, stp):
    if out_ is None:
        a2.text(-2000, yi, "run pending", ha="center", va="center", fontsize=8, color=DARK, style="italic")
        continue
    a2.barh(yi, -out_, color=RED, height=.6)
    a2.barh(yi, in_, color=ACC, height=.6)
    a2.text(-out_ - 60, yi, f"-{out_:,}", ha="right", va="center", fontsize=8)
    a2.text(in_ + 60, yi, f"+{in_}", ha="left", va="center", fontsize=8)
a2.axvline(0, color=DARK, lw=.8)
a2.set_yticks(yy)
a2.set_yticklabels([s_[0] for s_ in stp], fontsize=9)
a2.set_xlim(-4300, 900)
a2.set_xlabel("vs original QC: PASS -> ON_HOLD (red), ON_HOLD -> PASS (blue)")
a2.set_ylim(-0.6, len(stp) - 0.4)
a2.set_title("Each step against the original QC", loc="left")
panel(a2, "B")
fig.tight_layout()
fig.savefig(f"{OUT}/fig6_original_vs_v3.png", dpi=200, bbox_inches="tight")
print("fig6 written")
