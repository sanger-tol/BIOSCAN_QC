"""
Final concordance: February 2026 rerun vs QC v3 (v3_full2, with the control-mosquito fix). Numbers for the four
concordance slides (levels, BIOSCAN partners, per-well decisions, sequences). Reads only.

    python BIOSCAN_QC_dev/tranche1/v3run/concordance_final.py      (run from data_checks)

Reads  v3_full2/batches_v3.tsv; v3_full2/<batch>/qc_v3/{qc_categories, filtered_sequences, bold_changes,
       filtered_metadata}_<batch>; bioscan_qc/qc_reports_rerun_Feb2026/<batch or split>/{qc_portal_*.csv,
       filtered_sequences_*.fasta}; all_samples_manifests_corrected_20260814.csv (historical FACE flag only: the
       December dump has no exclusion column).
Writes v3_full2/concordance/ (refuses if it exists): levels.csv, groups.csv, transitions.csv, sequence_check.csv,
       wells.csv.gz, summary.txt
"""
import glob
import os
import sys

import pandas as pd

R, F, OUT = "v3_full2", "bioscan_qc/qc_reports_rerun_Feb2026", "v3_full2/concordance"
if os.path.exists(OUT):
    sys.exit(f"{OUT} exists: not overwriting")
os.makedirs(OUT)
log = []


def say(*x):
    s = " ".join(map(str, x))
    print(s)
    log.append(s)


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


bt = pd.read_csv(f"{R}/batches_v3.tsv", sep="\t", dtype=str)
bt = bt[bt.batch != "PCR1_volume_test"]

# ---- February 2026 rerun
FE = []
for r in bt.itertuples():
    names = [r.batch] if os.path.isdir(f"{F}/{r.batch}") else r.sources.split(",")
    if not any(os.path.isdir(f"{F}/{n}") for n in names):
        # February ran some merged batches as their splits (batch50 -> batch50_0 .. batch50_3)
        names = sorted(os.path.basename(p) for p in glob.glob(f"{F}/{r.batch}_[0-9]") if os.path.isdir(p))
    for n in names:
        ps = [p for p in glob.glob(f"{F}/{n}/qc_portal_*.csv") if not os.path.basename(p).startswith("._")]
        if not ps:
            continue
        fs = [p for p in glob.glob(f"{F}/{n}/filtered_sequences_*.fasta") if not os.path.basename(p).startswith("._")]
        h = "pid" in open(ps[0]).readline()
        p = pd.read_csv(ps[0], dtype=str, header=0 if h else None).iloc[:, :2]
        p.columns = ["pid", "feb_decision"]
        p = p[p.pid != "pid"]
        seq = fasta(fs[0]) if fs else {}
        FE.append(p.assign(feb_seq=p.pid.map(seq), batch=r.batch))
fe = pd.concat(FE)
fe["feb_decision"] = fe.feb_decision.replace({"YES": "PASS"})
fe = fe.drop_duplicates(["batch", "pid"])

# ---- QC v3
V = []
for b in bt.batch:
    d = f"{R}/{b}/qc_v3"
    q = pd.read_csv(f"{d}/qc_categories_{b}.csv", dtype=str)
    s = fasta(f"{d}/filtered_sequences_{b}.fasta")
    q["v3_seq"] = q.pid.map(s)
    c = f"{d}/bold_changes_{b}.csv"
    if os.path.exists(c):
        c = pd.read_csv(c, dtype=str, usecols=["pid", "change", "replacement_reason"]).drop_duplicates("pid")
        q = q.merge(c, on="pid", how="left")
    md = pd.read_csv(f"{d}/filtered_metadata_{b}.csv", dtype=str, low_memory=False,
                     usecols=lambda x: x in ["pid", "bip_outcome", "otu_primary"]).drop_duplicates("pid")
    V.append(q.merge(md, on="pid", how="left").assign(batch=b))
v = pd.concat(V)
m = v.merge(fe, on=["batch", "pid"], how="outer", indicator=True)
say("v3 wells", len(v), "| Feb wells", len(fe), "| in both", (m._merge == "both").sum(),
    "| v3 only by batch", m[m._merge == "left_only"].batch.value_counts().to_dict(),
    "| Feb only", (m._merge == "right_only").sum())
b = m[m._merge == "both"].copy()
say("batches compared:", b.batch.nunique())

# ---- groups
b["sid"] = b.specimen_id.fillna(b.pid)
b["pre"] = b.sid.str.extract(r"^([A-Za-z]+)")[0]
p1 = pd.read_csv("all_samples_manifests_corrected_20260814.csv", dtype=str,
                 usecols=["sts_specimen.id", "paper1_exclusion_categories"]).drop_duplicates("sts_specimen.id")
hist = set(p1[(p1.paper1_exclusion_categories == "EXCLUDED") & p1["sts_specimen.id"].str.startswith("FACE")]["sts_specimen.id"])
OTHER = {"TOL", "BGEP", "BGEG", "BGKU", "BGPT", "BGE", "POMS", "KNEP", "JARO", "SNST", "OXHP", "AYDI", "CEHN", "MEIE"}


def grp(r):
    if str(r.run_variant) in ("45cycles", "100nL", "50nL") or r.pre in ("BSN", "EDTA"):
        return "Internal (test runs, BSN, EDTA)"
    if r.sid.startswith(("RRHP_026", "RRHP_027")):
        return "Aphid plates (RRHP_026/027)"
    if r.sid in hist:
        return "Historical FACE"
    if r.pre in OTHER:
        return "Other projects"
    return "BIOSCAN partner"


b["group"] = b.apply(grp, axis=1)

# ---- levels
def dec(c):
    c = pd.to_numeric(c, errors="coerce")
    o = pd.Series(pd.NA, index=c.index, dtype="object")
    o[c.isin([1, 2, 3, 4, 5, 6, 7, 8, 17, 18, 19])] = "PASS"
    o[c.isin([9, 10, 11, 12, 20])] = "ON_HOLD"
    o[c.isin([13, 14, 15])] = "FAILED"
    o[c == 16] = "EXCLUDED"
    return o


LV = [("Feb", None), ("1a", "category_documented"), ("1b", "category_A"), ("1c", "category_A_infer"),
      ("1d", "category_release")]
for k, col in LV:
    b[k] = b.feb_decision if col is None else dec(b[col]).fillna(b.category_decision)
b["v3"] = b.category_decision
rows = []
for k in ["Feb", "1a", "1b", "1c", "1d", "v3"]:
    vc = b[k].value_counts()
    rows.append(dict(level=k, **{d: int(vc.get(d, 0)) for d in ["PASS", "ON_HOLD", "FAILED", "EXCLUDED"]},
                     pass_pct=round(100 * vc.get("PASS", 0) / len(b), 1)))
lv = pd.DataFrame(rows)
lv.to_csv(f"{OUT}/levels.csv", index=False)
say(lv.to_string(index=False))

# ---- groups
G = []
order = ["BIOSCAN partner", "Other projects", "Historical FACE", "Internal (test runs, BSN, EDTA)", "Aphid plates (RRHP_026/027)"]
for g_, x in list(b.groupby("group")) + [("All wells", b)]:
    G.append(dict(group=g_, wells=len(x), **{k: round(100 * (x[k] == "PASS").mean(), 1) for k in ["Feb", "1a", "1b", "1c", "1d", "v3"]},
                  v3_PASS=int((x.v3 == "PASS").sum()), feb_PASS=int((x.Feb == "PASS").sum()),
                  v3_FAILED_pct=round(100 * (x.v3 == "FAILED").mean(), 1),
                  v3_pass_of_sequenced=round(100 * (x.v3 == "PASS").sum() / (x.v3.isin(["PASS", "ON_HOLD"])).sum(), 1),
                  feb_pass_of_sequenced=round(100 * (x.Feb == "PASS").sum() / (x.Feb.isin(["PASS", "ON_HOLD"])).sum(), 1)))
gp = pd.DataFrame(G).set_index("group").loc[order + ["All wells"]]
gp.to_csv(f"{OUT}/groups.csv")
say(gp.to_string())
bp = b[b.group == "BIOSCAN partner"]
say("BIOSCAN partner 1d -> v3: NUMT ignored +", ((bp["1d"] != "PASS") & (bp.v3 == "PASS")).sum(),
    "| stop codon cat 20:", ((bp["1d"] == "PASS") & (bp.category == "20")).sum(),
    "| control mosquito cat 16:", (bp.category == "16").sum())

# ---- transitions
b["cat"] = b.category.str.replace(r"\.0$", "", regex=True)
t = b.groupby(["Feb", "v3"]).size().rename("wells").reset_index()
t["v3_categories"] = [", ".join(f"{c}: {n}" for c, n in b[(b.Feb == f) & (b.v3 == w)].cat.value_counts().items())
                      for f, w in zip(t.Feb, t.v3)]
t.to_csv(f"{OUT}/transitions.csv", index=False)
same = (b.Feb == b.v3).sum()
say(f"same decision: {same} of {len(b)} ({100 * same / len(b):.1f}%)")
say(t.to_string(index=False))
ff = b[(b.Feb == "FAILED") & b.v3.isin(["PASS", "ON_HOLD"])]
say("Feb FAILED -> PASS/ON_HOLD by batch:", ff.batch.value_counts().to_dict(), "| by group:", ff.group.value_counts().to_dict())


# ---- sequences
def norm(s):
    return s.upper().replace("-", "") if isinstance(s, str) else ""


def cmp(a, c):
    a, c = norm(a), norm(c)
    if not a or not c:
        return "missing"
    if a == c:
        return "identical"
    if a.replace("N", "") == c.replace("N", ""):
        return "identical apart from N"
    if a in c or c in a:
        return "ends differ"
    return "different"


s = b[(b.Feb == "PASS") & (b.v3 == "PASS")].copy()
s["seq"] = [cmp(x, y) for x, y in zip(s.v3_seq, s.feb_seq)]


def why(r):
    if r.seq == "identical":
        return "identical"
    if r.change == "main sequence replaced":
        return "main replaced (stop codon after BIP, or step 2.4)"
    if r.change == "corrected by BIP" or r.bip_outcome == "corrected":
        return "BIP correction (indel fixed)"
    if r.mbrave_main_contig != r.t1_main_contig:
        return "other contig chosen by the tranche 1 steps"
    if r.otu_primary == "BOLD:AAA3436":
        return "control mosquito as main"
    if r.pre in OTHER:
        return "other main than February, internal / other-project plates"
    return "other main than February, BIOSCAN partner"


s["why"] = s.apply(why, axis=1)
sc = pd.crosstab(s.why, s.seq, margins=True)
sc["bold_yes"] = s.groupby("why").bold_upload.apply(lambda x: (x == "yes").sum())
sc.to_csv(f"{OUT}/sequence_check.csv")
say("PASS in both:", len(s), "| identical:", (s.seq == "identical").sum(), f"({100 * (s.seq == 'identical').mean():.1f}%)")
say(sc.to_string())
say("partner-plate 'other main' wells:", s[s.why == "other main than February, BIOSCAN partner"][["batch", "pid", "seq", "bold_upload"]].to_string(index=False))
say("PASS for the first time (Feb ON_HOLD/FAILED):", ((b.Feb != "PASS") & (b.v3 == "PASS")).sum())
b.drop(columns=["v3_seq", "feb_seq"]).to_csv(f"{OUT}/wells.csv.gz", index=False)
open(f"{OUT}/summary.txt", "w").write("\n".join(log) + "\n")
