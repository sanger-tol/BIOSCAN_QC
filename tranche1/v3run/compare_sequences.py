"""
Sequence check for the full rerun: is the barcode version 3.0 gives each specimen the same as the February 2026
rerun's, and the same as the one on BOLD (portal dump)? Every difference gets a reason where one is recorded.

    python3 compare_sequences.py <v3 run folder> <Feb 2026 rerun folder> <portal dump .tsv> <out folder>

Reads (only):
  <v3 run>/batches_v3.tsv, <v3 run>/<batch>/qc_v3/{qc_categories, filtered_sequences, bold_changes}_<batch>
  <Feb>/<batch or its split folders>/filtered_sequences_<label>.fasta and qc_portal_<label>.csv
  portal dump: sts_specimen.id, bold_nuc, bold_processid, bioscan_qc_sanger_qc_result
Writes:
  <out>/sequence_check_specimens.csv  one row per categorised specimen well (PASS and ON_HOLD) of v3
  <out>/sequence_check_summary.csv    counts per batch and comparison
Comparison of two sequences (upper case, gaps removed): identical; identical apart from N; one inside the other
(ends differ); different. A v3 sequence that differs from February is explained if bold_changes lists the
specimen (BIP correction or a replaced main sequence, with the reason). Test runs (comparison_only) are left out.
"""
import csv
import glob
import os
import sys

import pandas as pd

run, feb, dump, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def norm(s):
    return s.upper().replace("-", "") if isinstance(s, str) else ""


def compare(a, b):
    a, b = norm(a), norm(b)
    if not a or not b:
        return "missing"
    if a == b:
        return "identical"
    if a.replace("N", "") == b.replace("N", ""):
        return "identical apart from N"
    if a in b or b in a:
        return "ends differ"
    return "different"


def feb_sequences(batch, sources):
    names = [batch] if os.path.isdir(os.path.join(feb, batch)) else sources.split(",")
    seqs, dec = {}, {}
    for n in names:
        d = os.path.join(feb, n)
        fs = [f for f in glob.glob(os.path.join(d, "filtered_sequences_*.fasta"))]
        ps = glob.glob(os.path.join(d, "qc_portal_*.csv"))
        if fs:
            seqs.update(read_fasta(fs[0]))
        if ps:
            with open(ps[0]) as fh:
                has_header = "pid" in fh.readline()
            p = pd.read_csv(ps[0], dtype=str, header=0 if has_header else None,
                            names=None if has_header else ["pid", "category_decision", "description"])
            dec.update(dict(zip(p.pid, p.category_decision)))
    return seqs, dec


print("reading the portal dump", flush=True)
cols = ["sts_specimen.id", "bold_nuc", "bold_processid", "bioscan_qc_sanger_qc_result"]
pdump = pd.read_csv(dump, sep="\t", dtype=str, usecols=cols, low_memory=False)
pdump = pdump[pdump.bold_nuc.notna() & ~pdump.bold_nuc.isin(["None", ""])].drop_duplicates("sts_specimen.id")
bold = dict(zip(pdump["sts_specimen.id"], pdump.bold_nuc))
bold_pid = dict(zip(pdump["sts_specimen.id"], pdump.bold_processid))
print(f"  {len(bold)} specimens with a sequence on BOLD", flush=True)

batches = pd.read_csv(os.path.join(run, "batches_v3.tsv"), sep="\t", dtype=str)
rows = []
for _, b in batches.iterrows():
    if b.comparison_only == "yes":
        continue
    d = os.path.join(run, b.batch, "qc_v3")
    cf = os.path.join(d, f"qc_categories_{b.batch}.csv")
    if not os.path.exists(cf):
        continue
    cat = pd.read_csv(cf, dtype=str)
    cat = cat[cat.category_decision.isin(["PASS", "ON_HOLD"])]
    new = read_fasta(os.path.join(d, f"filtered_sequences_{b.batch}.fasta"))
    ch_f = os.path.join(d, f"bold_changes_{b.batch}.csv")
    ch = pd.read_csv(ch_f, dtype=str) if os.path.exists(ch_f) else pd.DataFrame(columns=["pid", "change", "replacement_reason"])
    why = {r.pid: (r.change + (f": {r.replacement_reason}" if isinstance(r.replacement_reason, str) and r.replacement_reason else ""))
           for r in ch.itertuples()}
    fseq, fdec = feb_sequences(b.batch, b.sources)
    for r in cat.itertuples():
        s_new = new.get(r.pid, "")
        spec = r.specimen_id if isinstance(r.specimen_id, str) and r.specimen_id else r.pid
        vs_feb = compare(s_new, fseq.get(r.pid)) if r.pid in fseq else "not in Feb FASTA"
        vs_bold = compare(s_new, bold.get(spec)) if spec in bold else "not on BOLD"
        reason = why.get(r.pid, "")
        explained = ("" if vs_feb in ("identical", "not in Feb FASTA") else
                     "explained" if reason else "UNEXPLAINED")
        rows.append(dict(batch=b.batch, pid=r.pid, specimen_id=spec, decision=r.category_decision,
                         category=r.category, bold_upload=r.bold_upload,
                         feb_decision={"YES": "PASS"}.get(fdec.get(r.pid, ""), fdec.get(r.pid, "")),
                         vs_feb=vs_feb, vs_bold=vs_bold, change_reason=reason, feb_difference=explained,
                         bold_processid=bold_pid.get(spec, ""), length=len(norm(s_new))))
    print(f"  {b.batch}: {len(cat)}", flush=True)

s = pd.DataFrame(rows)
s.to_csv(os.path.join(out, "sequence_check_specimens.csv"), index=False)
summ = []
for (bt, k), g in [((x, "vs_feb"), y) for x, y in s.groupby("batch")] + [((x, "vs_bold"), y) for x, y in s.groupby("batch")]:
    vc = g[g.bold_upload == "yes"][k].value_counts().to_dict()
    summ.append(dict(batch=bt, comparison=k, **vc))
pd.DataFrame(summ).fillna(0).to_csv(os.path.join(out, "sequence_check_summary.csv"), index=False)
up = s[s.bold_upload == "yes"]
print("\nPASS for BOLD:", len(up))
print("vs February:\n" + up.vs_feb.value_counts().to_string())
print("vs BOLD:\n" + up.vs_bold.value_counts().to_string())
print("differences from February not explained by bold_changes:", int((up.feb_difference == "UNEXPLAINED").sum()))
