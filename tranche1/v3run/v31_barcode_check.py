"""QC v3 (v3_full2) vs QC v3.1 (v3_1): main sequence (filtered_sequences_<batch>.fasta) of every well in both runs. Reads only."""
import glob
import pandas as pd


def fasta(p):
    s, n, buf = {}, None, []
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            if n: s[n] = "".join(buf)
            n, buf = line[1:].split()[0], []
        elif line: buf.append(line)
    if n: s[n] = "".join(buf)
    return s


m = pd.read_csv("v3_1/checks/wells.csv.gz", dtype=str, usecols=["batch", "pid", "cat", "cat_v3", "category_decision", "dec_v3", "partner"])
rows = []
for b in sorted(m.batch.unique()):
    a, c = fasta(f"v3_full2/{b}/qc_v3/filtered_sequences_{b}.fasta"), fasta(f"v3_1/{b}/qc_v3/filtered_sequences_{b}.fasta")
    for p in set(a) | set(c):
        sa, sc = a.get(p, ""), c.get(p, "")
        rows.append((b, p, sa != "", sc != "", sa.upper().replace("-", "") == sc.upper().replace("-", "")))
d = pd.DataFrame(rows, columns=["batch", "pid", "in_v3", "in_v31", "same"]).merge(m, on=["batch", "pid"], how="left")
both = d[d.in_v3 & d.in_v31]
print("main sequences in both runs:", len(both), "| identical:", int(both.same.sum()), "| different:", int((~both.same).sum()))
print("only in v3:", int((d.in_v3 & ~d.in_v31).sum()), "| only in v3.1:", int((~d.in_v3 & d.in_v31).sum()))
x = both[~both.same]
print(x[["batch", "pid", "cat_v3", "cat", "dec_v3", "category_decision"]].head(20).to_string())
x.to_csv("v3_1/checks/barcode_differences.csv", index=False)
