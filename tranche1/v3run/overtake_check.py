"""
Category 19 wells where a same-family other sequence (5+ reads) has more reads than the main and the extra row itself
carries no replacement note (16 Dec 2026). Reads only.

    python3 BIOSCAN_QC_dev/tranche1/v3run/overtake_check.py      (run from data_checks)

For each well: was the mBRAVE main replaced (a row with note 'former main sequence, replaced ...' in other_sequences),
does the stronger extra have an mBRAVE family name, and is it stop-free (invertebrate mitochondrial code 5, TAA/TAG
stops, 6 frames, as v3_stop_free in categories_v3.R; the sequence is the QC v3 one from all_arthropod_sequences).
The BIP replacement only takes a stop-free NAMED arthropod sequence (same family if the main is named), so an unnamed
or stop-codon extra can be stronger than the new main. Writes v3_full2/overtake_check/wells.csv.
"""
import os
import pandas as pd

R = "v3_full2"; OUT = f"{R}/overtake_check"; os.makedirs(OUT, exist_ok=True)
STOP = {"TAA", "TAG"}
comp = str.maketrans("ACGT", "TGCA")


def stop_free(s):
    s = "".join(c for c in str(s).upper() if c in "ACGTN")
    for x in (s, s.translate(comp)[::-1]):
        for f in range(3):
            cod = [x[i:i + 3] for i in range(f, len(x) - 2, 3)]
            if not any(c in STOP for c in cod):
                return True
    return False


W = pd.read_csv(f"{R}/v31_estimate/wells_v31.csv.gz", dtype=str)
rows = []
for b in sorted(W.batch.unique()):
    o = pd.read_csv(f"{R}/{b}/qc_v3/other_sequences_{b}.csv", dtype=str, keep_default_na=False)
    c19 = set(W.pid[(W.batch == b) & (W.cat_v3 == "19")])
    x = o[o.pid.isin(c19) & (o["class"] == "real") & (o.pass_reason == "same family") & (o.note == "") &
          (pd.to_numeric(o.reads) > pd.to_numeric(o.main_reads))]
    if not len(x):
        continue
    a = pd.read_csv(f"{R}/{b}/qc_v3/all_arthropod_sequences_{b}.csv", dtype=str, low_memory=False,
                    usecols=["pid", "Contig_ID", "sequence", "assignment"])
    seq = dict(zip(zip(a.pid, a.Contig_ID), a.sequence))
    for r in x.itertuples():
        notes = o[(o.pid == r.pid) & (o.note != "")].note.tolist()
        rows.append(dict(batch=b, pid=r.pid, extra_contig=r.Contig_ID, extra_reads=r.reads, main_reads=r.main_reads,
                         extra_mbrave_family=r.f_primary, main_replaced="; ".join(sorted(set(notes))) or "no",
                         extra_stop_free=stop_free(seq.get((r.pid, r.Contig_ID), "")), distance_pct=r.distance_pct))
d = pd.DataFrame(rows)
d["explained"] = (d.main_replaced != "no") & ((d.extra_mbrave_family == "None") | ~d.extra_stop_free)
d.to_csv(f"{OUT}/wells.csv", index=False)
print(len(d), "extras in", d.pid.nunique(), "wells")
print(pd.crosstab([d.main_replaced.str[:60], d.extra_mbrave_family == "None"], d.extra_stop_free))
print("explained by the replacement rule:", d.explained.sum())
print(d[~d.explained].to_string())
