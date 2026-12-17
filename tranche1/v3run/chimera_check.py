"""
Are mBRAVE 'chimera' main sequences really chimeras? (16 Dec 2026). Reads only.

    python3 BIOSCAN_QC_dev/tranche1/v3run/chimera_check.py [run|summary]      (run from data_checks)

For every QC v3 well whose main sequence has an mBRAVE chimera label (otu_primary chimera*), using QC v3 sequences
(all_arthropod_sequences, 5+ reads):
  full: best identity of the whole main to any other main sequence of the batch (another specimen) or any other
        sequence in the same well (non-chimera), by 25-mer candidates (top 10) and align.py banded overlap alignment
        (500+ aligned bases, 80%+ of the shorter).
  halves: the main cut in two; each half aligned to the same kind of candidates (250+ aligned bases, 80%+ of the half).
Call: 'chimera supported' when the first half matches one sequence at 99%+ and the second half another at 99%+, the
two parents are more than 2% apart, and no sequence matches the whole main at 99%+; 'real barcode' when some other
specimen's main or well sequence matches the whole main at 99%+; otherwise 'unresolved'.
Writes v3_full2/chimera_check/{parts/<batch>.csv, chimera_wells.csv, chimera_examples.fasta}.
"""
import os, sys, time
from collections import defaultdict
import pandas as pd
sys.path.insert(0, "BIOSCAN_QC_dev/tranche1/contamination")
from align import align_identity_banded, clean  # noqa: E402

R = "v3_full2"; OUT = f"{R}/chimera_check"
mode = sys.argv[1] if len(sys.argv) > 1 else "run"
W = pd.read_csv(f"{R}/v31_estimate/wells_v31.csv.gz", dtype=str)


def best(q, cands, seqs, minlen):
    b = (0.0, None)
    for i in cands:
        ident, alen, cov = align_identity_banded(q, seqs[i])
        if alen >= minlen and cov >= 0.8 and ident > b[0]:
            b = (ident, i)
    return b


if mode == "run":
    t0 = time.time()
    for bt in sorted(W.batch.unique()):
        if os.path.exists(f"{OUT}/parts/{bt}.csv"):
            continue
        if time.time() - t0 > 140:
            print("stopping for time; rerun"); break
        a = pd.read_csv(f"{R}/{bt}/qc_v3/all_arthropod_sequences_{bt}.csv", dtype=str, low_memory=False,
                        usecols=["pid", "Contig_ID", "sequence", "assignment", "otu_primary", "rep_count_primary", "f_primary", "s_primary"])
        a["seq"] = a.sequence.map(lambda s: clean(str(s)))
        a = a[a.seq.str.len() >= 300].reset_index(drop=True)
        chi = a[(a.assignment == "primary") & a.otu_primary.str.startswith("chimera", na=False)]
        rows = []
        if len(chi):
            ok = ~a.otu_primary.str.startswith("chimera", na=False)
            pool = a[ok & ((a.assignment == "primary") | a.pid.isin(chi.pid))].reset_index(drop=True)
            seqs = list(pool.seq)
            idx = defaultdict(list)
            for i, s in enumerate(seqs):
                for j in range(0, len(s) - 24, 8):
                    idx[s[j:j + 25]].append(i)

            def cands(q, pid):
                h = defaultdict(int)
                for j in range(len(q) - 24):
                    for i in idx.get(q[j:j + 25], ()):
                        if pool.pid[i] != pid or pool.assignment[i] != "primary":
                            h[i] += 1
                c = sorted(h, key=h.get, reverse=True)[:10]
                c += [i for i in pool.index[(pool.pid == pid) & (pool.assignment != "primary")] if i not in c]
                return [i for i in c if not (pool.pid[i] == pid and pool.assignment[i] == "primary")]
            for r in chi.itertuples():
                q = r.seq; n = len(q) // 2
                f = best(q, cands(q, r.pid), seqs, 500)
                h1 = best(q[:n], cands(q[:n], r.pid), seqs, 250)
                h2 = best(q[n:], cands(q[n:], r.pid), seqs, 250)
                pdist = None
                if h1[1] is not None and h2[1] is not None and h1[1] != h2[1]:
                    pi, pa, pc = align_identity_banded(seqs[h1[1]], seqs[h2[1]])
                    pdist = round(100 * (1 - pi), 2) if pa >= 500 and pc >= 0.8 else None
                where = lambda i: "" if i is None else ("same well" if pool.pid[i] == r.pid else "other specimen")
                if f[0] >= 0.99:
                    call = "real barcode"
                elif h1[0] >= 0.99 and h2[0] >= 0.99 and h1[1] != h2[1] and (pdist is None or pdist > 2):
                    call = "chimera supported"
                else:
                    call = "unresolved"
                rows.append(dict(batch=bt, pid=r.pid, contig=r.Contig_ID, reads=r.rep_count_primary, otu=r.otu_primary,
                                 family=r.f_primary, species=r.s_primary, length=len(q),
                                 full_best=round(100 * f[0], 2), full_where=where(f[1]),
                                 half1_best=round(100 * h1[0], 2), half1_parent=None if h1[1] is None else pool.pid[h1[1]], half1_where=where(h1[1]),
                                 half2_best=round(100 * h2[0], 2), half2_parent=None if h2[1] is None else pool.pid[h2[1]], half2_where=where(h2[1]),
                                 parents_dist=pdist, call=call, seq=q))
        pd.DataFrame(rows).to_csv(f"{OUT}/parts/{bt}.csv", index=False)
        print(bt, len(rows), flush=True)

if mode == "summary":
    import glob
    d = pd.concat([pd.read_csv(f) for f in glob.glob(f"{OUT}/parts/*.csv") if os.path.getsize(f) > 5])
    d = d.merge(W[["batch", "pid", "cat_v3", "decision_v31", "partner"]], on=["batch", "pid"], how="left")
    d.drop(columns="seq").to_csv(f"{OUT}/chimera_wells.csv", index=False)
    print(len(d)); print(pd.crosstab(d.call, d.decision_v31, margins=True))
    print(pd.crosstab(d.call, d.full_where))
    d["ncat"] = d.cat_v3
    print(pd.crosstab(d.ncat, d.call))
    # examples: 4 per call among PASS partner wells, spread over batches
    ex = d[(d.decision_v31 == "PASS") & (d.partner.astype(str) == "True")]
    with open(f"{OUT}/chimera_examples.fasta", "w") as fh:
        for c in ["chimera supported", "unresolved", "real barcode"]:
            for r in ex[ex.call == c].drop_duplicates("batch").head(4).itertuples():
                fh.write(f">{r.pid}|{r.batch}|cat{r.ncat}|reads:{r.reads}|mBRAVE:{r.family}/{r.species}|{r.otu}|check:{c}\n{r.seq}\n")
