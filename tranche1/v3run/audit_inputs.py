"""
Input audit before the full rerun: read every mBRAVE batch folder (read only) and report anything in the files that
the QC script could read differently from what mBRAVE meant (e.g. batch3: Group "#N/A" read as a comment).

    python3 audit_inputs.py <mbrave_batch_data> <BIOSCAN_umi_plates.csv> <out.csv> [folder ...]

One row per folder. Checks, per file type:
  stats (sample, control_neg, control_pos): '#' or quote characters (R read.table treats them as comment / quote),
    rows with a different number of fields from the header, missing QC columns, empty Sample Plate ID or UMI tags,
    UMI tag pairs not in the UMI plate file, duplicate labels, labels without a well (_A1), Group values
  network .tsv: '#' or quote characters, rows with a different number of fields, labels not in the stats files
  .fas: sequence names whose label is not in the .tsv
  completeness: fewer .tsv labels than half the sample wells with 5+ reads (batch32: 212 for 7,957 wells)
Standard library only.
"""
import collections
import csv
import os
import re
import sys

src, umi_file, out = sys.argv[1], sys.argv[2], sys.argv[3]
only = sys.argv[4:]
WELL = re.compile(r'_([A-P])(\d{1,2})(?=_|$)')
NEED = ["Label", "Count", "Group", "UMI Plate ID", "Sample Plate ID", "Forward UMI Label", "Reverse UMI Label"]
with open(umi_file, encoding="utf-8-sig") as f:
    U = {(r["Forward.UMI.Label"], r["Reverse.UMI.Label"]) for r in csv.DictReader(f)}


def plate(lab):
    return WELL.sub("", lab) if WELL.search(lab) else lab


def first(items, n=4):
    items = sorted(set(items))
    return "; ".join(items[:n]) + (f" (+{len(items) - n})" if len(items) > n else "")


rows = []
for d in sorted(only or os.listdir(src)):
    p = os.path.join(src, d)
    if not os.path.isdir(p):
        continue
    fs = os.listdir(p)
    raw = [x for x in fs if not x.startswith(("renamed_", "filtered_", "failed_", "._"))]
    stats = sorted(x for x in raw if x.endswith("_stats.txt"))
    tsvs = sorted(x for x in raw if x.endswith("consensusseq_network.tsv"))
    fas = sorted(x for x in raw if x.endswith("consensusseq.fas"))
    r = collections.OrderedDict(folder=d, n_stats=len(stats), n_tsv=len(tsvs), n_fas=len(fas))
    labels, hash_plates, quote_plates, badfield, notag, noplate, notinU, nowell, groups = [], [], [], 0, [], [], [], [], collections.Counter()
    missing_cols = set()
    wells5 = 0
    for s in stats:
        with open(os.path.join(p, s), encoding="utf-8", errors="replace") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            missing_cols |= set(NEED) - set(hdr)
            ix = {c: hdr.index(c) for c in NEED if c in hdr}
            for line in f:
                v = line.rstrip("\n").split("\t")
                if len(v) != len(hdr):
                    badfield += 1
                lab = v[0]
                labels.append(lab)
                try:
                    if s.endswith("_sample_stats.txt") and float(v[1]) >= 5:
                        wells5 += 1
                except (ValueError, IndexError):
                    pass
                if "#" in line:
                    hash_plates.append(plate(lab))
                if "'" in line or '"' in line:
                    quote_plates.append(plate(lab))
                g = lambda c: v[ix[c]].strip() if c in ix and ix[c] < len(v) else ""
                groups[g("Group")] += 1
                if not g("Sample Plate ID"):
                    noplate.append(plate(lab))
                fw, rv = g("Forward UMI Label"), g("Reverse UMI Label")
                if not fw or not rv:
                    notag.append(plate(lab))
                elif (fw, rv) not in U:
                    notinU.append(plate(lab))
                if not WELL.search(lab):
                    nowell.append(lab)
    dup = [k for k, c in collections.Counter(labels).items() if c > 1]
    L = set(labels)
    t_hash, t_quote, t_bad, t_notin, tsv_labels = [], [], 0, [], set()
    for t in tsvs:
        with open(os.path.join(p, t), encoding="utf-8", errors="replace") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            for line in f:
                v = line.rstrip("\n").split("\t")
                if len(v) != len(hdr):
                    t_bad += 1
                lab = v[0]
                tsv_labels.add(lab)
                if "#" in line:
                    t_hash.append(plate(lab))
                if "'" in line or '"' in line:
                    t_quote.append(plate(lab))
                if L and lab not in L:
                    t_notin.append(lab)
    fa_notin = []
    for fa in fas:
        with open(os.path.join(p, fa), encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith(">"):
                    lab = line[1:].split("|")[0].strip()
                    if tsv_labels and lab not in tsv_labels:
                        fa_notin.append(lab)
    r.update(stats_rows=len(labels), stats_hash=len(hash_plates), stats_hash_plates=first(hash_plates),
             stats_quote=len(quote_plates), stats_quote_plates=first(quote_plates), stats_bad_fields=badfield,
             stats_missing_cols=";".join(sorted(missing_cols)), no_plate_id=len(noplate), no_plate_id_plates=first(noplate),
             no_tags=len(notag), no_tags_plates=first(notag), tags_not_in_umi_file=len(notinU),
             tags_not_in_umi_plates=first(notinU), duplicate_labels=len(dup), duplicate_examples=first(dup, 3),
             labels_without_well=len(nowell), no_well_examples=first(nowell, 3),
             groups=first([f"{k}={v}" for k, v in groups.most_common()], 5),
             tsv_rows_hash=len(t_hash), tsv_hash_plates=first(t_hash), tsv_rows_quote=len(t_quote),
             tsv_quote_plates=first(t_quote), tsv_bad_fields=t_bad, tsv_labels_not_in_stats=len(set(t_notin)),
             tsv_not_in_stats_examples=first(t_notin, 3), fas_labels_not_in_tsv=len(set(fa_notin)),
             sample_wells_5plus_reads=wells5, tsv_labels=len(tsv_labels),
             tsv_incomplete=int(wells5 > 0 and len(tsv_labels) < 0.5 * wells5))
    rows.append(r)
    print(d, "done", flush=True)
new = not os.path.exists(out)
with open(out, "a", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    if new:
        w.writeheader()
    w.writerows(rows)
