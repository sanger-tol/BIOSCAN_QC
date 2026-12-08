"""
Full rerun (QC version 3.0): decide which mBRAVE folders make up each batch, and build link-only input folders.

    python3 make_inputs.py <mbrave_batch_data> <v3_run folder> [--write] [--only batch3,batch10,...]

Without --write it only prints the batch list it would build (check it first). With --write it creates, for each
batch, <v3_run>/<batch>/input/ (symbolic links to the raw mBRAVE files: *.consensusseq.fas, *_network.tsv and the
3 umi.*_stats.txt per split) and <v3_run>/<batch>/splits/sN/ (the same links, one folder per split, for BIP).
Nothing is copied and the mBRAVE folders are only read. Writes <v3_run>/batches_v3.tsv (batch, kind, sources, splits,
comparison_only). Rules agreed 6 Dec 2026:
  - a whole/merged folder is used where one exists (batch43, batch50_merged, batch51, batch52, batch53-66);
    its split folders are not run separately; batch43_merged is identical to batch43 (not run twice);
  - split-only batches are merged by links: batch38-42, 44-49 (_0-_3), batch39_rep (_rep_0-3), batch27_repeat
    (batch27_1-4), batch31-34_rerun (_0-3, re-sequenced 2025), batch35_repeat (_repeat_batch0-3), PCR1_volume_test
    (batch0-3, comparison only);
  - batch64: the cleaned copy (batch64_wasp_removed) only; stale folders are not run;
  - RnD batches are separate runs and are run.
Only raw mBRAVE files are linked: the stop-codon tool's leftovers (renamed_*, filtered_*, failed_*.fas) are ignored.
"""
import os
import re
import sys

src, out = sys.argv[1], sys.argv[2]
write = "--write" in sys.argv
only = set(sys.argv[sys.argv.index("--only") + 1].split(",")) if "--only" in sys.argv else None
dirs = sorted(d for d in os.listdir(src) if os.path.isdir(os.path.join(src, d)) and not d.startswith("."))

SKIP = {"batch43_merged": "identical to batch43", "batch64": "replaced by the cleaned copy batch64_wasp_removed",
        # 8 Dec 2026: the whole batch32 folder's network file has 212 rows (no secondary sequences) for 8,776 wells in its
        # stats file, so the QC cannot run on it; batch32 is run from its re-sequenced splits (batch32_rerun)
        "batch32": "network file incomplete (212 rows); the batch is run as batch32_rerun"}
GROUPS = {}   # new name -> member folders
for d in dirs:
    m = re.fullmatch(r"(batch\d+)_(\d)", d)
    if m:
        base = m.group(1)
        if base in ("batch27", "batch31", "batch32", "batch33", "batch34"):
            GROUPS.setdefault(base + ("_repeat" if base == "batch27" else "_rerun"), []).append(d)
        elif base + "_merged" in dirs or base in dirs and base in ("batch43", "batch51", "batch52"):
            SKIP[d] = f"part of {base} (whole folder used)"
        else:
            GROUPS.setdefault(base, []).append(d)
        continue
    for pat, name in [(r"(batch39)_rep_\d", "batch39_rep"), (r"(batch35)_repeat_batch\d", "batch35_repeat"),
                      (r"PCR1_volume_test_batch\d", "PCR1_volume_test")]:
        if re.fullmatch(pat, d):
            GROUPS.setdefault(name, []).append(d)
            break
    else:
        if "stale" in d:
            SKIP[d] = "stale (superseded)"
        elif "partial" in d:   # e.g. batch63_partial_Nov12: an early partial copy; the whole batch folder is run (8 Dec 2026)
            SKIP[d] = "partial copy (the whole batch folder is run)"
grouped = {m for ms in GROUPS.values() for m in ms}
batches = []
for d in dirs:
    if d in SKIP or d in grouped:
        continue
    batches.append((d.replace("_merged", ""), "whole", [d]))
for name, ms in sorted(GROUPS.items()):
    batches.append((name, "merged from splits", sorted(ms)))
batches.sort(key=lambda b: [int(x) if x.isdigit() else x for x in re.split(r"(\d+)", b[0])])


def raw_files(folder):
    names = sorted(n for n in os.listdir(folder) if not n.startswith(("._", ".")))
    fas = [n for n in names if n.endswith(".consensusseq.fas") and not n.startswith(("failed_", "renamed_", "filtered_"))]
    tsv = [n for n in names if n.endswith(".consensusseq_network.tsv")]
    stats = [n for n in names if n.startswith("umi.") and n.endswith("_stats.txt")]
    return fas, tsv, stats


def splits_of(folders):
    """[(split name, [(path, file)...])]: one split per .fas; its .tsv and stats share the stem before the first '.'"""
    out_ = []
    for f in folders:
        fas, tsv, stats = raw_files(os.path.join(src, f))
        for x in fas:
            stem = x.split(".")[0]
            t = [y for y in tsv if y.split(".")[0] == stem]
            s = [y for y in stats if y.startswith("umi." + stem + "_")]
            out_.append((stem, [(os.path.join(src, f), y) for y in [x] + t + s]))
    return out_


problems = []
rows = []
for name, kind, members in batches:
    if only and name not in only:
        continue
    sp = splits_of(members)
    bad = [s for s, files in sp if len(files) != 5]
    if not sp or bad or len(sp) not in (1, 4):
        problems.append(f"{name}: {len(sp)} splits; incomplete: {bad}")
    comparison_only = "yes" if name.startswith("PCR1_volume_test") else "no"
    rows.append((name, kind, ",".join(members), len(sp), comparison_only))
    if write and not bad:
        for i, (stem, files) in enumerate(sp):
            for sub in ("input", f"splits/s{i}"):
                dd = os.path.join(out, name, sub)
                os.makedirs(dd, exist_ok=True)
                for folder, fn in files:
                    link = os.path.join(dd, fn)
                    if not os.path.lexists(link):
                        os.symlink(os.path.join(folder, fn), link)
print(f"{'batch':24s} {'kind':20s} splits comparison_only  sources")
for r in rows:
    print(f"{r[0]:24s} {r[1]:20s} {r[3]:6d} {r[4]:15s}  {r[2]}")
print(f"\n{len(rows)} batches. Not run: " + "; ".join(f"{k} ({v})" for k, v in sorted(SKIP.items())))
if problems:
    print("\n!!! PROBLEMS:\n  " + "\n  ".join(problems))
if write:
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "batches_v3.tsv" if not only else "batches_pilot.tsv"), "w") as fh:
        fh.write("batch\tkind\tsources\tsplits\tcomparison_only\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\n")
    print("wrote links and the batch list")
