"""
Step 3. Put BIP's frame corrections into the corrected copy of the batch.

    python apply_bip.py <work folder> <label>

Reads  <label>/bip/flags.csv, <label>/bip/out/{edited_seqs,problem_seqs,uncertain_edits}.fasta,
       <label>/baseline/<the .fas>
Writes <label>/corrected/<same .fas name>   every sequence, with corrected ones replaced
       <label>/bip/bip_corrections.csv      one row per flagged sequence: what happened and why

Rules
- Only BIP's internal edits are used (a missing base -> N, an extra base deleted). BIP's trimming or
  N-padding of the two ends is NOT applied: the original ends are kept.
- A correction is used only if BIP tagged it autoedit, did not tag it STOP or indel (possible NUMT),
  the result has a stop-free reading frame, and there are at most 3 internal edits.
- Length is never a reason to reject: sequences outside 640-670 bp are only flagged.
"""
import csv
import os
import sys
from difflib import SequenceMatcher

from stopcodon import has_stop_free_orf, read_fasta, write_fasta

MAX_EDITS = 3
# Length window for the flag only. Default 640-670 (BIP v1.0.1); the v1.1.0 test sets BIP_LEN_MAX=673.
LEN_MIN = int(os.environ.get("BIP_LEN_MIN", 640))
LEN_MAX = int(os.environ.get("BIP_LEN_MAX", 670))


def bip_output(path):
    out = {}
    if os.path.exists(path):
        for h, s in read_fasta(path):
            parts = h.split()[0].split("|")
            out[parts[0]] = (set(parts[3:]), s.upper())
    return out


def internal_only(orig, bip):
    """Apply BIP's internal edits to the original sequence, keeping the original ends."""
    o, b = orig.upper(), bip.upper()
    ops = SequenceMatcher(None, o, b, autojunk=False).get_opcodes()
    out, edits = [], []
    for k, (tag, i1, i2, j1, j2) in enumerate(ops):
        at_end = k in (0, len(ops) - 1)
        if tag == "equal":
            out.append(o[i1:i2])
        elif at_end and (tag == "delete" or set(b[j1:j2]) <= {"N"}):
            out.append(o[i1:i2])  # BIP trimmed or padded an end: keep the original
        else:
            out.append(b[j1:j2])
            edits.append(f"{tag} at {i1 + 1}: '{o[i1:i2]}'->'{b[j1:j2]}'")
    return "".join(out), edits


def main(work, label):
    root = os.path.join(work, label)
    with open(os.path.join(root, "bip", "flags.csv")) as f:
        flags = list(csv.DictReader(f))
    fas_name = flags[0]["fas_file"]
    edited = bip_output(os.path.join(root, "bip", "out", "edited_seqs.fasta"))
    problems = bip_output(os.path.join(root, "bip", "out", "problem_seqs.fasta"))

    recs = read_fasta(os.path.join(root, "baseline", fas_name))
    new_seq, rows = {}, []
    for r in flags:
        if r["has_stop_free_orf"] == "True" or r.get("sent_to_bip", "True") == "False":
            continue   # stop-free, or (prepare_batch.py --min-reads) too few reads to be sent to BIP
        key = r["key"]
        orig = recs[int(key[1:])][1]
        row = {k: r[k] for k in ("key", "label", "pid", "contig_id", "rep_count", "otu", "f", "s")}
        row.update({"original_length": len(orig), "bip_tags": "", "edits": "", "n_edits": 0,
                    "N_added": 0, "corrected_length": "", "length_flag": "", "status": "",
                    "original_sequence": orig, "corrected_sequence": ""})
        src = edited.get(key) or problems.get(key)
        if src is None:
            row["status"] = "not corrected: missing from BIP output"
        else:
            tags, bseq = src
            row["bip_tags"] = "|".join(sorted(tags))
            fixed, edits = internal_only(orig, bseq)
            row.update({"edits": "; ".join(edits), "n_edits": len(edits),
                        "N_added": sum(e.split("->")[1].count("N") for e in edits)})
            if "no_match" in tags:
                row["status"] = "not corrected: no reference match"
            elif "STOP" in tags or "indel" in tags:
                row["status"] = "not corrected: possible NUMT (BIP STOP/indel)"
            elif "autoedit" not in tags:
                row["status"] = ("not corrected: only a non-homopolymer edit suggested (check)" if "check" in tags
                                 else "not corrected: BIP made no internal edit")
            elif len(edits) > MAX_EDITS:
                row["status"] = f"not corrected: more than {MAX_EDITS} edits (check)"
            elif not has_stop_free_orf(fixed):
                row["status"] = "not corrected: stop codon remains (BIP fixed it only by trimming an end)"
            else:
                row["status"] = "corrected"
                row["corrected_sequence"] = fixed
                row["corrected_length"] = len(fixed)
                new_seq[int(key[1:])] = fixed
        length = row["corrected_length"] or row["original_length"]
        row["length_flag"] = "" if LEN_MIN <= int(length) <= LEN_MAX else f"outside {LEN_MIN}-{LEN_MAX} bp (flag only)"
        rows.append(row)

    write_fasta(os.path.join(root, "corrected", fas_name),
                [(h, new_seq.get(i, s)) for i, (h, s) in enumerate(recs)])
    cols = list(rows[0]) if rows else ["key", "label", "pid", "contig_id", "rep_count", "otu", "f", "s", "original_length",
                                       "bip_tags", "edits", "n_edits", "N_added", "corrected_length", "length_flag",
                                       "status", "original_sequence", "corrected_sequence"]   # full header even if empty
    with open(os.path.join(root, "bip", "bip_corrections.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    counts = {}
    for r in rows:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    print(f"{label}: {len(rows)} flagged sequences")
    for k, v in sorted(counts.items(), key=lambda x: -x[1]):
        print(f"  {v:6d}  {k}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
