"""
Shared helpers for the BIP frame-correction test.

has_stop_free_orf: same rule as StopCodonRemove_v1.Rmd. Translate in all 6 frames with NCBI genetic
code 5 (invertebrate mitochondrial; stops TAA, TAG) and call a sequence OK if at least one frame has
no stop codon. N is never part of a stop codon (StopCodonRemove_v1_bip.Rmd translates N codons as X).
"""
import os
import re

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_STOP = re.compile(r"(?=TA[AG])")


def has_stop_free_orf(seq):
    s = str(seq).upper().replace("-", "")
    for strand in (s, s.translate(_COMP)[::-1]):
        positions = [m.start() for m in _STOP.finditer(strand)]
        n = len(strand)
        for frame in range(3):
            usable = n - ((n - frame) % 3)
            if not any(p % 3 == frame and p + 3 <= usable for p in positions):
                return True
    return False


def read_fasta(path):
    """Ordered list of (header_without_>, sequence)."""
    recs, head, buf = [], None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if head is not None:
                    recs.append((head, "".join(buf)))
                head, buf = line[1:], []
            elif line:
                buf.append(line.strip())
    if head is not None:
        recs.append((head, "".join(buf)))
    return recs


def write_fasta(path, recs):
    with open(path, "w") as f:
        for h, s in recs:
            f.write(f">{h}\n{s}\n")


def mbrave_fields(header):
    """>PID|run:...|contig-id:1|rep_count:250|... -> dict with pid, contig_id, rep_count, otu, ..."""
    parts = header.split("|")
    d = {"pid": parts[0]}
    for p in parts[1:]:
        if ":" in p:
            k, v = p.split(":", 1)
            d[k] = v
    return {"pid": d["pid"], "contig_id": d.get("contig-id", ""), "rep_count": d.get("rep_count", ""),
            "otu": d.get("otu", ""), "p": d.get("p", ""), "f": d.get("f", ""), "s": d.get("s", "")}


def raw_mbrave_files(src):
    """The raw mBRAVE files in a batch folder (never the StopCodonRemove outputs)."""
    names = sorted(n for n in os.listdir(src) if not n.startswith("._"))
    fas = [n for n in names if n.endswith(".consensusseq.fas") and not n.startswith("failed_")]
    tsv = [n for n in names if n.endswith(".consensusseq_network.tsv")]
    stats = [n for n in names if n.startswith("umi.") and n.endswith("_stats.txt")]
    return fas, tsv, stats
