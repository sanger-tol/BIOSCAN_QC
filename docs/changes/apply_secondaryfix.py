"""
Count the strongest secondary sequence for the categories (QCBioscan_rerun.Rmd, dev branch).

    python3 apply_secondaryfix.py QCBioscan_rerun.Rmd            # edits the file in place
    python3 apply_secondaryfix.py QCBioscan_rerun.Rmd out.Rmd    # writes a patched copy

best_secondary_read_count was taken as the second row after sorting Contig_ID. Contig_ID is text, so
"10" sorts before "2", and sequences removed earlier in the QC can leave a weaker secondary in second place.
It is now the read count of the secondary with the most reads. The edit must match exactly or nothing is written.
See docs/changes/strongest_secondary_fix.md.
"""
import re
import sys

src = sys.argv[1]
dst = sys.argv[2] if len(sys.argv) > 2 else src
t = open(src).read()
if "Not the second row by Contig_ID" in t:
    sys.exit("Already patched: nothing to do.")

old = """# How many reads of the second most supported sequence
qc_tsv_arthropod_sec_read <- qc_tsv_arthropod_primary %>% group_by(pid) %>%
  arrange(Contig_ID) %>%
  slice_head(n = 2) %>% filter(assignment == "secondary") %>%
  dplyr::select(pid, rep_count_primary)"""
new = """# How many reads of the second most supported sequence: the secondary with the most reads.
# (Not the second row by Contig_ID: Contig_ID is text, so "10" sorts before "2", and sequences removed
# earlier in the QC can leave a weaker secondary in second place.)
qc_tsv_arthropod_sec_read <- qc_tsv_arthropod_primary %>% group_by(pid) %>%
  filter(assignment == "secondary") %>%
  slice_max(as.numeric(rep_count_primary), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(pid, rep_count_primary)"""
pat = re.compile("[ \t]*\n".join(re.escape(x) for x in old.split("\n")))
n = len(pat.findall(t))
if n != 1:
    sys.exit(f"Expected 1 match, found {n}; file left unchanged.")
t = pat.sub(lambda m: new, t)
open(dst, "w").write(t)
print(f"Patched: {dst}")
