"""
Trace where the February 2026 QC loses given wells.

    python trace_feb_lost.py <February Rmd> <wells.csv> <batch> <out.Rmd> <trace.csv>

Copies the February QC report (unchanged) and adds one chunk after the setup chunk. That chunk sets a knitr hook
that runs after every later chunk: for every data frame in the report's environment with a `pid` or `Label` column,
it writes how many of the given wells it holds. The first chunk after which a table loses the wells shows the step.
Nothing else in the report changes; outputs go to the output_path given when it is rendered (never the February
folder).
"""
import csv
import sys

src, wells_csv, batch, out_rmd, trace_csv = sys.argv[1:6]
pids = [r["pid"] for r in csv.DictReader(open(wells_csv)) if r["batch"] == batch]
if not pids:
    sys.exit(f"no wells for {batch} in {wells_csv}")
pid_file = out_rmd + ".pids.txt"
open(pid_file, "w").write("\n".join(pids) + "\n")

hook = f'''
```{{r trace_lost_wells_setup}}
trace_pids <- readLines("{pid_file}")
trace_out <- "{trace_csv}"
cat("chunk,object,column,n_target_wells,n_rows\\n", file = trace_out)
knitr::knit_hooks$set(trace_wells = function(before, options, envir) {{
  if (before) return(invisible(NULL))
  for (nm in ls(envir = envir)) {{
    obj <- get(nm, envir = envir)
    if (!is.data.frame(obj)) next
    col <- intersect(c("pid", "Label"), names(obj))
    if (length(col) == 0) next
    n <- length(intersect(unique(as.character(obj[[col[1]]])), trace_pids))
    cat(paste(options$label, nm, col[1], n, nrow(obj), sep = ","), "\\n", file = trace_out, append = TRUE, sep = "")
  }}
  invisible(NULL)
}})
knitr::opts_chunk$set(trace_wells = TRUE)
```
'''

text = open(src).read()
start = text.find("```{r setup")
if start < 0:
    sys.exit("setup chunk not found")
end = text.find("\n```", start + 3)
end = text.find("\n", end + 1)
open(out_rmd, "w").write(text[:end + 1] + hook + text[end + 1:])
print(f"{batch}: {len(pids)} wells; traced report {out_rmd}; trace written to {trace_csv}")
