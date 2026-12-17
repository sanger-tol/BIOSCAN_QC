import pandas as pd, os, glob, re
R="v3_full"; F="bioscan_qc/qc_reports_rerun_Feb2026"
bl=pd.read_csv(f"{R}/batches_v3.tsv",sep="\t",dtype=str)
def feb(b,sources):
    names=[b] if os.path.isdir(f"{F}/{b}") else sources.split(",")
    tot={}
    for n in names:
        fs=[x for x in glob.glob(f"{F}/{n}/qc_portal_*.csv")]
        if not fs: return None
        p=fs[0]; h='pid' in open(p).readline()
        d=pd.read_csv(p,dtype=str,header=0 if h else None,names=None if h else ['pid','category_decision','description'])
        for k,v in d.drop_duplicates('pid').category_decision.value_counts().items(): tot[k]=tot.get(k,0)+v
    return tot
rows=[]
for _,r in bl.iterrows():
    b=r.batch; d=f"{R}/{b}/qc_v3"
    row=dict(batch=b,kind=r.kind,splits=r.splits,cmp=r.comparison_only)
    f=f"{d}/qc_categories_{b}.csv"
    if not os.path.exists(f): row["status"]="no output"; rows.append(row); continue
    c=pd.read_csv(f,dtype=str)
    vc=c.category_decision.value_counts()
    for k in ["PASS","ON_HOLD","FAILED","EXCLUDED"]: row[k]=int(vc.get(k,0))
    row["n"]=len(c); row["pass_pct"]=round(100*row["PASS"]/len(c),1)
    row["bold_yes"]=int((c.bold_upload=="yes").sum())
    bf=f"{d}/BOLDfiltered_metadata_{b}.csv"
    row["bold_file"]=len(pd.read_csv(bf,dtype=str,usecols=[0])) if os.path.exists(bf) else -1
    fa=glob.glob(f"{d}/BOLD_filtered_sequences_{b}.fasta")
    row["bold_fasta"]=sum(1 for l in open(fa[0]) if l.startswith(">")) if fa else -1
    v=open(f"{d}/qc_version.txt").read() if os.path.exists(f"{d}/qc_version.txt") else ""
    m=re.search(r"qc_version: (\S+)",v); row["version"]=m.group(1) if m else ""
    row["warning"]=bool(glob.glob(f"{d}/*_WARNING.txt"))
    row["no_cat"]=int((c.reason.fillna("")=="reason not recorded").sum())
    fb=feb(b,r.sources)
    if fb:
        row["feb_PASS"]=fb.get("PASS",0); row["feb_n"]=sum(fb.values())
    rows.append(row)
s=pd.DataFrame(rows); s.to_csv("/tmp/full_summary.csv",index=False)
pd.set_option("display.width",250); pd.set_option("display.max_rows",200)
print(s.drop(columns=["kind","splits"]).to_string(index=False))
