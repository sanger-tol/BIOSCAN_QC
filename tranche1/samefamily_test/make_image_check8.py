"""
Image check 8 (11 Dec 2026): top up README Figure 5B above 10% to about 50 photos per band, scored blind.

    python BIOSCAN_QC_dev/tranche1/samefamily_test/make_image_check8.py     (run from data_checks; reads only)

Pool: every well of the full rerun (v3_full/<batch>/qc_v3) whose strongest far secondary is a real sequence (5+ reads)
more than 2% from the main sequence, of another family, both family names known (mBRAVE or inferred), not a possible
NUMT; share = its reads / the main's reads. Kept: whole organisms (manifest 20260814), a photo in
BIOSCAN_image_v1_consolidation/BIOSCAN_v1_images, BIOSCAN partner plates only (no BGE/TOL-/BSN/EDTA, other projects,
historical FACE, RRHP_026/027), not photographed in an earlier check, main and secondary both with a stop-free reading
frame. Random order (seed 11), first 15 at 10-25%, 40 at 25-50%, 20 at 50% or more. Tiles in random order (seed 3),
showing only the tile number, specimen and the two family names. Writes image_check8.csv (with shares),
image_check8_scoring.csv (blind), image_check8_p<n>.jpg and image_check8_full_images/.
"""
import glob
import math
import os
import sys

import pandas as pd
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, "BIOSCAN_QC_dev/tranche1/bip_scripts")
from stopcodon import has_stop_free_orf  # noqa: E402

T = "BIOSCAN_QC_dev/tranche1/samefamily_test"
IMG = "../BIOSCAN_image_v1_consolidation/BIOSCAN_v1_images"
OTHER = {"TOL", "BGEP", "BGEG", "BGKU", "BGPT", "BGE", "BSN", "EDTA", "POMS", "KNEP", "JARO", "SNST", "OXHP", "AYDI",
         "CEHN", "MEIE", "CONTROL"}
NEED = {"10-25%": 15, "25-50%": 40, "50%+": 20}
if os.path.exists(f"{T}/image_check8.csv"):
    sys.exit("image_check8.csv exists (scored 11 Dec 2026): not overwriting")

o = pd.concat([pd.read_csv(f, dtype=str, low_memory=False).assign(batch=f.split("/")[1])
               for f in glob.glob("v3_full/*/qc_v3/other_sequences_*.csv")])
o["reads"] = pd.to_numeric(o.reads)
o["main_reads"] = pd.to_numeric(o.main_reads)
far = o[(o["class"] == "real") & (o.within_2pct != "TRUE") & (o.other_family == "TRUE")]
far = far[~far.note.fillna("").str.contains("NUMT", case=False) & ~far.pass_reason.fillna("").str.contains("NUMT", case=False)]
far = far[(far.main_f_used.fillna("None") != "None") & (far.sec_f_used.fillna("None") != "None")]
far = far.assign(share=far.reads / far.main_reads)
w = far.sort_values("share").groupby(["batch", "pid"]).tail(1).copy()
w["band"] = pd.cut(w.share, [0, .05, .10, .25, .50, 1e9], labels=["<5%", "5-10%", "10-25%", "25-50%", "50%+"], right=False)
man = pd.read_csv("all_samples_manifests_corrected_20260814.csv", dtype=str, low_memory=False,
                  usecols=["sts_specimen.id", "sts_organism_part", "paper1_exclusion_categories"]).drop_duplicates("sts_specimen.id")
part = dict(zip(man["sts_specimen.id"], man.sts_organism_part))
p1 = dict(zip(man["sts_specimen.id"], man.paper1_exclusion_categories))
imgs = {x[:-4] for x in os.listdir(IMG)}
done = set()
for f in glob.glob(f"{T}/image_check[2-7].csv") + [f"{T}/samefamily_check.csv"]:
    c = pd.read_csv(f, dtype=str)
    if "pid" in c:
        done |= set(c.pid)
pre = w.pid.str.extract(r"^([A-Za-z]+)")[0]
ok = w[w.pid.map(part).fillna("").str.contains("WHOLE") & w.pid.isin(imgs) & ~w.pid.isin(done) & ~pre.isin(OTHER)
       & (w.pid.map(p1) != "EXCLUDED") & ~w.pid.str.match(r"RRHP_02[67]") & w.band.isin(list(NEED))]
ok = ok.sample(frac=1, random_state=11).drop_duplicates("pid")
seqs, meta, got = {}, {}, []
for band, n in NEED.items():
    k = 0
    for r in ok[ok.band == band].itertuples():
        if r.batch not in seqs:
            seqs[r.batch] = pd.read_csv(f"v3_full/{r.batch}/qc_v3/all_arthropod_sequences_{r.batch}.csv", dtype=str,
                                        usecols=["pid", "Contig_ID", "sequence", "assignment"])
        s = seqs[r.batch][seqs[r.batch].pid == r.pid]
        sec, main = s[s.Contig_ID == r.Contig_ID].sequence, s[s.assignment == "primary"].sequence
        if len(sec) and len(main) and has_stop_free_orf(sec.iloc[0]) and has_stop_free_orf(main.iloc[0]):
            got.append(r)
            k += 1
        if k == n:
            break
rows = []
for r in got:
    if r.batch not in meta:
        meta[r.batch] = pd.read_csv(f"v3_full/{r.batch}/qc_v3/filtered_metadata_{r.batch}.csv", dtype=str,
                                    low_memory=False).drop_duplicates("pid").set_index("pid")
    m = meta[r.batch].loc[r.pid]
    rows.append(dict(pid=r.pid, batch=r.batch, group=f"8_{r.band}", main_order=m.o_primary, main_family=m.f_primary,
                     main_species=m.s_primary, main_reads=m.rep_count_primary, sec_order=r.o_primary,
                     sec_family=r.f_primary, sec_species=r.s_primary, sec_reads=int(r.reads),
                     sec_share_pct=round(100 * r.share, 1), sec_distance_pct=round(float(r.distance_pct), 1),
                     label=f"QC {m.category}", organism_part="WHOLE_ORGANISM", parapred_pair=r.parapred_pair))
x = pd.DataFrame(rows).sample(frac=1, random_state=3).reset_index(drop=True)
x.insert(0, "tile", range(1, len(x) + 1))
for c in ["one_insect_Y_N", "notes", "main_family_matches_image_Y_N_U", "family_seen_in_image", "family_notes"]:
    x[c] = ""
x.to_csv(f"{T}/image_check8.csv", index=False)
x[["tile", "pid", "main_family", "sec_family", "one_insect_Y_N", "notes", "main_family_matches_image_Y_N_U",
   "family_seen_in_image", "family_notes"]].to_csv(f"{T}/image_check8_scoring.csv", index=False)
os.makedirs(f"{T}/image_check8_full_images", exist_ok=True)
S, H, cols, rws = 520, 70, 5, 3
fb = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 22)
fr = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 18)
for p in range(math.ceil(len(x) / 15)):
    sheet = Image.new("RGB", (cols * (S + 10) + 10, rws * (S + H + 10) + 10), "white")
    d = ImageDraw.Draw(sheet)
    for i, r in enumerate(x.iloc[p * 15:(p + 1) * 15].itertuples()):
        im = Image.open(f"{IMG}/{r.pid}.jpg").convert("RGB")
        im.save(f"{T}/image_check8_full_images/{r.tile:02d}_{r.pid}.jpg")
        w0, h0 = im.size
        im = im.crop((int(w0 * .08), int(h0 * .08), int(w0 * .92), int(h0 * .92))).resize((S, S))
        X, Y = 10 + (i % cols) * (S + 10), 10 + (i // cols) * (S + H + 10)
        sheet.paste(im, (X, Y + H))
        d.text((X + 4, Y + 2), f"{r.tile}. {r.pid}", fill="black", font=fb)
        d.text((X + 4, Y + 32), f"MAIN {r.main_family}  |  2nd {r.sec_family}", fill="#333", font=fr)
    sheet.save(f"{T}/image_check8_p{p + 1}.jpg", quality=88)
print(x.group.value_counts().to_dict())
