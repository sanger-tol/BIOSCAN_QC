"""
flag_for_images.py - decide which BIOSCAN wells need their images checked.

Writes the rules used by hand in the batch 61-64 checks as code, so they can run
inside a QC pipeline. Each flagged well gets a rule ID and a short reason.

Inputs (one batch):
  --mbrave  folder with umi.*_{sample,control_pos,control_neg}_stats.txt and *.consensusseq.fas
  --qc      folder with qc_portal_<batch>.csv and retained_sample_percentage_<batch>.csv

Outputs (in --out, default: current folder):
  <batch>_image_flags.csv   one row per well: specimen_id, plate, well, rules, reads, qc, reason
  <batch>_image_flags.txt   input for bioscan_image_plates/generate_plates.py
                            ("PLATE" for whole plates, "PLATE_WELL, reason" for wells)

Usage (from bioscan_qc/):
  python3 code/flag_for_images.py batch63 \
      --mbrave mbrave_batch_data/batch63 --qc qc_reports_rerun_Feb2026/batch63 --out ../bioscan_image_plates

Rules (thresholds are the constants below):
  R1 LINE_DROPOUT   A column or row of one plate where >=75% of specimen wells have <5 reads,
                    while the same forward/reverse tags give a median >=100 reads in other wells
                    of the same UMI plate. Sequencing is fine, so the wells were empty or nothing
                    was transferred. (Batch 62 EWTA_048 c11, batch 63 HLNR_205 c7-8, batch 64 HIRW_177 c12.)
  R2 PLATE_LOW      A plate with >=15 specimen wells under 5 reads (quadrant / transfer failure,
                    batch 61 NTGC_021). Flags its low wells not already caught by R1.
  R3 HIGH_NEGATIVE  A lysis (H12 / LYSATE) or random negative with >=50 reads. If one arthropod
                    BIN makes up >=90% of >=100 reads it is marked "possible specimen in blank"
                    (batch 62 FRBX_058); otherwise "contamination / carry-over".
  R4 POSITIVE_ODD   A positive (G12) with <30 reads, or whose largest contig is an arthropod
                    instead of the synthetic control. Flags G12 and the plate's H12.
  R5 SHARED_CONTAM  An arthropod BOLD BIN that looks like a contaminant: it is the top hit of
                    >=3 negatives (batch 64 wasp), or a minor contig (>=5 reads) in >=10 specimen
                    wells of a poor plate (R6; batch 63 SHAP_091). Minor contigs alone are not
                    enough: common trap species show up as minor contigs on healthy plates.
                    The BIN must also be a minor contig in at least as many wells as it is the
                    main sequence (otherwise it is a common real species).
                    Flags (a) PASS wells on affected plates whose main sequence is that BIN
                    (empty wells / tiny insects that "pass" as the contaminant, batch 64) and
                    (b) the negatives that contain it.
  R6 PLATE_POOR     A plate with <70% confident samples: the whole plate is listed for a look.
  R7 ANOPHELES      Anopheles gambiae (BOLD:AAA3436) as the main sequence outside CAMP (MOZZ plates not flagged:
                    a MOZZ rack can be a CAMP plate).

Image URL pattern: https://tol-bioscan-images.cog.sanger.ac.uk/processed_images/<PLATE>_<WELL>.jpg
"""
import argparse
import collections
import csv
import glob
import os
import re
import statistics as st

csv.field_size_limit(10 ** 9)

# ---- thresholds -------------------------------------------------------------
LOW_READS = 5             # a well under this is "empty"
LINE_FRACTION = 0.75      # R1: share of a column/row's specimen wells that are low
LINE_MIN_WELLS = 4        # R1: at least this many low wells in the line
TAG_OK_MEDIAN = 100       # R1: same tags elsewhere must reach this median
PLATE_LOW_WELLS = 15      # R2
NEG_HIGH = 50             # R3
NEG_SPECIMEN_READS = 100  # R3: specimen-in-blank test
NEG_SPECIMEN_SHARE = 0.90
POS_LOW = 30              # R4
CONTAM_MINOR_READS = 5    # R5: a minor contig counts if it has at least this many reads
CONTAM_PLATE_WELLS = 10   # R5: ... in at least this many wells of one plate
CONTAM_NEG_TOP = 3        # R5: or top hit of at least this many negatives
PLATE_POOR_PCT = 70       # R6
ANOPHELES = 'BOLD:AAA3436'
ANOPHELES_OK = {'CAMP'}
# -----------------------------------------------------------------------------

WELL_RE = re.compile(r'_([A-P])(\d{1,2})(?=_|$)')   # version 3.0: last _A1 part, text after the well allowed
MAX_WELLS, MAX_PLATES = 300, 10
# version 3.0 (agreed 6 Dec 2026): internal and BGE plates are left out of the image flags (not for BOLD); MOZZ plates
# stay in (real BIOSCAN partner samples, early plate codes)
EXCLUDE_PLATE = re.compile(r'^(BGEP|BGEG|BGKU|BGPT|BGE|TOL-|BSN|EDTA_PLATE)')   # version 3.0: more than this suggests a problem with the run itself


def read_stats(folder, kind):
    rows = []
    for f in sorted(glob.glob(os.path.join(folder, f'umi.*_{kind}.txt'))):
        rows += list(csv.DictReader(open(f), delimiter='\t'))
    return rows


def read_contigs(folder):
    """label -> contigs sorted largest first: (reads, otu, phylum, order, family, genus)"""
    out = collections.defaultdict(list)
    for f in glob.glob(os.path.join(folder, '*.consensusseq.fas')):
        if os.path.basename(f).startswith('renamed'):
            continue
        for line in open(f):
            if line[0] != '>':
                continue
            h = line[1:].strip().split('|')
            d = dict(kv.split(':', 1) for kv in h[1:] if ':' in kv)
            out[h[0]].append((int(float(d.get('rep_count', 0))), d.get('otu', ''), d.get('p', ''),
                              d.get('o', ''), d.get('f', ''), d.get('g', '')))
    for k in out:
        out[k].sort(key=lambda x: -x[0])
    return out


def well_of(label):
    m = list(WELL_RE.finditer(label))
    return (m[-1].group(1), int(m[-1].group(2))) if m else (None, None)


def taxon(c):
    return ' '.join(x for x in (c[3], c[4], c[5]) if x and x != 'None') or c[2]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('batch')
    ap.add_argument('--mbrave', required=True)
    ap.add_argument('--qc', required=True)
    ap.add_argument('--out', default='.')
    a = ap.parse_args()

    S = read_stats(a.mbrave, 'sample_stats')
    POS = read_stats(a.mbrave, 'control_pos_stats')
    NEG = read_stats(a.mbrave, 'control_neg_stats')
    C = read_contigs(a.mbrave)
    qc = {}
    qf = os.path.join(a.qc, f'qc_portal_{a.batch}.csv')
    if os.path.exists(qf):
        qc = {r['pid']: r['category_decision'] for r in csv.DictReader(open(qf))}

    reads = {}
    info = {}   # label -> (plate, row, col, kind)
    for kind, rows in (('specimen', S), ('positive', POS), ('negative', NEG)):
        for r in rows:
            row, col = well_of(r['Label'])
            reads[r['Label']] = float(r['Count'] or 0)
            info[r['Label']] = (r['Sample Plate ID'], row, col, kind)
    allrows = S + POS + NEG

    flags = collections.OrderedDict()   # (plate, well) -> dict

    def flag(label, rule, reason):
        plate, row, col, kind = info[label]
        key = (plate, f'{row}{col}')
        f = flags.setdefault(key, dict(label=label, kind=kind, rules=[], reasons=[]))
        if rule not in f['rules']:
            f['rules'].append(rule)
            f['reasons'].append(reason)

    # tag medians per UMI plate, used by R1
    def tag_median(field, umi, tag, exclude):
        v = [reads[r['Label']] for r in allrows
             if r['UMI Plate ID'] == umi and r[field] == tag and r['Label'] not in exclude]
        return st.median(v) if v else 0

    by_plate = collections.defaultdict(list)
    for r in S:
        by_plate[r['Sample Plate ID']].append(r)

    # R1 line dropouts
    r1 = set()
    for plate, rows in by_plate.items():
        for axis, pos in (('column', 2), ('row', 1)):
            lines = collections.defaultdict(list)
            for r in rows:
                lines[info[r['Label']][pos]].append(r)
            for line, lr in lines.items():
                low = [r for r in lr if reads[r['Label']] < LOW_READS]
                if len(low) < LINE_MIN_WELLS or len(low) / len(lr) < LINE_FRACTION:
                    continue
                ex = {r['Label'] for r in low}
                fwd = st.median(tag_median('Forward UMI Label', r['UMI Plate ID'], r['Forward UMI Label'], ex) for r in low)
                rev = st.median(tag_median('Reverse UMI Label', r['UMI Plate ID'], r['Reverse UMI Label'], ex) for r in low)
                if fwd >= TAG_OK_MEDIAN and rev >= TAG_OK_MEDIAN:
                    for r in low:
                        flag(r['Label'], 'R1', f'{axis} {line} dropout ({len(low)}/{len(lr)} wells <{LOW_READS} reads, tags fine elsewhere)')
                        r1.add(r['Label'])

    # R2 plates with many low wells
    for plate, rows in by_plate.items():
        low = [r for r in rows if reads[r['Label']] < LOW_READS]
        if len(low) >= PLATE_LOW_WELLS:
            for r in low:
                if r['Label'] not in r1:
                    flag(r['Label'], 'R2', f'plate has {len(low)} wells <{LOW_READS} reads')

    # R3 high negatives
    for r in NEG:
        lab = r['Label']
        if reads[lab] < NEG_HIGH:
            continue
        cs = C.get(lab, [])
        tot = sum(c[0] for c in cs)
        top = cs[0] if cs else None
        kind = 'lysis' if 'LYSATE' in lab or info[lab][1:] == ('H', 12) else 'random'
        if top and top[2] == 'Arthropoda' and tot >= NEG_SPECIMEN_READS and top[0] / tot >= NEG_SPECIMEN_SHARE:
            why = f'{kind} negative {int(reads[lab])} reads, {top[0] / tot:.0%} one insect ({taxon(top)} {top[1]}): possible specimen in blank'
        else:
            why = f'{kind} negative {int(reads[lab])} reads, top {taxon(top) if top else "none"} {top[1] if top else ""}: contamination / carry-over'
        flag(lab, 'R3', why)

    # R4 odd positives
    h12 = {info[r['Label']][0]: r['Label'] for r in NEG if info[r['Label']][1:] == ('H', 12)}
    for r in POS:
        lab = r['Label']
        cs = C.get(lab, [])
        why = None
        if reads[lab] < POS_LOW:
            why = f'positive failed ({int(reads[lab])} reads)'
        elif cs and cs[0][2] == 'Arthropoda':
            why = f'positive top hit is an insect ({taxon(cs[0])} {cs[0][1]})'
        if why:
            flag(lab, 'R4', why)
            if info[lab][0] in h12:
                flag(h12[info[lab][0]], 'R4', 'H12 next to odd positive')

    # R5 shared contaminants
    minor = collections.defaultdict(collections.Counter)   # bin -> plate -> wells
    for r in S:
        for c in C.get(r['Label'], [])[1:]:
            if c[1].startswith('BOLD:') and c[0] >= CONTAM_MINOR_READS:
                minor[c[1]][r['Sample Plate ID']] += 1
    neg_top = collections.Counter(C[r['Label']][0][1] for r in NEG
                                  if C.get(r['Label']) and C[r['Label']][0][1].startswith('BOLD:'))
    poor_plates = set()
    pf = os.path.join(a.qc, f'retained_sample_percentage_{a.batch}.csv')
    if os.path.exists(pf):
        poor_plates = {r['Plate'] for r in csv.DictReader(open(pf))
                       if float(r['Percentage of confident samples']) < PLATE_POOR_PCT}
    arthropod = {c[1] for cs in C.values() for c in cs if c[2] == 'Arthropoda'}
    contam = {}   # bin -> set of plates
    # Minor contigs of common trap species are normal (they make ON_HOLD), so a plate
    # only counts when it is also a poor plate (R6).
    for b, pc in minor.items():
        plates = {p for p, n in pc.items() if n >= CONTAM_PLATE_WELLS and p in poor_plates}
        if plates and b in arthropod:
            contam[b] = plates
    for b, n in neg_top.items():
        if b not in arthropod:
            continue   # e.g. human: real contamination, but images will not help
        if n >= CONTAM_NEG_TOP and b != ANOPHELES:
            contam.setdefault(b, set()).update(info[r['Label']][0] for r in NEG
                                               if C.get(r['Label']) and any(c[1] == b for c in C[r['Label']]))
    # A real, common species is more often the main sequence than a minor one; a contaminant
    # is mostly a minor sequence (batch 64 wasp: 369 minor vs 67 main). Keep only the latter.
    main_wells = collections.Counter(C[r['Label']][0][1] for r in S if C.get(r['Label']))
    contam = {b: p for b, p in contam.items() if sum(minor[b].values()) >= main_wells[b]}
    for b, plates in contam.items():
        if b == ANOPHELES:
            continue
        # widen to every plate where the BIN is a minor contig in >=3 wells
        plates = plates | {p for p, n in minor[b].items() if n >= 3}
        for r in S:
            lab = r['Label']
            cs = C.get(lab, [])
            if r['Sample Plate ID'] in plates and cs and cs[0][1] == b and qc.get(lab) == 'PASS':
                flag(lab, 'R5', f'PASS with main sequence = suspected contaminant {b} ({taxon(cs[0])}); check specimen')
        for r in NEG:
            if any(c[1] == b for c in C.get(r['Label'], [])):
                flag(r['Label'], 'R5', f'negative contains suspected contaminant {b}')

    # R7 Anopheles outside CAMP
    for r in S:
        cs = C.get(r['Label'], [])
        # MOZZ plates are rack codes from before partner plate labels and can belong to any partner, including CAMP
        # (e.g. MOZZ00001005A in batch3), and older stats files do not give the partner in Group: not flagged (7 Dec 2026)
        if cs and cs[0][1] == ANOPHELES and r['Group'] not in ANOPHELES_OK and not r['Label'].startswith(('CAMP', 'MOZZ')):
            flag(r['Label'], 'R7', 'Anopheles gambiae colony control outside CAMP')

    # R6 poor plates (whole plate)
    poor = []
    pf = os.path.join(a.qc, f'retained_sample_percentage_{a.batch}.csv')
    if os.path.exists(pf):
        for r in csv.DictReader(open(pf)):
            pct = float(r['Percentage of confident samples'])
            if pct < PLATE_POOR_PCT:
                poor.append((r['Plate'], pct))
    poor.sort(key=lambda x: x[1])

    # ---- leave out internal / BGE plates ----
    n_before = len(flags) + len(poor)
    flags = {k: v for k, v in flags.items() if not EXCLUDE_PLATE.match(k[0])}
    poor = [(p, pct) for p, pct in poor if not EXCLUDE_PLATE.match(p)]
    n_excl = n_before - len(flags) - len(poor)
    if n_excl:
        print(f'{a.batch}: {n_excl} flagged wells/plates on internal or BGE plates (BSN, TOL-, BGE*, EDTA) left out')

    # ---- write ----
    os.makedirs(a.out, exist_ok=True)
    out_csv = os.path.join(a.out, f'{a.batch}_image_flags.csv')
    out_txt = os.path.join(a.out, f'{a.batch}_image_flags.txt')
    with open(out_csv, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['image_id', 'plate', 'well', 'kind', 'mbrave_label', 'rules', 'reads', 'qc', 'reason'])
        for plate, pct in poor:
            w.writerow([plate, plate, '', 'plate', '', 'R6', '', '', f'{pct:.0f}% confident samples'])
        for (plate, well), f in sorted(flags.items()):
            w.writerow([f'{plate}_{well}', plate, well, f['kind'], f['label'], ';'.join(f['rules']),
                        int(reads[f['label']]), qc.get(f['label'], ''), ' | '.join(f['reasons'])])
    warn = len(flags) > MAX_WELLS or len(poor) > MAX_PLATES
    out_warn = os.path.join(a.out, f'{a.batch}_image_flags_WARNING.txt')
    if warn:
        msg = (f'WARNING {a.batch}: {len(flags)} wells and {len(poor)} whole plates flagged (limits {MAX_WELLS} wells, '
               f'{MAX_PLATES} plates). Unusually many: check the run itself before checking images. The viewer list '
               f'({os.path.basename(out_txt)}) holds the first {MAX_WELLS} wells only; the CSV has all of them.')
        print(msg)
        open(out_warn, 'w').write(msg + '\n')
    elif os.path.exists(out_warn):
        os.remove(out_warn)
    with open(out_txt, 'w') as fh:
        for plate, _ in poor:
            fh.write(f'{plate}\n')
        for (plate, well), f in sorted(flags.items())[:MAX_WELLS]:
            note = ' | '.join(f['reasons']).replace(',', ';')
            fh.write(f'{plate}_{well}, {";".join(f["rules"])}: {note}\n')

    cnt = collections.Counter(r for f in flags.values() for r in f['rules'])
    print(f'{a.batch}: {len(flags)} wells flagged, {len(poor)} whole plates (R6)')
    for rule in ('R1', 'R2', 'R3', 'R4', 'R5', 'R7'):
        if cnt[rule]:
            plates = collections.Counter(p for (p, _), f in flags.items() if rule in f['rules'])
            print(f'  {rule}: {cnt[rule]} wells  ' + ', '.join(f'{p} ({n})' for p, n in plates.most_common(8)))
    if poor:
        print('  R6: ' + ', '.join(f'{p} ({pct:.0f}%)' for p, pct in poor))
    print(f'Wrote {out_csv}\n      {out_txt}')


if __name__ == '__main__':
    main()
