"""
generate_plates.py

Generates an HTML viewer for BIOSCAN specimen images.

The input file can list plate IDs, single wells, or a mix:

    NTGC_007                 -> whole 96-well plate
    NTBF_075_F3              -> one well (specimen ID)
    NTBF_075 F3              -> one well (plate and well separated by a space, tab or comma)
    NTBF_075_F3, wasp 250    -> one well with a note shown under the image

Lines starting with # are comments.

Wells are shown as a gallery of larger images, grouped by plate. With --highlight
they are shown instead on their full plates, with the listed wells outlined.

Control wells (positive, lysis negative, random negative) are marked if you pass the
mBRAVE stats files or UMI mapping TSV with --controls.

Usage:
    python generate_plates.py
    python generate_plates.py --input my_plates.txt --output my_viewer.html
    python generate_plates.py --input wells.txt --output wells.html
    python generate_plates.py --input wells.txt --highlight
    python generate_plates.py --input wells.txt --highlight --controls umi.*_stats.txt
    python generate_plates.py --limit 5
"""

import argparse
import html as html_lib
import os
import re

# Well layout constants
ROWS = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
COLS = range(1, 13)

IMAGE_BASE_URL = "https://tol-bioscan-images.cog.sanger.ac.uk/processed_images"

WELL_RE = re.compile(r'^[A-H](1[0-2]|[1-9])$')
SPECIMEN_RE = re.compile(r'^(.+)_([A-H](?:1[0-2]|[1-9]))$')


def read_entries(filepath):
    """Read plate IDs and wells from a text file.

    Returns (plates, wells): plates is a list of plate IDs; wells is a list of
    (plate_id, well_id, note) in file order. Skips blank lines and # comments.
    """
    plates, wells = [], []
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = [p.strip() for p in re.split(r'[,\t ]+', line, maxsplit=2)]
            first = parts[0]
            # "PLATE WELL [note]"
            if len(parts) > 1 and WELL_RE.match(parts[1]) and not SPECIMEN_RE.match(first):
                note = parts[2] if len(parts) > 2 else ''
                wells.append((first, parts[1], note))
                continue
            m = SPECIMEN_RE.match(first)
            if m:
                note = ' '.join(parts[1:])
                wells.append((m.group(1), m.group(2), note))
            else:
                plates.append(first)
    return plates, wells


CONTROL_TYPES = {
    'pos': ('POS', 'ctrl-pos', 'positive control'),
    'lys': ('LYS', 'ctrl-lys', 'lysis negative control'),
    'neg': ('NEG', 'ctrl-neg', 'negative control (random well)'),
}


def read_controls(paths):
    """Find control wells from mBRAVE *_stats.txt files or the mBRAVE UMI mapping TSV.

    Both are tab-separated with 'Label' and 'Sample Plate ID' columns; control labels look like
    CONTROL_POS_SQPP-..._G12, CONTROL_NEG_LYSATE_<plate>_H12 or CONTROL_NEG_SQPP-..._E3.
    Returns {(plate_id, well_id): 'pos' | 'lys' | 'neg'}.
    """
    import csv
    controls = {}
    for path in paths:
        with open(path) as f:
            for r in csv.DictReader(f, delimiter='\t'):
                label = r.get('Label', '')
                plate = r.get('Sample Plate ID', '')
                if not label.startswith('CONTROL') or not plate:
                    continue
                well = label.rsplit('_', 1)[-1]
                if label.startswith('CONTROL_POS'):
                    kind = 'pos'
                elif 'LYSATE' in label:
                    kind = 'lys'
                else:
                    kind = 'neg'
                controls[(plate, well)] = kind
    return controls


def well_sort_key(well_id):
    return (well_id[0], int(well_id[1:]))


CSS = """\
body {
    font-family: Arial, sans-serif;
    padding: 20px;
    background-color: #f5f5f5;
}
.plate-container {
    margin-bottom: 40px;
    background: white;
    padding: 20px;
    border-radius: 8px;
    box-shadow: 0 2px 4px rgba(0,0,0,0.1);
}
.plate-title {
    font-size: 24px;
    font-weight: bold;
    margin-bottom: 15px;
    color: #333;
}
.plate {
    display: inline-block;
    border: 2px solid #333;
    background: #fff;
}
.plate-row {
    display: flex;
}
.well {
    width: 60px;
    height: 60px;
    border: 1px solid #ccc;
    position: relative;
    overflow: hidden;
}
.well img {
    width: 100%;
    height: 100%;
    object-fit: cover;
}
.well.highlight {
    outline: 4px solid #ff9800;
    outline-offset: -4px;
}
.well-label {
    position: absolute;
    top: 2px;
    left: 2px;
    background: rgba(255, 255, 255, 0.8);
    font-size: 8px;
    padding: 1px 3px;
    border-radius: 2px;
    font-weight: bold;
}
.loading {
    background: #e0e0e0;
    display: flex;
    align-items: center;
    justify-content: center;
    font-size: 10px;
    color: #666;
}
.error {
    background: #ffebee;
    display: flex;
    align-items: center;
    justify-content: center;
    font-size: 10px;
    color: #c62828;
}
.row-header, .col-header {
    width: 60px;
    height: 20px;
    display: flex;
    align-items: center;
    justify-content: center;
    font-weight: bold;
    font-size: 12px;
}
.col-header {
    height: 60px;
    width: 20px;
    writing-mode: vertical-rl;
}
.headers-row {
    display: flex;
}
.plate-wrapper {
    display: flex;
}
.gallery {
    display: flex;
    flex-wrap: wrap;
    gap: 10px;
}
.tile {
    width: 180px;
    background: #fff;
    border: 1px solid #ccc;
    border-radius: 4px;
    overflow: hidden;
}
.tile-img {
    width: 180px;
    height: 180px;
    position: relative;
}
.tile-img img {
    width: 100%;
    height: 100%;
    object-fit: cover;
    display: block;
}
.tile-caption {
    padding: 4px 6px;
    font-size: 12px;
    line-height: 1.3;
}
.tile-caption .sid {
    font-weight: bold;
}
.tile-caption .note {
    color: #555;
}
.ctrl-badge {
    position: absolute;
    bottom: 2px;
    left: 2px;
    font-size: 8px;
    font-weight: bold;
    padding: 1px 3px;
    border-radius: 2px;
    color: #fff;
}
.ctrl-pos { background: #2e7d32; }
.ctrl-lys { background: #c62828; }
.ctrl-neg { background: #1565c0; }
.ctrl-caption { font-weight: bold; }
.legend { margin: 0 0 20px 0; font-size: 13px; }
.legend span.ctrl-badge { position: static; margin: 0 4px 0 12px; }
.missing-text {
    font-size: 12px;
    color: #c62828;
}
"""


def img_tag(specimen_id, missing_text=''):
    image_url = f"{IMAGE_BASE_URL}/{specimen_id}.jpg"
    onerror = ("this.parentElement.classList.add('error'); "
               "this.parentElement.classList.remove('loading'); this.style.display='none';")
    if missing_text:
        onerror += (" this.parentElement.insertAdjacentHTML('beforeend', "
                    f"'<span class=\\'missing-text\\'>{missing_text}</span>');")
    return (f'<img src="{image_url}" alt="{specimen_id}" loading="lazy" '
            f'onload="this.parentElement.classList.remove(\'loading\')" '
            f'onerror="{onerror}">')


def plate_html(plate_id, highlight=None, controls=None):
    """One full 96-well plate. highlight: dict well_id -> note for wells to outline."""
    title = plate_id
    if highlight:
        title += f' <span style="font-size:14px;color:#e65100">({len(highlight)} listed well(s) outlined)</span>'
    out = f"""
<div class="plate-container">
    <div class="plate-title">{title}</div>
    <div class="plate-wrapper">
        <div class="col-header-container">
            <div style="height: 20px;"></div>
"""
    for row in ROWS:
        out += f'            <div class="col-header">{row}</div>\n'
    out += """\
        </div>
        <div>
            <div class="headers-row">
                <div style="width: 20px;"></div>
"""
    for col in COLS:
        out += f'                <div class="row-header">{col}</div>\n'
    out += """\
            </div>
            <div class="plate">
"""
    for row in ROWS:
        out += '                <div class="plate-row">\n'
        out += '                    <div class="row-header"></div>\n'
        for col in COLS:
            well_id = f"{row}{col}"
            specimen_id = f"{plate_id}_{well_id}"
            cls = "well loading"
            title_attr = specimen_id
            if highlight is not None:
                if well_id in highlight:
                    cls += " highlight"
                    if highlight[well_id]:
                        title_attr += f" - {html_lib.escape(highlight[well_id])}"
            badge = ''
            kind = (controls or {}).get((plate_id, well_id))
            if kind:
                short, css, longname = CONTROL_TYPES[kind]
                badge = f'<div class="ctrl-badge {css}">{short}</div>'
                title_attr += f" - {longname}"
            out += f"""\
                    <div class="{cls}" id="{specimen_id}" title="{title_attr}">
                        <div class="well-label">{well_id}</div>
                        {badge}
                        <a href="{IMAGE_BASE_URL}/{specimen_id}.jpg" target="_blank">{img_tag(specimen_id)}</a>
                    </div>
"""
        out += '                </div>\n'
    out += """\
            </div>
        </div>
    </div>
</div>
"""
    return out


def gallery_html(wells, controls=None):
    """Wells as a gallery of larger images, grouped by plate in the order first listed."""
    by_plate = {}
    for plate_id, well_id, note in wells:
        by_plate.setdefault(plate_id, []).append((well_id, note))
    out = ''
    for plate_id, items in by_plate.items():
        out += f"""
<div class="plate-container">
    <div class="plate-title">{plate_id} <span style="font-size:14px;color:#666">({len(items)} well(s))</span></div>
    <div class="gallery">
"""
        for well_id, note in sorted(items, key=lambda x: well_sort_key(x[0])):
            specimen_id = f"{plate_id}_{well_id}"
            kind = (controls or {}).get((plate_id, well_id))
            ctrl = ''
            if kind:
                short, css, longname = CONTROL_TYPES[kind]
                ctrl = f'<div class="ctrl-caption"><span class="ctrl-badge {css}" style="position:static">{short}</span> {longname}</div>'
            out += f"""\
        <div class="tile">
            <div class="tile-img loading">
                <a href="{IMAGE_BASE_URL}/{specimen_id}.jpg" target="_blank">{img_tag(specimen_id, 'no image')}</a>
            </div>
            <div class="tile-caption">
                <div class="sid">{specimen_id}</div>
                {ctrl}
                {f'<div class="note">{html_lib.escape(note)}</div>' if note else ''}
            </div>
        </div>
"""
        out += """\
    </div>
</div>
"""
    return out


def generate_html(plates, wells=None, highlight=False, controls=None, title='BIOSCAN Plate Viewer'):
    wells = wells or []
    out = f"""\
<!DOCTYPE html>
<html>
<head>
<meta charset="UTF-8">
<title>{title}</title>
<style>
{CSS}</style>
</head>
<body>
"""
    if controls:
        out += ('<div class="legend">Controls:'
                + ''.join(f'<span class="ctrl-badge {css}">{short}</span>{longname}'
                          for short, css, longname in CONTROL_TYPES.values())
                + '</div>\n')
    for plate_id in plates:
        out += plate_html(plate_id, controls=controls)
    if wells and highlight:
        marked = {}
        for plate_id, well_id, note in wells:
            marked.setdefault(plate_id, {})[well_id] = note
        for plate_id, wl in marked.items():
            if plate_id not in plates:
                out += plate_html(plate_id, highlight=wl, controls=controls)
    elif wells:
        out += gallery_html(wells, controls)
    out += "</body>\n</html>\n"
    return out


def main():
    parser = argparse.ArgumentParser(
        description="Generate a BIOSCAN plate / well image viewer (HTML)."
    )
    parser.add_argument(
        '--input', default='image_plates.txt',
        help="Text file of plate IDs and/or wells (default: image_plates.txt)"
    )
    parser.add_argument(
        '--output', default='bioscan_plates.html',
        help="Output HTML file (default: bioscan_plates.html)"
    )
    parser.add_argument(
        '--limit', '-n', type=int, default=None,
        help="Only process the first N plate IDs from the input file "
             "(default: process all plates in the file)"
    )
    parser.add_argument(
        '--highlight', action='store_true',
        help="Show listed wells on their full plates, outlined, instead of as a gallery"
    )
    parser.add_argument(
        '--controls', nargs='+', default=None, metavar='FILE',
        help="mBRAVE *_stats.txt files and/or the mBRAVE UMI mapping TSV, used to mark "
             "control wells (POS / LYS / NEG). E.g. --controls mbrave/batch64/umi.*_stats.txt"
    )
    args = parser.parse_args()

    if not os.path.exists(args.input):
        print(f"Error: input file '{args.input}' not found.")
        raise SystemExit(1)

    plates, wells = read_entries(args.input)

    if not plates and not wells:
        print(f"Error: no plate IDs or wells found in '{args.input}'.")
        raise SystemExit(1)

    if args.limit is not None:
        if args.limit <= 0:
            print("Error: --limit must be a positive integer.")
            raise SystemExit(1)
        plates = plates[:args.limit]

    if plates:
        print(f"Loaded {len(plates)} plate(s): {', '.join(plates)}")
    if wells:
        n_pl = len({p for p, _, _ in wells})
        mode = 'outlined on full plates' if args.highlight else 'as a gallery'
        print(f"Loaded {len(wells)} well(s) from {n_pl} plate(s), shown {mode}")

    controls = None
    if args.controls:
        controls = read_controls(args.controls)
        print(f"Marked {len(controls)} control well(s) from {len(args.controls)} file(s)")

    html = generate_html(plates, wells, args.highlight, controls)
    with open(args.output, 'w') as f:
        f.write(html)

    print(f"HTML viewer written to: {args.output}")


if __name__ == '__main__':
    main()
