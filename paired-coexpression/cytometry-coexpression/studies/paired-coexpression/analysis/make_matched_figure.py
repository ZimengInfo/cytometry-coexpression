"""Draw the fixed-record visit comparison from the archived R1 aggregates.

Run from any directory with Python 3.9+ and Matplotlib. Each bar uses all
eligible comparisons of that split and pairing. No data are pooled.
"""
from csv import DictReader
from io import TextIOWrapper
from pathlib import Path
from zipfile import ZipFile

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[1]
SPLITS = [('R1_train', 'Training', 16), ('R1_validation', 'Validation', 24),
          ('R1_test', 'Test', 20)]
ARMS = [('same_donor', 'Same donor'), ('different_donors', 'Different donors')]
MARKERS = [('CD27', 'CD28'), ('CD57', 'CD27'), ('CD57', 'PD1')]
PHENOTYPES = [(p, a, b) for p in ['CD8', 'CD4'] for a, b in MARKERS]
CUTOFF = 2


def load():
    counts = {}
    with ZipFile(ROOT / 'resources' / 'Cytometry_Stage2C_aggregates.zip') as z:
        for group, _, donors in SPLITS:
            with z.open(group + '_matched.csv') as stream:
                for row in DictReader(TextIOWrapper(stream, encoding='utf-8-sig')):
                    if int(row['delta_pp']) != CUTOFF:
                        continue
                    arm = row['arm']
                    ep = (row['parent'], row['marker_A'], row['marker_B'])
                    key = group, ep, arm
                    n, m, g = (int(row[c]) for c in ('eligible', 'measured', 'guaranteed'))
                    size = {'same_donor': donors, 'different_donors': donors * (donors - 1)}
                    if (row['group'] != group or int(row['donors']) != donors or
                            key in counts or ep not in PHENOTYPES or n != size[arm]
                            or not 0 <= g <= m <= n):
                        raise ValueError(f'Unexpected comparison {key}')
                    counts[key] = n, m, g
    if len(counts) != 36:
        raise ValueError('Incomplete comparison grid')
    return counts


def draw(counts):
    ink, grey, teal = '#172f42', '#516474', '#00766f'
    partial, pale, light = '#8fb7d6', '#edf1f5', '#d3dfe7'
    mpl.rcParams.update({'font.family': 'DejaVu Sans', 'text.color': ink,
                         'pdf.fonttype': 42, 'pdf.compression': 8})
    width, height = 162 * 72 / 25.4, 359
    fig = plt.figure(figsize=(width / 72, height / 72), facecolor='white')
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, width), ylim=(height, 0))
    ax.axis('off')

    def text(x, y, value, size=8.0, color=ink, bold=False, align='left'):
        ax.text(x, y, value, fontsize=size, color=color, ha=align, va='center',
                weight='bold' if bold else 'normal')

    def rule(y, x=2, right=width-2, c=light, lw=.58):
        ax.plot([x, right], [y, y], lw=lw, color=c, solid_capstyle='butt')

    def box(x, y, w, h, color):
        if w:
            ax.add_patch(Rectangle((x, y-h/2), w, h, fc=color, lw=0))

    starts = (115, 290)
    bw = 100
    centers = (115, 136.5, 158)
    text(2, 9, f'Gap > {CUTOFF} pp', 9.5, ink, True)
    text(2, 29, 'Phenotype', 8.0, grey, True)
    text(65, 29, 'R1 split', 8.0, grey, True)
    for x, (_, name) in zip(starts, ARMS):
        text(x, 9, name, 10.1, ink, True)
        rule(18, x, x+165, grey, .6)
        for pos, label, align in [(0, '0%', 'left'), (.5, '50%', 'center'), (1, '100%', 'right')]:
            text(x+bw*pos, 29, label, 7.45, grey, False, align)
        for offset, field, color in zip(centers, 'NMG', (grey, ink, teal)):
            text(x+offset, 29, field, 8.0, color, True, 'center')
    rule(38)
    for idx, ep in enumerate(PHENOTYPES):
        y = 61 + idx*47
        p, a, b = ep
        text(2, y-6.4, p+'⁺', 8.7, ink, True)
        text(2, y+6.4, a+'⁺ '+b.replace('PD1', 'PD-1')+'⁺', 7.8)
        for j, (split, name, _) in enumerate(SPLITS):
            yy = y + 13 * (j-1)
            text(65, yy, name, 7.85, grey)
            for x, (arm, _) in zip(starts, ARMS):
                n, m, g = counts[split, ep, arm]
                box(x, yy, bw, 8.45, pale)
                box(x, yy, bw*m/n, 8.45, partial)
                box(x, yy, bw*g/n, 8.45, teal)
                box(x+bw/2-.24, yy, .48, 8.45, 'white')
                for off, field, color in zip(centers, (n, m, g), (grey, ink, teal)):
                    text(x+off, yy, field, 7.95, color, off == centers[-1] and field != 0, 'center')
        middle = idx == 2
        rule(y+23.5, c=grey if middle else light, lw=.8 if middle else .58)

    for x, color, key in [(2, teal, 'Established on both'), (128, partial, 'Measured on both, unresolved'),
                          (307, pale, 'No common measured gap')]:
        box(x, 333, 11, 8, color)
        text(x+15, 333, key, 7.85)
    text(2, 350, 'G   Established gaps', 7.85, teal, True)
    text(128, 350, 'M   Common measured gaps', 7.85, ink, True)
    text(307, 350, 'N   Eligible comparisons', 7.85, grey, True)
    dest = ROOT / 'figures' / 'fig3_matched.pdf'
    dest.parent.mkdir(exist_ok=True)
    fig.savefig(dest, metadata={'CreationDate': None, 'ModDate': None,
                'Title': 'Same-donor and different-donor comparisons of R1 repeat visits'})
    plt.close(fig)


if __name__ == '__main__':
    draw(load())
