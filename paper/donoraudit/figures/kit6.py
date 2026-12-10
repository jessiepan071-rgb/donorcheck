"""Shared setup for figures/v6 (2026-11-16, after the user judged v5 "非常非常难看"): panels drawn at their slot size (lay6), saved as
SVG with a text sidecar for the composer's audit (figtaste.layout.audit).

Why v6 differs from v5: v5 copied each reference's form and palette panel by panel, so every figure was a patchwork of unrelated
colours, and the forms (made for thousands of rows) were filled with a handful of values. v6 keeps the picked forms but fills each
with the densest real data the audit has, and one palette carries one meaning across the figure:
  record (what the deposit states)        mauve     REC
  reads (what the genotypes show)         lavender  RDS
  contradiction (record and reads differ) orange    ACC   (the only accent)
  everything else                         greys
The palette follows the Prov-GigaPath overview the user picked for 1a (pink tile-level, lavender slide-level, orange off-pattern
cells). Data come from figures/v5/data and the cartprobe audit tables (read-only).
Colour stage (2026-11-17): the hexes above are now roles in palettes8.json (systems S0-S4, env PAL); see the role block below."""
import sys, json, os
from pathlib import Path
sys.path.insert(0, '/Volumes/ResearchData/Claude/figtaste'); sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from layout import audit
from lay6 import slot

ROOT = Path(__file__).resolve().parents[2]
V6 = ROOT / 'figures' / 'v6'; D = ROOT / 'figures' / 'v5' / 'data'
# Output switch (colour stage, 2026-11-17): with FK_OUT set, every panel script writes its panels (svg + layout.json) into $FK_OUT/panels
# and its pilot PNGs into $FK_OUT/pilots, and 99_compose_v8.py composes from there into $FK_OUT. Unset: as before (v6 panels, v7 panels,
# v6 pilots). In one folder f1.py/f2.py must run before p1.py/p2.py: the pilots p1/p2 replace f1a-c and f2d, f2f.
FK_OUT = os.environ.get('FK_OUT')
if FK_OUT:
    PAN = Path(FK_OUT) / 'panels'; PAN7 = PAN; PILOTS = Path(FK_OUT) / 'pilots'
else:
    PAN = V6 / 'panels'; PAN7 = ROOT / 'figures' / 'v7' / 'panels'; PILOTS = V6 / 'pilots'
for _p in (PAN, PAN7, PILOTS): _p.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / 'scripts'))
VALUES = json.loads((ROOT / 'manuscript' / 'values.json').read_text())
val = lambda k: str(VALUES[k]['value'] if isinstance(VALUES[k], dict) else VALUES[k])
# type sizes from the finished figure system (figkit WORKFLOW.md / figtaste layout.canvas, 2026-11-17): FA 6 every axis title, FF 5 ticks
# and small labels, FT 6.5 in-panel titles, FB 7 body; math text in Arial. Figs. 1-2 v7 were drawn at 5.6/5.2 before this and are
# re-rendered at these sizes in the compliance pass.
FB, FT, FA, FF = 7, 6.5, 6.0, 5.0
plt.rcParams.update({'font.family': 'Arial', 'font.size': 5.6, 'axes.linewidth': 0.45, 'xtick.major.width': 0.45, 'ytick.major.width': 0.45,
                     'xtick.major.size': 1.6, 'ytick.major.size': 1.6, 'xtick.labelsize': FF, 'ytick.labelsize': FF, 'axes.labelsize': FA,
                     'legend.fontsize': FF, 'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic',
                     'mathtext.bf': 'Arial:bold', 'mathtext.sf': 'Arial', 'mathtext.default': 'regular', 'svg.fonttype': 'none', 'pdf.fonttype': 42, 'axes.titlesize': 6, 'axes.edgecolor': '#3A3A3A',
                     'xtick.color': '#3A3A3A', 'ytick.color': '#3A3A3A', 'text.color': '#222222', 'axes.labelcolor': '#222222'})
MM = 1 / 25.4
# ---- colour roles (colour stage 2026-11-17): every data colour of every panel comes from palettes8.json through these names; read its
# "_doc" for what each role means. System from env PAL (default S0). PAL.export puts the roles here as REC_LIGHT, READS, READS_DIFF,
# READS_LIGHT, NC, ACC, ACC_DARK, ACC_LIGHT, TTISSUE, TCULTURE, TORGANOID, TLINE, G1-G4, plus tint, al, mix, ctext, onfill and PAL.
# Text in a role colour goes through ctext(role); text on a fill through onfill(fill). Neutrals (INK, MUT, GRY, GRL, GRF, FRM) stay.
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from layout.palette import Palette, NEUTRAL_MID
PAL = Palette(Path(__file__).resolve().parent / 'palettes8.json')
PAL.export(globals())
NEAR_WHITE = NEUTRAL_MID                                     # light end of every sequential ramp
REC = {'deep': PAL.rec, 'light': PAL.rec_light, 'faint': PAL.tint(PAL.rec_light, 0.5),            # record: same stated donor / different donors
       'mid': mix(PAL.rec, PAL.rec_light, 0.5)}                                               # 'mid' only for the retired v6 scripts
RDS = {'ink': PAL.reads, 'deep': PAL.reads, 'mid': PAL.reads_diff, 'light': PAL.reads_light, 'faint': PAL.tint(PAL.reads, 0.9)}
READS_ZONE = RDS['faint']                                    # ground of a 'same person' zone (4a zero strip, 5d)
ACC, ACC_L, ACC_D = PAL.acc, PAL.acc_light, PAL.acc_dark     # contradiction: marks / light fills / text and edges
TCOL = {'primary_tissue': PAL.tTissue, 'primary_culture': PAL.tCulture, 'organoid': PAL.tOrganoid, 'cell_line': PAL.tLine,
        'other': PAL.g3, 'no reads': '#FFFFFF'}                  # sample types (1c, 3a-c); 'other' and 'no reads' are context (g2 sits on S0's tLine)
LCOL = {'MCF7': PAL.g1, 'Hs 343.T': PAL.g2, 'hTERT-HME1': PAL.g3, 'Namalwa': PAL.g4}   # GSE123604 lines (6a-c): context, four warm greys
GT = {0: PAL.reads_light, 1: PAL.reads_diff, 2: PAL.reads}   # genotype from the reads (1a): both reference, one of each, both alternative
INK, MUT, GRY, GRL, GRF, FRM = '#222222', '#5D6470', '#B9BCC2', '#E3E4E7', '#F3F3F5', '#8A8F98'
# the opposite-homozygote rate, one ramp for 1a, 1b, 4a tiles and 5a: log10 0.01% -> 30%; same person dark, 1% (the different-people
# threshold) at reads_diff, 5% at reads_light, 30% near white. Tiles (1a, 1b, 4a) clip at 5%, so their high end is reads_light.
RATE_LO, RATE_HI = 1e-4, 0.3
rate_x = lambda r: (np.log10(np.maximum(r, RATE_LO)) - np.log10(RATE_LO)) / (np.log10(RATE_HI) - np.log10(RATE_LO))
RATE_CMAP = LinearSegmentedColormap.from_list('rate', [(0.0, PAL.reads), (float(rate_x(0.01)), PAL.reads_diff),
                                                      (float(rate_x(0.05)), PAL.reads_light), (1.0, NEAR_WHITE)])


def rate_rgb(r, cap=RATE_HI):
    """RGB of an opposite-homozygote rate on the shared ramp; cap = rate at which the scale is clipped (tiles: 0.05)."""
    return RATE_CMAP(float(np.clip(rate_x(min(r, cap)), 0, 1)))[:3]


def rate_key(ax, cap, ticks, labels):
    """A colour bar of the shared rate ramp from 0.01% to cap, in log10 units, ticks at their true rates."""
    lo, hi = np.log10(RATE_LO), np.log10(cap); v = np.linspace(lo, hi, 200)
    ax.imshow(RATE_CMAP(rate_x(10 ** v))[None, :, :3], aspect='auto', extent=[lo, hi, 0, 1]); ax.set_yticks([]); ax.set_xlim(lo, hi)
    ax.set_xticks([np.log10(max(t, RATE_LO)) for t in ticks]); ax.set_xticklabels(labels)


# expression and other magnitudes of the reads (2c density, 5b, 5c): near white -> reads_light -> reads_diff -> reads
READS_CMAP = LinearSegmentedColormap.from_list('reads', [NEAR_WHITE, PAL.reads_light, PAL.reads_diff, PAL.reads])
# absolute error in Fig. 6c: neutral greys (not a role)
ERR_CMAP = LinearSegmentedColormap.from_list('er2', ['#ECEDF0', '#C9CCD3', '#9DA1AB', '#6C717C', '#3E434D'])


def cmap_part(cm, a, b, n=256):
    """The part a..b (0-1) of a colormap as its own colormap."""
    return LinearSegmentedColormap.from_list(f'{cm.name}_{a}_{b}', cm(np.linspace(a, b, n)))


def panel(name):
    w, h = slot(name); fig = plt.figure(figsize=(w * MM, h * MM)); return fig, w, h


def ax_mm(fig, x, y, w, h):
    W, H = fig.get_size_inches() / MM; return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def canvas(fig, W, H):
    """Full-panel axes in mm, origin top left."""
    ax = ax_mm(fig, 0, 0, W, H); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis('off'); return ax


def save(fig, name, anchors=None):
    p = PAN / f'{name}.svg'; sc = audit.sidecar(fig, p, anchors); fig.savefig(p, transparent=True, dpi=600); plt.close(fig)
    W, H = sc['size']; bad = [t['s'] for t in sc['texts'] if t['box'][0] < -0.2 or t['box'][1] < -0.2 or t['box'][2] > W + 0.2 or t['box'][3] > H + 0.2]
    print(f'{name} written ({W:.0f} x {H:.0f} mm)' + (f'; text past the edge: {bad}' if bad else ''))
