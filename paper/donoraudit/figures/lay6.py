"""Figure plans for figures/v6: slicing grids (figtaste.layout). Sizes include each panel's title band."""
import sys
sys.path.insert(0, '/Volumes/ResearchData/Claude/figtaste')
from layout import H, V, solve, content, HEAD

PLANS = {
    # 1: one real series walked through the audit (strip), all 189 testable series as a mosaic, the census and the consequence
    'fig1_overview': V(('f1a', 48 + HEAD), ('f1b', 55 + HEAD), (H(('f1c', 102), ('f1d', None)), 66 + HEAD)),
    # 2: the ruler as a joint density of all pairs, two checks beside it, three checks below
    # 3: the derivation series by series (with the share at each step), the endpoints, every testable series by type and year, the years
    'fig3_estimate': V((H(('f3a', 116), ('f3b', None)), 72 + HEAD), ('f3c', 35 + HEAD)),   # v7 review rounds: top row 14 mm shorter, c taller
    # 4: every contradicted pair at two depths, four cases as record -> reads flows
    'fig4_cases': V(('f4a', 74 + HEAD), (H(('f4b', 56), ('f4c', None), ('f4d', 34), ('f4e', None)), 44 + HEAD)),   # v8: b-e in a's row order (b GSE130888, c edited clones, d corrected controls)   # v7: four case matrices in one row
    # 5: every matched cell-line library against every reference line; the MDA-MB-361 case; the three other mislabelled libraries
    'fig5_celllines': H(('f5a', 100), (V(('f5b', 50 + HEAD), ('f5c', 38 + HEAD), ('f5d', None)), None)),   # v7: expression under b, calibration as d
    # 6: the deposit as a ring, five methods against two truths, the error of every estimate
    'fig6_benchmark': V((H(('f6a', 72), ('f6b', None)), 74 + HEAD), ('f6c', 62 + HEAD)),
    'fig2_ruler': V((H(('f2a', 110), (V(('f2b', 21 + HEAD), ('f2c', None)), None)), 88 + HEAD), (H(('f2d', 58), ('f2e', 56), ('f2f', None)), 54 + HEAD)),
}
FIG_H = {'fig5_celllines': 168.0}   # v8: d taller (review: the four mismatches need weight)
SLOTS, HEIGHTS, OWNER = {}, {}, {}
for f, t in PLANS.items():
    s, h = solve(t, 180.0, FIG_H.get(f)); SLOTS.update(s); HEIGHTS[f] = h
    for k in s: OWNER[k] = f


def slot(name):
    x, y, w, h = content(SLOTS[name], HEAD); return w, h


if __name__ == '__main__':
    for f in PLANS:
        print(f, f'{HEIGHTS[f]:.1f} mm', {k: tuple(round(a, 1) for a in slot(k)) for k in SLOTS if OWNER[k] == f})
