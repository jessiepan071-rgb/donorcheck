"""Additional file 3 (.pdf): supplementary figures S1 and S2 with their legends, numbers filled from manuscript/values.json.
Usage: 61_additional_file3.py [journal]   (figures from figures/<journal>/, default gigascience)"""
import json, sys
from pathlib import Path
import pymupdf as fitz

ROOT = Path(__file__).resolve().parents[1]; J = sys.argv[1] if len(sys.argv) > 1 else 'gigascience'
VV = json.loads((ROOT / 'manuscript/values.json').read_text())
v = lambda k: str(VV[k]['value'] if isinstance(VV[k], dict) else VV[k])
FONT, BOLD = '/System/Library/Fonts/Supplemental/Arial.ttf', '/System/Library/Fonts/Supplemental/Arial Bold.ttf'

FIGS = [
    ('figS1_funnel', 'Fig. S1', 'From the sampling frame to testable series, and what one million reads resolve by protocol.',
     f"a, Series at each step, from the {v('frame_n')} human single-cell series returned by the Gene Expression Omnibus search and the {v('frame_eligible_n')} eligible series that formed the sampling frame "
     f"to the {v('geo_E_n')} series whose genotypes contradict the stated donors after record review, confirmation on disjoint reads "
     f"and a consistency check (log scale). b, Why the other sampled series were not testable. c, Median number of panel sites covered "
     f"by eight or more reads per library at one million reads, by the protocol stated in the sample records; the number of series is "
     f"given in parentheses. d, Share of stated within-series pairs that received a same-person or different-people call; the number of "
     f"pairs is given in parentheses."),
    ('figS2_tools', 'Fig. S2', 'donorcheck, Somalier and ntsm on the same public libraries.',
     f"The comparison used {v('tc_libs')} libraries of four protocols (10x 3′, 10x 5′, single-nucleus and plate-based full-length) from {v('tc_series')} series "
     f"of the random sample without any discrepancy; the first 250,000, 500,000 and 1,000,000 spots of the first run of each library. "
     f"The stated relation of each of the {v('tc_pairs')} within-series pairs served as the truth ({int(v('tc_pairs')) - int(v('tc_pairs_same'))} pairs "
     f"stated to be different donors, {v('tc_pairs_same')} stated to be one donor). a, Informative sites shared by each pair: panel sites "
     f"covered by eight or more reads in both libraries with an alternative allele in either (donorcheck), sites genotyped in both "
     f"libraries (Somalier) and sites compared (ntsm); bars show medians. The dashed line marks the 100-shared-site "
     f"minimum set here for Somalier calls. b, Each tool's calls against the record. Somalier calls without the shared-site minimum are an additional analysis. "
     f"c, Computing time per library on one eight-core machine; times for donorcheck and Somalier include mapping. Somalier "
     f"{v('ver_somalier')}, ntsm {v('ver_ntsm')}, donorcheck 0.1.0. d, Calls of Somalier, with and without the shared-site minimum, and of "
     f"ntsm on the {v('dc_pairs')} library pairs of the random sample whose discrepancy was confirmed on disjoint reads ({v('dc_libs')} libraries in "
     f"{v('dc_series')} series; first 1,000,000 spots), against the audit's genotype call: reproduced (tool colour), contradicted (hatched) or no call "
     f"(grey); the four pairs stated as different donors are drawn on a stretched scale. Panel d is an additional analysis specified before it was run."),
]

doc = fitz.open(); W, H, M = 595, 842, 50                                     # A4 in points
for stem, label, title, legend in FIGS:
    pg = doc.new_page(width=W, height=H); pg.insert_font(fontname='ar', fontfile=FONT); pg.insert_font(fontname='arb', fontfile=BOLD)
    pg.insert_text((M, M), 'Additional file 3: Supplementary figures', fontname='arb', fontsize=9, color=(0.35, 0.35, 0.35))
    src = fitz.open(ROOT / f'figures/{J}/{stem}.pdf'); r = src[0].rect; w = W - 2 * M; h = w * r.height / r.width
    pg.show_pdf_page(fitz.Rect(M, M + 18, M + w, M + 18 + h), src, 0)
    y = M + 18 + h + 16
    pg.insert_textbox(fitz.Rect(M, y, W - M, y + 14), f'{label} | {title}', fontname='arb', fontsize=9.5)
    rc = pg.insert_textbox(fitz.Rect(M, y + 16, W - M, H - M), legend, fontname='ar', fontsize=9, lineheight=1.35)
    assert rc >= 0, f'{label}: legend does not fit ({rc})'
out = ROOT / 'manuscript/additional/Additional_file_3.pdf'; out.parent.mkdir(exist_ok=True); doc.save(out); print(out, doc.page_count, 'pages')
