"""Donor-identity audit, step 1: per-sample GEO metadata for candidate human musculoskeletal single-cell series (exploration; local).
Input raw/audit/gse_msk_sc.tsv (esearch/esummary of GEO DataSets). Keeps joint/tendon/disc/muscle/cartilage series (bone marrow,
leukaemia and transplant series excluded: donor chimerism is expected there). Per GSE: GSM title, source, characteristics, SRA link,
from GEO acc.cgi text view (curl; Python urllib hangs on this network). Output raw/audit/gsm_meta.tsv, one row per GSM."""
import re, subprocess, sys, pandas as pd
from concurrent.futures import ThreadPoolExecutor
D = pd.read_csv("raw/audit/gse_msk_sc.tsv", sep="\t").fillna("")
t = (D.title + " " + D.summary).str.lower()
keep = t.str.contains(r"synovi|cartilag|chondro|menisc|tendon|ligament|intervertebral|nucleus pulposus|annulus|osteoarthrit|rheumatoid|"
                      r"spondyl|psoriatic arthritis|juvenile|skeletal muscle|myo|enthes|joint") & \
       ~t.str.contains(r"marrow|leuk|lymphoma|myeloma|myelodysplas|transplant|chimeris|car t|graft")
D = D[keep]; print(len(D), "series", file=sys.stderr)


def get(gse):
    r = subprocess.run(["ncurl", "-s", "--max-time", "120", f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief"],
                       capture_output=True, text=True)
    rows, cur = [], None
    for ln in r.stdout.splitlines():
        if ln.startswith("^SAMPLE"):
            cur = dict(gse=gse, gsm=ln.split("=")[1].strip(), ch=[], sra=""); rows.append(cur)
        elif cur is None: continue
        elif ln.startswith("!Sample_title"): cur["title"] = ln.split("=", 1)[1].strip()
        elif ln.startswith("!Sample_source_name_ch1"): cur["source"] = ln.split("=", 1)[1].strip()
        elif ln.startswith("!Sample_characteristics_ch1"): cur["ch"].append(ln.split("=", 1)[1].strip())
        elif ln.startswith("!Sample_organism_ch1"): cur["organism"] = ln.split("=", 1)[1].strip()
        elif ln.startswith("!Sample_library_strategy"): cur["strategy"] = ln.split("=", 1)[1].strip()
        elif ln.startswith("!Sample_relation") and "SRA:" in ln: cur["sra"] = ln.split("term=")[-1].strip()
        elif ln.startswith("!Sample_description"): cur.setdefault("desc", []).append(ln.split("=", 1)[1].strip())
    for c in rows: c["ch"] = " | ".join(c["ch"]); c["desc"] = " | ".join(c.get("desc", []))
    if not rows: print("empty", gse, r.returncode, file=sys.stderr)
    return rows


with ThreadPoolExecutor(6) as ex: out = [r for rs in ex.map(get, D.gse) for r in rs]
M = pd.DataFrame(out); M.to_csv("raw/audit/gsm_meta.tsv", sep="\t", index=False)
print(len(M), "samples;", M.gse.nunique(), "series;", (M.sra != "").sum(), "with SRX", file=sys.stderr)
