"""Donor-identity audit, GEO-wide extension: per-sample GEO records and SRA runs for the drawn series (local).
GSM records as in 01_gse_meta.py (acc.cgi text view via ncurl); SRA RunInfo by esearch (SRX accessions, usehistory) + efetch rettype=runinfo
in chunks of 200 (efetch with term= alone returns 'WebEnv parameter is required'). One run per SRX (most spots), human only.
--runs-only reuses gsm_meta.tsv. Output raw/audit/geo/gsm_meta.tsv, runinfo.tsv, full.tsv (gsm run spots for fp_full.py), full_samples.tsv."""
import io, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
O = "raw/audit/geo"; E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
S = pd.read_csv(f"{O}/sample.tsv", sep="\t")


def curl(url, *data, tries=5, post=False):
    for t in range(tries):                               # POST for long accession lists (a 4 KB GET query comes back empty)
        r = subprocess.run(["ncurl", "-s", "--max-time", "180", *([] if post else ["-G"]), url, *sum((["--data-urlencode", d] for d in data), [])],
                           capture_output=True, text=True)
        if r.returncode == 0 and r.stdout.strip(): return r.stdout
        time.sleep(5 * (t + 1))
    return ""


def get(gse):
    txt = curl("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi", f"acc={gse}", "targ=gsm", "form=text", "view=brief")
    rows, cur = [], None
    for ln in txt.splitlines():
        if ln.startswith("^SAMPLE"):
            cur = dict(gse=gse, gsm=ln.split("=")[1].strip(), ch=[], sra="", desc=[]); rows.append(cur)
        elif cur is None: continue
        elif ln.startswith("!Sample_title"): cur["title"] = ln.split("=", 1)[1].strip()
        elif ln.startswith("!Sample_source_name_ch1"): cur["source"] = ln.split("=", 1)[1].strip()
        elif ln.startswith("!Sample_characteristics_ch1"): cur["ch"].append(ln.split("=", 1)[1].strip())
        elif ln.startswith("!Sample_organism_ch1"): cur["organism"] = ln.split("=", 1)[1].strip()
        elif ln.startswith("!Sample_library_strategy"): cur["strategy"] = ln.split("=", 1)[1].strip()
        elif ln.startswith("!Sample_relation") and "SRA:" in ln: cur["sra"] = ln.split("term=")[-1].strip()
        elif ln.startswith("!Sample_description"): cur["desc"].append(ln.split("=", 1)[1].strip())
    for c in rows: c["ch"] = " | ".join(c["ch"]); c["desc"] = " | ".join(c["desc"])
    if not rows: print("empty", gse, file=sys.stderr)
    return rows


if len(sys.argv) > 1 and sys.argv[1] == "--runs-only": M = pd.read_csv(f"{O}/gsm_meta.tsv", sep="\t")
else:
    with ThreadPoolExecutor(6) as ex: M = pd.DataFrame([r for rs in ex.map(get, S.gse) for r in rs])
    M.to_csv(f"{O}/gsm_meta.tsv", sep="\t", index=False)
M["srx"] = M.sra.fillna("").str.extract(r"(SRX\d+)")[0]
srx = sorted(M.srx.dropna().unique()); parts = []
for i in range(0, len(srx), 200):
    q = " OR ".join(f"{x}[accn]" for x in srx[i:i + 200])
    x = curl(f"{E}/esearch.fcgi", "db=sra", f"term={q}", "usehistory=y", "retmax=0", post=True)
    if "<WebEnv>" not in x: raise SystemExit(f"esearch failed at chunk {i}")
    we = x.split("<WebEnv>")[1].split("<")[0]; qk = x.split("<QueryKey>")[1].split("<")[0]
    t = curl(f"{E}/efetch.fcgi", "db=sra", f"WebEnv={we}", f"query_key={qk}", "rettype=runinfo", "retmode=text")
    if t.strip(): parts.append(pd.read_csv(io.StringIO(t), dtype=str))
    print(i, file=sys.stderr)
R = pd.concat(parts).drop_duplicates("Run"); R = R[R.Run.str.startswith(("SRR", "ERR", "DRR"), na=False)]
R.to_csv(f"{O}/runinfo.tsv", sep="\t", index=False)
R["spots"] = pd.to_numeric(R.spots, errors="coerce").fillna(0).astype(int)
R = R.sort_values("spots", ascending=False).drop_duplicates("Experiment")
X = M[M.organism.fillna("").str.contains("Homo sapiens")].merge(R[["Experiment", "Run", "spots", "LibraryLayout", "Model", "avgLength"]],
                                                               left_on="srx", right_on="Experiment")
X = X[X.spots > 0].drop_duplicates("gsm")
X[["gsm", "Run", "spots"]].to_csv(f"{O}/full.tsv", sep="\t", header=False, index=False)
X[["gse", "gsm", "srx", "Run", "spots", "LibraryLayout", "Model", "avgLength"]].to_csv(f"{O}/full_samples.tsv", sep="\t", index=False)
print(len(M), "GSM;", M.srx.notna().sum(), "with SRX;", len(X), "human samples with a run;", X.gse.nunique(), "series", file=sys.stderr)
