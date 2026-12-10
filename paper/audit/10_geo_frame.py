"""Donor-identity audit, GEO-wide extension: sampling frame and stratified random sample (local; plan fixed 2026-11-07 before any result).
Frame: GEO series, Homo sapiens, 'expression profiling by high throughput sequencing', text matching single cell / single-cell / scRNA-seq /
snRNA-seq / single nucleus (esearch, 11,753 series on 2026-11-07); kept if 3-40 samples and public date 2018-2026.
Sample: 45 series per publication year 2018-2026 (fewer if the year has fewer), numpy seed 20261107, after removing the 128 series of the
musculoskeletal audit (reported separately). Super-series are dropped (their samples sit in sub-series).
Output raw/audit/geo/frame.tsv (every frame series: gse, n_samples, year, title, gdstype) and raw/audit/geo/sample.tsv (the drawn series)."""
import json, subprocess, sys, time
from pathlib import Path
import numpy as np, pandas as pd
O = Path("raw/audit/geo"); O.mkdir(parents=True, exist_ok=True)
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TERM = ('("Homo sapiens"[Organism]) AND gse[Entry Type] AND ("single cell"[All Fields] OR "single-cell"[All Fields] OR scRNA-seq[All Fields] '
        'OR snRNA-seq[All Fields] OR "single nucleus"[All Fields]) AND "expression profiling by high throughput sequencing"[DataSet Type]')


def curl(url, *data):
    for t in range(5):
        r = subprocess.run(["ncurl", "-s", "--max-time", "180", "-G", url, *sum((["--data-urlencode", d] for d in data), [])], capture_output=True, text=True)
        if r.returncode == 0 and r.stdout.strip(): return r.stdout
        time.sleep(5 * (t + 1))
    raise RuntimeError(f"no response from {url}")


x = curl(f"{E}/esearch.fcgi", "db=gds", f"term={TERM}", "usehistory=y", "retmax=0")
n = int(x.split("<Count>")[1].split("<")[0]); we = x.split("<WebEnv>")[1].split("<")[0]; qk = x.split("<QueryKey>")[1].split("<")[0]
rows = []
for s in range(0, n, 100):
    for t in range(6):                                   # E-utilities sometimes answers with an error object instead of a result
        j = json.loads(curl(f"{E}/esummary.fcgi", "db=gds", f"WebEnv={we}", f"query_key={qk}", f"retstart={s}", "retmax=100", "retmode=json"))
        if "result" in j: j = j["result"]; break
        time.sleep(10 * (t + 1))
    else: raise RuntimeError(f"esummary failed at {s}: {str(j)[:200]}")
    for u in j["uids"]:
        d = j[u]; rows.append(dict(gse="GSE" + str(d.get("gse", "")), n_samples=int(d.get("n_samples") or 0), pdat=d.get("pdat", ""),
                                   title=d.get("title", ""), gdstype=d.get("gdstype", ""), ssinfo=d.get("ssinfo", ""), entrytype=d.get("entrytype", "")))
    print(s, file=sys.stderr)
F = pd.DataFrame(rows).drop_duplicates("gse")
if len(F) < 0.95 * n: raise SystemExit(f"only {len(F)} of {n} summaries")
F["year"] = F.pdat.str[:4].astype(int)
F["superseries"] = F.title.str.contains("SuperSeries", case=False) | F.ssinfo.str.contains("SuperSeries", case=False)
F.to_csv(O / "frame_all.tsv", sep="\t", index=False)
msk = set(pd.read_csv("raw/audit/full_claims.tsv", sep="\t").gse)
K = F[(F.n_samples >= 3) & (F.n_samples <= 40) & F.year.between(2018, 2026) & ~F.superseries & ~F.gse.isin(msk)]
K.to_csv(O / "frame.tsv", sep="\t", index=False)
rng = np.random.default_rng(20261107); pick = []
for y, g in K.sort_values("gse").groupby("year"):
    pick.append(g.iloc[rng.choice(len(g), size=min(45, len(g)), replace=False)])
S = pd.concat(pick).sort_values(["year", "gse"]); S.to_csv(O / "sample.tsv", sep="\t", index=False)
print(len(F), "series in GEO frame;", len(K), "eligible;", len(S), "drawn;", int(S.n_samples.sum()), "samples")
print(K.groupby("year").size().to_string())
