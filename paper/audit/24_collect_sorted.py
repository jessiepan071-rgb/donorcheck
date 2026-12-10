"""Collect the sorted-upload pass (Colab, scripts/audit/colab/fp_sorted_job.py; plan notes/donoraudit_2026-11-04.md 'Sorted-upload pass').
Usage: 24_collect_sorted.py <dir holding fetched batch folders spBxx/out> [more dirs ...]
Checks every npz against its manifest md5, then copies first-pass fingerprints to raw/audit/geo/fp_sorted/ (GEO-wide set) or raw/audit/fp_sorted/
(musculoskeletal set) and confirmation fingerprints to the matching *_conf/ folder. Writes raw/audit/sorted_pass/collected.tsv (one row per run)
and prints what is still missing."""
import hashlib, json, shutil, sys
from pathlib import Path
import pandas as pd
A = pd.read_csv("raw/audit/sorted_pass/all_runs.tsv", sep="\t").set_index("gsm")
DST = {"geo": (Path("raw/audit/geo/fp_sorted"), Path("raw/audit/geo/fp_sorted_conf")), "msk": (Path("raw/audit/fp_sorted"), Path("raw/audit/fp_sorted_conf"))}
for a, b in DST.values(): a.mkdir(parents=True, exist_ok=True); b.mkdir(parents=True, exist_ok=True)
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
rows = []
for root in map(Path, sys.argv[1:]):
    for m in sorted(root.glob("*/out/manifest_*.json")) + sorted(root.glob("manifest_*.json")):
        j = json.load(open(m)); g = j["gsm"]; out = m.parent
        if g not in A.index: continue
        r = dict(gsm=g, run=j["run"], set=A.set[g], status=j.get("status"), batch=out.parent.name, spots=j.get("spots_seen"), first=j.get("first"),
                 confirm=j.get("confirm"), cdna_read=j.get("cdna_read"), sites_first=j.get("npz_first", {}).get("panel_sites"),
                 sites_confirm=j.get("npz_confirm", {}).get("panel_sites"))
        if j.get("status") == "ok":
            for tag, sub, dst in (("first", "fp", DST[A.set[g]][0]), ("confirm", "fpconf", DST[A.set[g]][1])):
                src = out / sub / f"{g}.npz"; want = j.get(f"npz_{tag}", {}).get("md5")
                if not want: continue
                if not src.exists() or md5(src) != want: r["status"] = f"md5 mismatch or missing ({tag})"; break
                shutil.copy2(src, dst / src.name)
        rows.append(r)
T = pd.DataFrame(rows).drop_duplicates("gsm", keep="last") if rows else pd.DataFrame(columns=["gsm", "status"])
T.to_csv("raw/audit/sorted_pass/collected.tsv", sep="\t", index=False)
ok = set(T.gsm[T.status == "ok"]); miss = A.index.difference(list(ok))
print(len(ok), "ok of", len(A), "; failed:", (T.status != "ok").sum(), "; not yet collected:", len(miss) - (T.status != "ok").sum())
if (T.status != "ok").any(): print(T[T.status != "ok"][["gsm", "run", "batch", "status"]].to_string(index=False))
