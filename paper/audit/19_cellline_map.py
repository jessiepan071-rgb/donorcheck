"""Cell-line authentication: map GEO cell-line claims and CCLE runs to Cellosaurus accessions (local; rules in
notes/donoraudit_2026-11-10_cellline_auth_plan.md, 'Name mapping', fixed before results; uses names only, no genotype input).
Usage: 19_cellline_map.py <cellosaurus.txt> <out dir>
Steps:
1. Cellosaurus human records (OX 9606): ID, synonyms, parent (HI), same-individual lines (OI), problematic-line comment.
2. CCLE run -> accession: CCLE name before the first '_' against normalised ID, then synonyms (unique hit only).
3. GEO claim -> CCLE reference line: (a) normalised name equals a CCLE prefix; (b) else a unique Cellosaurus ID hit, then a unique synonym hit,
   whose accession (or, for a derived line, the nearest ancestor via HI) has a CCLE run. Lines with no CCLE profile are 'not authenticable'.
   A name hitting accessions in more than one lineage (ID or synonym, amendment 2) is 'ambiguous' and not authenticated.
4. Same-donor sets: accessions linked by OI, plus each line's HI ancestors and descendants (a derived line is the same individual)."""
import sys, re, collections
from pathlib import Path
import pandas as pd
CEL, OUT = sys.argv[1], Path(sys.argv[2])
norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())

recs, cur = [], None
for ln in open(CEL, encoding="utf-8", errors="replace"):
    k, v = ln[:2], ln[5:].rstrip("\n")
    if k == "ID": cur = dict(id=v, sy=[], hi=[], oi=[], prob="", ox=[])
    elif cur is None: continue
    elif k == "AC": cur["ac"] = v
    elif k == "SY": cur["sy"] += [x.strip() for x in v.split(";") if x.strip()]
    elif k == "HI": cur["hi"].append(v.split(" ! ")[0].strip())
    elif k == "OI": cur["oi"].append(v.split(" ! ")[0].strip())
    elif k == "OX": cur["ox"].append(v)
    elif k == "CC" and v.startswith("Problematic cell line:"): cur["prob"] = v
    elif k == "//": recs.append(cur); cur = None
H = {r["ac"]: r for r in recs if any("NCBI_TaxID=9606" in x for x in r["ox"])}
by_id, by_sy = collections.defaultdict(set), collections.defaultdict(set)
for ac, r in H.items():
    by_id[norm(r["id"])].add(ac)
    for s in r["sy"]: by_sy[norm(s)].add(ac)


def ancestors(ac):
    out, todo = [], list(H.get(ac, {}).get("hi", []))
    while todo:
        x = todo.pop(0)
        if x in out or x not in H: continue
        out.append(x); todo += H[x]["hi"]
    return out


def lookup(n):
    """All human accessions whose normalised ID or synonym equals n; hits that descend from another hit collapse to the ancestor.
    One lineage left -> that accession; several -> ambiguous (amendment 2: e.g. 'H9' = hESC WA09 by synonym and the HuT 78 subline H9 by ID)."""
    h = by_id.get(n, set()) | by_sy.get(n, set())
    h = {a for a in h if not set(ancestors(a)) & h}
    if len(h) == 1:
        a = next(iter(h)); return a, "id" if a in by_id.get(n, set()) else "synonym"
    if len(h) > 1: return None, "ambiguous: " + " ".join(sorted(h))
    return None, "no Cellosaurus hit"


CC = pd.read_csv(OUT / "ccle_all.tsv", sep="\t", header=None, names=["ccle", "run", "spots"])
CC["prefix"] = CC.ccle.str.split("_").str[0]
CC[["ac", "ac_route"]] = [lookup(norm(p)) for p in CC.prefix]
pref2ccle = dict(zip(CC.prefix, CC.ccle)); ac2ccle = {a: c for a, c in zip(CC.ac, CC.ccle) if isinstance(a, str)}


# same-donor groups: union of OI links and HI ancestry
par = {a: a for a in H}
def find(a):
    while par[a] != a: par[a] = par[par[a]]; a = par[a]
    return a
for a, r in H.items():
    # amendment 3: a hybrid (two HI parents, e.g. D98/HR-1 = HeLa subline x P3HR-1) descends from two individuals, so its HI links are not
    # same-individual links; following them joined HeLa with K-562 and THP-1 with Hep G2.
    for b in r["oi"] + (r["hi"] if len(r["hi"]) == 1 else []):
        if b in H: par[find(a)] = find(b)
CC["donor_group"] = [find(a) if isinstance(a, str) and a in H else "" for a in CC.ac]

C = pd.read_csv("raw/audit/geo/claims.tsv", sep="\t"); Q = C[C.sample_type == "cell_line"].copy()
Q["claim_name"] = Q.claim_donor.astype(str).str.split(":", n=1).str[-1].str.strip()
rows = []
for g, gse, nm in zip(Q.gsm, Q.gse, Q.claim_name):
    n = norm(nm); ac, how = lookup(n); ref, route = "", ""
    if how.startswith("ambiguous"): route = how
    elif n in pref2ccle:
        ref, route = pref2ccle[n], "CCLE name"
        ac = ac or (CC.set_index("ccle").ac.get(ref) if isinstance(CC.set_index("ccle").ac.get(ref), str) else None)
    elif ac:
        if ac in ac2ccle: ref, route = ac2ccle[ac], f"Cellosaurus {how}"
        else:
            anc = [x for x in ancestors(ac) if x in ac2ccle]
            if anc: ref, route = ac2ccle[anc[0]], f"Cellosaurus {how}, parent {anc[0]}"
            else: route = f"Cellosaurus {how}; no CCLE profile"
    else: route = how
    rows.append(dict(gse=gse, gsm=g, claim_name=nm, ac=ac or "", cellosaurus_id=H[ac]["id"] if ac in H else "", ccle_ref=ref, route=route,
                     authenticable=bool(ref), donor_group=find(ac) if ac in H else "", problematic=H[ac]["prob"] if ac in H else ""))
M = pd.DataFrame(rows)
M.to_csv(OUT / "query_map.tsv", sep="\t", index=False); CC.to_csv(OUT / "ccle_map.tsv", sep="\t", index=False)
print("CCLE runs mapped to Cellosaurus:", CC.ac.notna().sum(), "of", len(CC)); print(CC.ac_route.str.split(":").str[0].value_counts().to_string())
print("query samples", len(M), "series", M.gse.nunique(), "authenticable samples", M.authenticable.sum(), "series", M[M.authenticable].gse.nunique(),
      "lines", M[M.authenticable].ccle_ref.nunique())
print(M.route.str.split(";").str[0].str.split(",").str[0].value_counts().to_string())
print(M[~M.authenticable].groupby("claim_name").size().sort_values(ascending=False).head(25).to_string())
