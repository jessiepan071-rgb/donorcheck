"""Donor-identity audit, step 2: the donor structure each pilot series states, read from GEO sample records (exploration; local).
Rules were written per series after reading every sample record (raw/audit/pilot_meta_view.txt), before any fingerprint was seen.
claim_donor: samples with the same value are stated to come from one person; claim_sex from the record when given.
GSE299518 is stated by its paper (PMID 40721606) to be one RA knee. GSE317327 GSM9469382/3 are stated pools of two fetuses.
GSE270642 was first read with P1/P3/P6 as patients; the series summary says passages (corrected 2026-11-04 after the pilot run)."""
import re, pandas as pd
P = pd.read_csv("raw/audit/pilot_samples.tsv", sep="\t").fillna("")
KEY = re.compile(r"^(patient id|subject_id|patient|individual|donor|subjectid)$")


def field(ch, keys):
    for kv in ch.split(" | "):
        if ":" in kv and re.match(keys, kv.split(":")[0].strip().lower()): return kv.split(":", 1)[1].strip()
    return ""


def claim(r):
    t = r.title
    if r.gse == "GSE160786": return r.gsm                                # 'individual' holds demographics; three cadavers
    if r.gse == "GSE299518": return "RA knee"
    if r.gse == "GSE250242": return re.match(r"(PSA\d|RA\d)", t).group(1)  # PSA3a/PSA3b: two samples of patient 3
    if r.gse == "GSE240061": return field(r.ch, r"^subject_id$")
    if r.gse == "GSE270642": return re.search(r"replicate\d", t).group(0)   # P1/P3/P6 are passages (series summary); replicates = donors
    d = field(r.ch, KEY.pattern)
    if d and not d.startswith("Excluded"): return d                         # GSE348409: three runs left out of the paper
    m = re.search(r"(?i)(PSA patient \d+|RA patient \d+|RA_Patient_\d+|HC donor \d+|patient ?\d+|^P\d+)", t)
    if m: return m.group(1)
    return r.gsm                                                         # one sample per person (GSE324993, GSE348409)


P["claim_donor"] = P.gse + ":" + P.apply(claim, axis=1).astype(str).str.replace(r"(?i)patient[ _]?", "P", regex=True)
P["claim_sex"] = P.ch.map(lambda s: field(s, r"^(sex|gender)$").lower()).replace({"male": "M", "female": "F", "m": "M", "f": "F"})
m = P.gse == "GSE160786"; P.loc[m, "claim_sex"] = P.loc[m, "ch"].str.extract(r"individual: (male|female)")[0].map({"male": "M", "female": "F"})
P.loc[~P.claim_sex.isin(["M", "F"]), "claim_sex"] = ""
P["claim_pool"] = P.gsm.isin(["GSM9469382", "GSM9469383"])
P[["gse", "gsm", "Run", "title", "claim_donor", "claim_sex", "claim_pool"]].to_csv("raw/audit/pilot_claims.tsv", sep="\t", index=False)
print(P.groupby("gse").agg(samples=("gsm", "size"), donors=("claim_donor", "nunique"), sex=("claim_sex", lambda x: (x != "").sum())).to_string())
