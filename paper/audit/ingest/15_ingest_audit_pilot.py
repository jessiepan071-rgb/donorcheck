"""Ingest the donor-identity audit pilot (scripts/audit/*) into db/cartprobe.duckdb.
283 samples from 24 public musculoskeletal single-cell series: stated donor/sex/pool from GEO (02_claims.py), pooled mtDNA haplotype and
X/Y sex from the head of each run (fp_stream.py, fp_sexremap.zsh, 03_compare.py), autosomal genotypes for 47 samples in flagged series and
controls (fp_nuclear.py, 04_nuclear.py), and cell-label overlap between same-genotype runs (05_cbshare.py).
audit_pilot_individuals groups the 47 nuclear-genotyped samples into people: pairs with >= 300 shared sites and opposite-homozygote rate
< 0.5% are joined (same-person controls 0-0.02%; different people >= 0.96%, typically 3-7%)."""
import sys
import networkx as nx, pandas as pd
sys.path.insert(0, "/Volumes/ResearchData/Claude/rdata")
from rdata.proj import Project  # noqa: E402
P = Project(__file__); D = P.root / "raw/audit"
with P.run(__file__, params={"mt_same": "0 discordant, >=8 informative", "mt_different": ">=2 discordant", "nuclear_sites": "both depth>=8, either AF>=0.3",
                             "opposite_hom": "AF<=0.05 vs >=0.95", "same_person": ">=300 sites and rate <0.5%"}) as run:
    for j in ("fppilot", "fpsex", "fpnuc"):
        run.input(f"mjob:{j}", note="M5 job, scripts/audit")
    run.input("GEO/SRA", path=str(D / "runinfo.tsv"), note="SRA RunInfo for 141 candidate series (efetch with WebEnv)")
    C = pd.read_csv(D / "pilot_claims.tsv", sep="\t")
    run.table("audit_pilot_claims", C, note="stated donor, sex and pooling per GSM, rules per series in 02_claims.py")
    run.table("audit_pilot_samples", pd.read_csv(D / "pilot.samples.tsv", sep="\t"),
              note="mtDNA depth, called sites, second-haplotype mixture, X/Y read counts, XIST, y_frac (male >=0.15, female <=0.03)")
    run.table("audit_pilot_mt_pairs", pd.read_csv(D / "pilot.pairs.tsv", sep="\t"),
              note="pairwise mtDNA haplotype comparison within series (cross-series rows only when observed same)")
    N = pd.read_csv(D / "pilot_nuclear.tsv", sep="\t")
    run.table("audit_pilot_nuclear_pairs", N, note="autosomal opposite-homozygote rate per pair, 47 samples")
    run.table("audit_pilot_cbshare", pd.read_csv(D / "pilot_cbshare.tsv", sep="\t"),
              note="shared top-1000 cell labels between same-genotype runs; ~0-3 = independent libraries")
    G = nx.Graph(); G.add_nodes_from(set(N.gsm_a) | set(N.gsm_b))
    ok = N[N.sites >= 300]
    G.add_edges_from(ok[ok.opp_rate < 0.005][["gsm_a", "gsm_b"]].values)
    ci = C.set_index("gsm"); rows = []
    for k, comp in enumerate(sorted(nx.connected_components(G), key=lambda c: sorted(c)[0])):
        for g in sorted(comp):
            rows.append(dict(person=f"N{k + 1:02d}", gsm=g, gse=ci.gse.get(g), title=ci.title.get(g), claim_donor=ci.claim_donor.get(g),
                             n_libraries=len(comp), stated_donors=len({ci.claim_donor.get(x) for x in comp})))
    run.table("audit_pilot_individuals", pd.DataFrame(rows),
              note="people inferred from autosomal genotypes (GSE160097 not resolvable: position-sorted upload, too few sites)")
