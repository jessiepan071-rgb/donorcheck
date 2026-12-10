"""Data access for the donoraudit figures: cartprobe audit tables (read-only) after completion of the sorted-upload pass."""
from pathlib import Path
import duckdb, numpy as np, pandas as pd

CPR = Path('/Volumes/ResearchData/Claude/cartprobe'); CPDB = CPR / 'db/cartprobe.duckdb'
ROOT = Path(__file__).resolve().parents[1]
GEO, MSK = 'audit_geo4', 'audit_full3'
STRATA = ['primary_tissue', 'primary_culture', 'organoid', 'cell_line']
STRATUM_LABEL = {'primary_tissue': 'Primary tissue', 'primary_culture': 'Primary culture', 'organoid': 'Organoid', 'cell_line': 'Cell line'}


def q(sql):
    with duckdb.connect(str(CPDB), read_only=True) as c:
        return c.execute(sql).df()


def mine(sql):
    with duckdb.connect(str(ROOT / 'db/donoraudit.duckdb'), read_only=True) as c:
        return c.execute(sql).df()


def allpairs(prefix='raw/audit/geo/geo4'):
    """Every screened pair (sample index i, j, shared sites n, opposite homozygotes o) and the sample table in the same order."""
    i, j, n, o = np.load(CPR / f'{prefix}.allpairs_rate.npy')
    S = pd.read_csv(CPR / f'{prefix}.samples.tsv', sep='\t')
    return S, i, j, n, o


def check(cond, msg):
    if not cond: raise SystemExit(f'figure check failed: {msg}')
