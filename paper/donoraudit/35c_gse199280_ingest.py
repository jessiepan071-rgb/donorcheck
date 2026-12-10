"""GSE199280: run the edgeR step (35b) and store its summary (plan notes/consequence_plan_2026-11-14.md, section B)."""
import sys, subprocess
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
import pandas as pd
from rdata.proj import Project
P = Project(__file__)
subprocess.run(['Rscript', 'scripts/35b_gse199280_edger.R'], check=True, capture_output=True)
with P.run(__file__, params={'test': 'edgeR quasi-likelihood, FDR < 0.05'}) as run:
    run.table('gse199280_contrast', pd.read_csv('logs/gse199280_edger.tsv', sep='\t'),
              note='injured vs healthy as stated (libraries = donors) and as the reads show (person = unit)')
