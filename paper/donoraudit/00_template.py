"""Template: every analysis script opens a run, records inputs, writes results through the run."""
import sys
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
from rdata.proj import Project
from rdata import store

P = Project(__file__)

with P.run(__file__, params={}) as run:
    # path = store.fetch('https://…', acc='GSE…', link=P.root / 'raw')
    # run.input('GSE…', path=path, url='https://…')
    # run.table('result_name', df, note='what this table is, in one line')
    pass
