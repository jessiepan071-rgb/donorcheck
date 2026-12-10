"""Recall of the stated-structure extraction (plan notes/consequence_plan_2026-11-14.md, amendment 2, section D): 30 testable series
without a flag at the pre-specified screen, drawn with seed 20261114, re-read in full by a second, independent reading (an LLM session
that saw only the records and the extracted structure; to be spot-checked by an author). Usage: 43_extraction_recall.py raw/recall"""
import sys
sys.path.insert(0, '/Volumes/ResearchData/Claude/rdata')
from pathlib import Path
import pandas as pd
from rdata.proj import Project
D = Path(sys.argv[1]); P = Project(__file__)
with P.run(__file__, params={'seed': 20261114, 'series': 30}) as run:
    run.input('recall_result', path=str(D / 'result.tsv'), note='second reading: verdict per series')
    T = pd.read_csv(D / 'result.tsv', sep='\t'); N = pd.read_csv(D / 'draw.tsv', sep='\t')
    T = T.merge(N, on='gse', how='left')
    run.table('extraction_recall', T, note='second reading of 30 unflagged testable series: missed / wrong / pool_missed relations')
    print(T.verdict.value_counts().to_string()); print('libraries in the 30 series:', int(T.samples.sum()))
