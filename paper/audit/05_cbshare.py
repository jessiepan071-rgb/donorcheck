"""Donor-identity audit, step 5 (M5, in ~/mjob/dupchk): do two same-genotype runs come from one library? Read 1 of the first 200k spots
(fastq-dump -X 200000; 10x barcode read = the 26-30 nt file, BD = 151 nt read 1), cell label per read (10x first 16 nt; BD enhanced
and BD v1 linkers as in mt_stream.py), overlap of the 1,000 most frequent labels. One library sequenced twice shares hundreds;
independent libraries share a handful by chance. Output copied to raw/audit/pilot_cbshare.tsv."""
import collections, itertools, sys
def hd(x,y): return sum(a!=b for a,b in zip(x,y))
def bd(r):
    for v in range(4):
        if r[v+9:v+13]=="GTGA" and r[v+22:v+26]=="GACA": return r[v:v+9]+r[v+13:v+22]+r[v+26:v+35]
def bd1(r):
    if hd(r[9:21],"ACTGGCCTGCGA")<=2 and hd(r[30:43],"GGTAGCGGTGACA")<=2: return r[0:9]+r[21:30]+r[43:52]
lay={"SRR37630520":bd,"SRR37630521":bd,"SRR33946133":bd1,"SRR33946134":bd1}
pairs=[("SRR40812092","SRR40812091"),("SRR40812086","SRR40812087"),("SRR37630521","SRR37630520"),("SRR24899352","SRR24899351"),
("SRR24166747","SRR24166742"),("SRR24166743","SRR24166742"),("SRR24166743","SRR24166747"),("SRR24327515","SRR24166742"),
("SRR24327533","SRR24327526"),("SRR24327526","SRR24327513"),("SRR24327513","SRR24327511"),("SRR33946134","SRR33946133"),("SRR22553875","SRR22553811"),
("SRR40812092","SRR40812086"),("SRR24327515","SRR24327513")]
top={}
for r in {x for p in pairs for x in p}:
    f=lay.get(r,lambda s:s[:16]); c=collections.Counter(f(l.strip()) for l in open(r+".r1")); c.pop(None,None)
    top[r]=set(k for k,_ in c.most_common(1000))
for a,b in pairs: print(a,b,len(top[a]&top[b]))
