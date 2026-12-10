"""Build the fingerprint mini reference on the M5: chrM plus X/Y gametolog and XIST loci (+-2 kb) from GRCh38 no-alt.
Usage: fp_ref.py <GRCh38 no-alt fna.gz> <sexgenes.tsv: gene chrom start end> <out.fa>. Contig names: chrM, or GENE (1-based start in header)."""
import gzip, sys
fa, genes, out = sys.argv[1:4]
G = [l.split() for l in open(genes)]; need = {"chrM"} | {g[1] for g in G}; seqs, name, buf = {}, None, []
with gzip.open(fa, "rt") as f:
    for l in f:
        if l[0] == ">":
            if name in need: seqs[name] = "".join(buf)
            name, buf = l[1:].split()[0], []
        elif name in need: buf.append(l.strip())
    if name in need: seqs[name] = "".join(buf)
with open(out, "w") as w:
    w.write(">chrM\n" + seqs["chrM"] + "\n")
    for g, c, s, e in G:
        s, e = max(1, int(s) - 2000), int(e) + 2000; w.write(f">{g} {c}:{s}-{e}\n{seqs[c][s - 1:e]}\n")
print({k: len(v) for k, v in seqs.items()})
