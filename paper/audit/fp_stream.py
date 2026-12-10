"""Donor fingerprint per sequencing run (M5, network-bound): first N spots of a run -> reads mapped to chrM and to X/Y gametolog/XIST
loci -> per-sample mtDNA base counts and sex-gene read counts. No cell barcodes needed: the pooled mtDNA haplotype identifies the person.
Usage: fp_stream.py <samples.tsv: gsm run [total spots], relative to $IN_DIR> [--ref fp_mini.fa] [--spread K: K evenly spaced slices] --spots 1000000 --lines main:8,geo:3 [--geo-proxy http://127.0.0.1:17901]. Inputs in $IN_DIR
(samples.tsv, fp_mini.fa); output $OUT_DIR/<gsm>.npz (mt: 16569x4 A,C,G,T counts at base quality >= 20, MAPQ >= 20; sex: reads per locus
at MAPQ >= 20 on the mini reference; n_reads) and <gsm>.sex.fq.gz (reads on the sex loci, for fp_sexremap.zsh). Re-entrant. A failed geo attempt is retried on main (as mt_stream.py)."""
import argparse, gzip, os, queue, re, subprocess, threading, time
from pathlib import Path
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("samples"); ap.add_argument("--spots", type=int, default=1000000)
ap.add_argument("--lines", default="main:8"); ap.add_argument("--geo-proxy", default="http://127.0.0.1:17901"); ap.add_argument("--spread", type=int, default=1); ap.add_argument("--ref", default="fp_mini.fa"); a = ap.parse_args()
B = "/Users/vv/Documents/Bioinformatics/envs/phylo/bin"; M = "/Users/vv/Documents/Bioinformatics/envs/bio-ngs/bin"
IN = Path(os.environ.get("IN_DIR", ".")); OUT = Path(os.environ.get("OUT_DIR", ".")); REF = IN / a.ref
GEO_KFG = OUT / "geo_settings.mkfg"; IDX = {c: i for i, c in enumerate("ACGT")}; CIG = re.compile(r"(\d+)([MIDNSHP=X])")
LOCI = [l[1:].split()[0] for l in open(REF) if l[0] == ">" and not l.startswith(">chrM")]


def env_for(via):
    if via != "geo": return None
    e = dict(os.environ)
    for k in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY"): e[k] = a.geo_proxy
    e["NCBI_SETTINGS"] = str(GEO_KFG); return e


def count(sam, fq):
    mt = np.zeros((16569, 4), np.int32); sex = dict.fromkeys(LOCI, 0); n = 0
    for ln in sam:
        if ln[0] == "@": continue
        f = ln.split("\t", 11); flag = int(f[1])
        if flag & 0x900: continue
        n += 1
        if flag & 4: continue
        if f[2] != "chrM":                            # sex loci: keep every read for the full-genome remap (the mini reference
            fq.write(f"@{f[0]}\n{f[9]}\n+\n{f[10]}\n")  # lacks the rest of the genome, so off-target reads land here)
            if int(f[4]) >= 20: sex[f[2]] += 1
            continue
        if int(f[4]) < 20: continue
        p, q, s = int(f[3]) - 1, f[10], f[9]; i = 0
        for k, op in CIG.findall(f[5]):
            k = int(k)
            if op in "M=X":
                for j in range(k):
                    if ord(q[i + j]) - 33 >= 20 and s[i + j] in IDX and p + j < 16569: mt[p + j, IDX[s[i + j]]] += 1
                p += k; i += k
            elif op in "IS": i += k
            elif op in "DN": p += k
    return mt, sex, n


def one(gsm, run, line):
    done = OUT / f"{gsm}.npz"
    if done.exists(): return "skip"
    d = OUT / f"tmp_{gsm}"; d.mkdir(exist_ok=True)
    tot = SPOTS.get(gsm, 0); k = a.spread if tot > a.spots * 2 else 1
    rngs = [(1, a.spots)] if k == 1 else [(int(tot * (q + 0.5) / k) - a.spots // (2 * k), int(tot * (q + 0.5) / k) + a.spots // (2 * k) - 1) for q in range(k)]
    for t in range(6):
        via = line if t % 2 == 0 else "main"; ok = True
        for q, (s0, s1) in enumerate(rngs):         # sorted uploads (reads in genome order): spread the spots over the run
            dq = d / f"s{q}"; dq.mkdir(exist_ok=True)
            r = subprocess.run([f"{B}/fastq-dump", "-N", str(s0), "-X", str(s1), "--split-files", "-O", str(dq), run], capture_output=True, text=True, env=env_for(via))
            if r.returncode != 0: ok = False; break
        if ok:
            for f in sorted(d.glob("s*/*.fastq")):
                with open(d / f.name, "a") as w, open(f) as x: w.write(x.read())
                f.unlink()
            for dq in d.glob("s*"): dq.rmdir()
            break
        for f in d.rglob("*.fastq"): f.unlink()
        for dq in d.glob("s*"): dq.rmdir()
        time.sleep(30 if via == "geo" else 120 * (t + 1))
    else:
        d.rmdir(); return "dump_fail " + r.stderr.strip().replace("\n", " | ")[-200:]
    fq = sorted(str(f) for f in d.glob("*.fastq"))
    p = subprocess.Popen(f"cat {' '.join(fq)} | {M}/minimap2 -t 2 -ax sr {REF} - 2>/dev/null", shell=True, stdout=subprocess.PIPE, text=True)
    with gzip.open(OUT / f"{gsm}.sex.fq.gz", "wt") as fq: mt, sex, n = count(p.stdout, fq)
    p.wait()
    np.savez_compressed(str(done) + ".tmp.npz", mt=mt, sex=np.array([sex[k] for k in LOCI]), loci=np.array(LOCI), n_reads=n, run=run)
    os.replace(str(done) + ".tmp.npz", done)
    for f in d.iterdir(): f.unlink()
    d.rmdir(); return f"ok {n} mt {int(mt.sum() // 100)} via {via}"


lines = [(x.split(":")[0], int(x.split(":")[1])) for x in a.lines.split(",")]
if any(l == "geo" for l, _ in lines):
    u = Path.home() / ".ncbi/user-settings.mkfg"
    GEO_KFG.write_text((u.read_text() if u.exists() else "") + f'/http/proxy/path = "{a.geo_proxy.split("://")[-1]}"\n/http/proxy/enabled = "true"\n')
Q = queue.Queue(); lock = threading.Lock()
SPOTS = {}
for l in open(IN / a.samples):
    x = l.split(); g, r = x[:2]; Q.put((g, r)); SPOTS[g] = int(x[2]) if len(x) > 2 else 0


def worker(line):
    while True:
        try: g, r = Q.get_nowait()
        except queue.Empty: return
        st = one(g, r, line)
        with lock: print(g, r, st, flush=True)


ts = [threading.Thread(target=worker, args=(l,)) for l, n in lines for _ in range(n)]
for t in ts: t.start()
for t in ts: t.join()
print("done", flush=True)
