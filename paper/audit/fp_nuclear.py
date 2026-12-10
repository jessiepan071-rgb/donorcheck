"""Nuclear-genotype check of flagged sample pairs (M5): first N spots of each run -> cDNA reads (longest read file) mapped to GRCh38
no-alt -> one sorted BAM per sample; then joint pileup over all BAMs at positions where any sample shows a non-reference allele.
Usage: fp_nuclear.py <samples.tsv: gsm run [total spots], relative to $IN_DIR> [--spread K] --spots 2000000 --lines main:8,geo:3. Output $OUT_DIR/<gsm>.bam and
nuclear_ad.tsv.gz (chrom pos ref alt then per-sample ref,alt counts) from bcftools mpileup -a AD (MAPQ >= 20, base quality >= 20)."""
import argparse, os, queue, subprocess, threading, time
from pathlib import Path
ap = argparse.ArgumentParser(); ap.add_argument("samples"); ap.add_argument("--spots", type=int, default=2000000)
ap.add_argument("--lines", default="main:8"); ap.add_argument("--geo-proxy", default="http://127.0.0.1:17901"); ap.add_argument("--spread", type=int, default=1); a = ap.parse_args()
B = "/Users/vv/Documents/Bioinformatics/envs/phylo/bin"; M = "/Users/vv/Documents/Bioinformatics/envs/bio-ngs/bin"
IN = Path(os.environ.get("IN_DIR", ".")); OUT = Path(os.environ.get("OUT_DIR", ".")); H = Path.home()
IDX, FA = H / "refs/grch38_noalt.sr.mmi", H / "refs/grch38_noalt.fa"; GEO_KFG = OUT / "geo_settings.mkfg"
MAPLOCK = threading.Semaphore(2)                       # the 8.6 GB index: at most two mappings at once on 24 GB


def env_for(via):
    if via != "geo": return None
    e = dict(os.environ)
    for k in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY"): e[k] = a.geo_proxy
    e["NCBI_SETTINGS"] = str(GEO_KFG); return e


def one(gsm, run, line):
    bam = OUT / f"{gsm}.bam"
    if bam.exists(): return "skip"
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
    def rlen(f):
        with open(f) as x: x.readline(); return len(x.readline())
    fq = max(d.glob("*.fastq"), key=rlen)               # cDNA = the longest read
    with MAPLOCK:
        subprocess.run(f"{M}/minimap2 -t 6 -ax sr -R '@RG\\tID:{gsm}\\tSM:{gsm}' {IDX} {fq} 2>/dev/null | {M}/samtools sort -@2 -o {bam}.part -",
                       shell=True, check=True)
    os.replace(f"{bam}.part", bam); subprocess.run([f"{M}/samtools", "index", str(bam)], check=True)
    for f in d.iterdir(): f.unlink()
    d.rmdir(); return f"ok via {via}"


lines = [(x.split(":")[0], int(x.split(":")[1])) for x in a.lines.split(",")]
if any(l == "geo" for l, _ in lines):
    u = H / ".ncbi/user-settings.mkfg"
    GEO_KFG.write_text((u.read_text() if u.exists() else "") + f'/http/proxy/path = "{a.geo_proxy.split("://")[-1]}"\n/http/proxy/enabled = "true"\n')
if not FA.exists():
    subprocess.run(f"gzip -cd {H}/refs/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz > {FA}.part && mv {FA}.part {FA} && {M}/samtools faidx {FA}",
                   shell=True, check=True)
S = [l.split()[:2] for l in open(IN / a.samples)]; SPOTS = {l.split()[0]: int(l.split()[2]) for l in open(IN / a.samples) if len(l.split()) > 2}; Q = queue.Queue(); [Q.put(x) for x in S]; lock = threading.Lock()


def worker(line):
    while True:
        try: g, r = Q.get_nowait()
        except queue.Empty: return
        st = one(g, r, line)
        with lock: print(g, r, st, flush=True)


ts = [threading.Thread(target=worker, args=(l,)) for l, n in lines for _ in range(n)]
for t in ts: t.start()
for t in ts: t.join()
bams = [str(OUT / f"{g}.bam") for g, _ in S if (OUT / f"{g}.bam").exists()]
(OUT / "bams.txt").write_text("\n".join(bams) + "\n")
subprocess.run(f"{M}/bcftools mpileup --threads 8 -f {FA} -b {OUT}/bams.txt -q 20 -Q 20 -d 500 -a AD,DP -Ou "
               f"| {M}/bcftools view -i 'INFO/DP>=16' -Ou | {M}/bcftools call -mv --threads 8 -Ou "
               f"| {M}/bcftools view -v snps -m2 -M2 -Ou | {M}/bcftools query -H -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%AD]\\n' | gzip > {OUT}/nuclear_ad.tsv.gz",
               shell=True, check=True)
print("done", flush=True)
