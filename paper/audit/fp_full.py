"""Donor-identity audit, full run (M5): one pass per sample gives all three genetic layers.
Spots of one run -> cDNA reads (longest read file) mapped to GRCh38 no-alt -> temporary sorted BAM -> samtools mpileup over chrM and a fixed
panel of 155,237 autosomal SNPs (sites called in the 47-sample pilot, scripts/audit/fp_nuclear.py) + read counts at the X/Y gametolog and XIST
loci -> <gsm>.npz (mt 16569x4 base counts; panel index, ref and alt counts where covered; sex locus counts) -> BAM and FASTQ deleted.
Mapping is batched: download threads hand finished samples to one mapper, which maps up to --batch samples in a single minimap2 run
(the 8.6 GB index is loaded once per batch; two concurrent loads swapped the 24 GB M5 when another job held 10 GB), tags reads with
the sample as read group and splits the sorted output per sample (samtools split).
Sorted uploads (reads in genome order; GSE160097) are detected after the first pass (one 1-Mb bin or chrM holding most mapped reads) and
listed in sorted_uploads.tsv for a dedicated pass (--dense K re-samples them as K small slices instead; slow: K sequential dumps).
Usage: fp_full.py <samples.tsv: gsm run [total spots]> --panel in/panel.tsv --bed in/panel.bed --loci in/sexgenes.tsv [--spots 1000000]
[--lines main:8,geo:3] [--whole: take each run whole, for genome-ordered uploads] [--from-bam DIR --subsample F] (test mode: reuse existing BAMs, optionally subsampled, no download)."""
from concurrent.futures import ThreadPoolExecutor
import argparse, collections, os, queue, re, subprocess, threading, time
from pathlib import Path
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("samples"); ap.add_argument("--spots", type=int, default=1000000)
ap.add_argument("--panel", required=True); ap.add_argument("--bed", required=True); ap.add_argument("--loci", required=True)
ap.add_argument("--lines", default="main:8"); ap.add_argument("--geo-proxy", default="http://127.0.0.1:17901"); ap.add_argument("--dense", type=int, default=0)
ap.add_argument("--batch", type=int, default=8); ap.add_argument("--whole", action="store_true")
ap.add_argument("--partition", type=int, default=0)   # take each run complete as K contiguous parts dumped --slice-par at a time; keeps the cDNA read only
ap.add_argument("--offset", type=int, default=0)   # skip the first N spots (independent confirmation reads)
ap.add_argument("--dense-only", action="store_true"); ap.add_argument("--slice-par", type=int, default=1)   # runs known to be genome-ordered (e.g. CCLE): go straight to --dense slices
ap.add_argument("--from-bam", default=None); ap.add_argument("--subsample", type=float, default=1.0); a = ap.parse_args()
B = os.environ.get("FP_SRA_BIN", "/Users/vv/Documents/Bioinformatics/envs/phylo/bin"); M = os.environ.get("FP_NGS_BIN", "/Users/vv/Documents/Bioinformatics/envs/bio-ngs/bin")  # PC: env cellfp
IN = Path(os.environ.get("IN_DIR", ".")); OUT = Path(os.environ.get("OUT_DIR", ".")); H = Path.home()
IDX, FA = H / "refs/grch38_noalt.sr.mmi", H / "refs/grch38_noalt.fa"; GEO_KFG = OUT / "geo_settings.mkfg"
PAN = [l.split() for l in open(IN / a.panel)]; PIDX = {(c, int(p)): i for i, (c, p, _, _) in enumerate(PAN)}
LOCI = [l.split() for l in open(IN / a.loci)]; BASES = "ACGT"
INDEL = re.compile(r"[+-](\d+)")


def env_for(via):
    if via != "geo": return None
    e = dict(os.environ)
    for k in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY"): e[k] = a.geo_proxy
    e["NCBI_SETTINGS"] = str(GEO_KFG); return e


def bases(s):
    """mpileup read-base string -> Counter of A/C/G/T (strand-merged), skipping read starts/ends and indel sequences."""
    out = collections.Counter(); i = 0
    while i < len(s):
        ch = s[i]
        if ch == "^": i += 2; continue
        if ch in "+-":
            m = INDEL.match(s, i); i = m.end() + int(m.group(1)); continue
        u = ch.upper()
        if u in BASES: out[u] += 1
        i += 1
    return out


def dump(d, run, rngs, line):
    for t in range(6):
        via = line if t % 2 == 0 else "main"; ok = True
        def one(q):
            dq = d / f"s{q}"; dq.mkdir(exist_ok=True); s0, s1 = rngs[q]
            for u in range(4 if a.partition else 1):          # complete runs: retry a failed part on its own instead of the whole run
                for f in dq.glob("*.fastq"): f.unlink()
                r = subprocess.run([f"{B}/fastq-dump", "-N", str(s0), "-X", str(s1), "--split-files", "-O", str(dq), run], capture_output=True, text=True,
                                   env=env_for(via if u % 2 == 0 else "main"))
                if r.returncode == 0: break
                time.sleep(20)
            if a.partition and r.returncode == 0:             # keep only the cDNA file (longest read; ties -> read 1) so disk holds one read per spot
                fs = sorted(dq.glob("*.fastq")); keep = max(fs, key=rlen) if fs else None
                for f in fs:
                    if f != keep: f.unlink()
            return r
        with ThreadPoolExecutor(max(1, min(a.slice_par, len(rngs)))) as ex:   # slices of one run in parallel: one SRA stream is ~0.06 MB/s
            for r in ex.map(one, range(len(rngs))):
                if r.returncode != 0: ok = False
        if ok:
            for f in sorted(d.glob("s*/*.fastq")):
                with open(d / f.name, "a") as w, open(f) as x: w.write(x.read())
                f.unlink()
            for dq in d.glob("s*"): dq.rmdir()
            return via, None
        for f in d.rglob("*.fastq"): f.unlink()
        for dq in d.glob("s*"): dq.rmdir()
        time.sleep(30 if via == "geo" else 120 * (t + 1))
    return None, r.stderr.strip().replace("\n", " | ")[-200:]


def rlen(f):
    with open(f) as x: x.readline(); return len(x.readline())


def map_batch(items):
    """items: [(gsm, tmp dir)] -> OUT/tmp_<gsm>.bam (+ .bai) for each; one minimap2 run, reads tagged RG:Z:<gsm>, split by read group."""
    bd = OUT / f"batch_{items[0][0]}"; bd.mkdir(exist_ok=True); fq = bd / "all.fq"
    with open(fq, "w") as w:
        for g, d in items:
            f = max(d.glob("*.fastq"), key=rlen)       # cDNA = the longest read
            with open(f) as x:
                for k, ln in enumerate(x):
                    w.write(f"@{g}|{ln[1:].split()[0]}\n" if k % 4 == 0 else ln)
            for f in d.glob("*.fastq"): f.unlink()
    hdr = "".join(f"@RG\\tID:{g}\\tSM:{g}\\n" for g, _ in items)
    awk = "awk -v OFS='\\t' '/^@/{print; next} !r{printf \"%s\", h; r=1} {split($1,a,\"|\"); print $0, \"RG:Z:\" a[1]}' h=\"" + hdr + "\""
    subprocess.run(f"{M}/minimap2 -t 12 -ax sr {IDX} {fq} 2>/dev/null | {awk} | {M}/samtools sort -@2 -m 768M -o {bd}/all.bam - && "
                   f"{M}/samtools split -f '{bd}/%!.bam' {bd}/all.bam", shell=True, check=True)
    for g, _ in items:
        b = bd / f"{g}.bam"; dst = OUT / f"tmp_{g}.bam"
        if b.exists(): os.replace(b, dst)
        else: subprocess.run(f"{M}/samtools view -H -b -o {dst} {bd}/all.bam", shell=True, check=True)
        subprocess.run([f"{M}/samtools", "index", str(dst)], check=True)
    for f in bd.iterdir(): f.unlink()
    bd.rmdir()


def is_sorted(bam):
    """Most mapped reads in one 1-Mb bin of the nuclear genome, or > 90% on chrM: the head of the run is a genome-ordered block."""
    st = [l.split("\t") for l in subprocess.run([f"{M}/samtools", "idxstats", str(bam)], capture_output=True, text=True).stdout.splitlines()]
    tot = sum(int(x[2]) for x in st); mt = sum(int(x[2]) for x in st if x[0] == "chrM")
    if tot == 0: return False
    if mt / tot > 0.9: return True
    p = subprocess.run(f"{M}/samtools view -F 2308 -q 20 {bam} | cut -f3,4", shell=True, capture_output=True, text=True).stdout.split()  # all reads: the BAM is coordinate-sorted
    bins = collections.Counter(f"{c}:{int(x) // 1000000}" for c, x in zip(p[::2], p[1::2]) if c != "chrM")
    return bool(bins) and bins.most_common(1)[0][1] > 0.5 * sum(bins.values())


def fingerprint(bam, gsm, run, info):
    mt = np.zeros((16569, 4), np.int32); ni, nr, na = [], [], []
    pl = subprocess.Popen([f"{M}/samtools", "mpileup", "-l", str(IN / a.bed), "-q", "20", "-Q", "20", "-d", "2000", "-B", str(bam)],
                          stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    for ln in pl.stdout:
        c, p, _, dp, s = ln.split("\t")[:5]
        if dp == "0": continue
        k = bases(s)
        if c == "chrM":
            for j, b in enumerate(BASES): mt[int(p) - 1, j] = k[b]
        else:
            i = PIDX.get((c, int(p)))
            if i is None: continue
            ni.append(i); nr.append(k[PAN[i][2]]); na.append(k[PAN[i][3]])
    pl.wait()
    sex = {}
    for g, c, s0, s1 in LOCI:
        r = subprocess.run([f"{M}/samtools", "view", "-c", "-F", "2308", "-q", "20", str(bam), f"{c}:{s0}-{s1}"], capture_output=True, text=True)
        sex[g] = int(r.stdout.strip() or 0)
    n = int(subprocess.run(f"{M}/samtools view -c -F 2308 {bam}", shell=True, capture_output=True, text=True).stdout.strip() or 0)
    np.savez_compressed(OUT / f"{gsm}.npz", mt=mt, nuc_idx=np.array(ni, np.int32), nuc_ref=np.array(nr, np.int32), nuc_alt=np.array(na, np.int32),
                        sex_genes=np.array(list(sex)), sex_reads=np.array(list(sex.values())), n_mapped=n, run=run, info=info)
    return f"mt_mean {mt.sum() / 16569:.0f} panel_sites {len(ni)} mapped {n}"


def finish(gsm, run, info):
    bam = OUT / f"tmp_{gsm}.bam"
    st = fingerprint(bam, gsm, run, info)
    bam.unlink(); Path(f"{bam}.bai").unlink()
    d = OUT / f"tmp_{gsm}"
    if d.exists(): d.rmdir()
    return f"ok {info} {st}"


def test_one(gsm, run):
    src = Path(a.from_bam) / f"{gsm}.bam"; bam = OUT / f"tmp_{gsm}.bam"
    if a.subsample < 1:
        subprocess.run(f"{M}/samtools view -b -s {42 + a.subsample} -o {bam} {src} && {M}/samtools index {bam}", shell=True, check=True)
        return finish(gsm, run, f"from_bam subsample {a.subsample}")
    return fingerprint(src, gsm, run, "from_bam")


def report(g, r, st):
    with lock: print(g, r, st, flush=True)


def downloader(line):
    """Head of each run (or, for runs re-queued as sorted uploads, --dense small slices) -> map queue."""
    while True:
        try: g, r, dense = DQ.get(timeout=5)
        except queue.Empty:
            if DONE_FEED.is_set() and DQ.empty(): return
            continue
        d = OUT / f"tmp_{g}"; d.mkdir(exist_ok=True)
        if dense:
            tot = SPOTS[g]; k, w = a.dense, max(a.spots // a.dense, 1)
            rngs = [(int(tot * (q + 0.5) / k), int(tot * (q + 0.5) / k) + w - 1) for q in range(k)]
        elif a.partition:
            tot = SPOTS[g]; k = a.partition; rngs = [(tot * q // k + 1, tot * (q + 1) // k) for q in range(k)]
        elif a.whole:
            rngs = [(1, SPOTS[g])]                                  # genome-ordered upload small enough to take whole
        else:
            rngs = [(a.offset + 1, min(a.offset + a.spots, SPOTS.get(g, a.offset + a.spots)))]
        via, err = dump(d, r, rngs, line)
        if via is None:
            d.rmdir(); report(g, r, "dump_fail " + ("dense " if dense else "") + err); PENDING.release(); continue
        MQ.put((g, r, (f"sorted upload: {a.dense} slices x {max(a.spots // a.dense, 1)}" if dense else (f"complete run {SPOTS[g]} in {a.partition} parts" if a.partition else f"whole run {SPOTS[g]}" if a.whole else (f"spots {a.offset + 1}-{a.offset + a.spots}" if a.offset else f"head {a.spots}"))) + f" via {via}", dense))


def mapper():
    while True:
        items = [MQ.get()]
        if items[0] is None: return
        t0 = time.time()
        while len(items) < a.batch and time.time() - t0 < 120:  # wait up to 2 min to fill a batch
            try: x = MQ.get(timeout=5)
            except queue.Empty:
                if DQ.empty() and DONE_FEED.is_set(): break
                continue
            if x is None: MQ.put(None); break
            items.append(x)
        try:
            map_batch([(g, OUT / f"tmp_{g}") for g, _, _, _ in items])
        except Exception as e:
            for g, r, _, _ in items: report(g, r, f"map_error {type(e).__name__}: {e}"[:300]); PENDING.release()
            continue
        for g, r, info, dense in items:
            try:
                bam = OUT / f"tmp_{g}.bam"
                if not dense and not a.whole and not a.partition and SPOTS.get(g, 0) > a.spots * 2 and is_sorted(bam):   # genome-ordered upload
                    bam.unlink(); Path(f"{bam}.bai").unlink()
                    if a.dense > 0: DQ.put((g, r, True)); report(g, r, "sorted upload, re-queued dense"); continue
                    with lock, open(OUT / "sorted_uploads.tsv", "a") as w: w.write(f"{g}\t{r}\t{SPOTS[g]}\n")
                    (OUT / f"tmp_{g}").rmdir(); report(g, r, "sorted upload, deferred"); PENDING.release(); continue
                report(g, r, finish(g, r, info))
            except Exception as e:
                report(g, r, f"error {type(e).__name__}: {e}"[:300])
            PENDING.release()


lines = [(x.split(":")[0], int(x.split(":")[1])) for x in a.lines.split(",")]
if any(l == "geo" for l, _ in lines):
    u = H / ".ncbi/user-settings.mkfg"
    GEO_KFG.write_text((u.read_text() if u.exists() else "") + f'/http/proxy/path = "{a.geo_proxy.split("://")[-1]}"\n/http/proxy/enabled = "true"\n')
S = [l.split()[:2] for l in open(IN / a.samples)]; SPOTS = {l.split()[0]: int(l.split()[2]) for l in open(IN / a.samples) if len(l.split()) > 2}
lock = threading.Lock()
if a.from_bam:
    for g, r in S:
        if not (OUT / f"{g}.npz").exists(): report(g, r, test_one(g, r))
else:
    for d in [*OUT.glob("tmp_*"), *OUT.glob("batch_*")]:                                # leftovers of an interrupted run: files are appended to, so start clean
        if d.is_dir(): subprocess.run(["rm", "-rf", str(d)])
        else: d.unlink()
    todo = [(g, r) for g, r in S if not (OUT / f"{g}.npz").exists()]
    DQ, MQ = queue.Queue(), queue.Queue(maxsize=2 * a.batch)   # bounded: downloads pause while the mapper is behind (disk)
    DONE_FEED = threading.Event(); PENDING = threading.Semaphore(0)
    for g, r in todo: DQ.put((g, r, a.dense_only and a.dense > 0))
    ts = [threading.Thread(target=downloader, args=(l,), daemon=True) for l, n in lines for _ in range(n)]
    mt_ = threading.Thread(target=mapper, daemon=True); mt_.start()
    for t in ts: t.start()
    for _ in todo: PENDING.acquire()                         # each sample releases once: npz written, failed, or re-queued then finished
    DONE_FEED.set(); MQ.put(None); mt_.join(timeout=60)
print("done", flush=True)
