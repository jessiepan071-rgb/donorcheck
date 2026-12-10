"""Sorted-upload pass (plan notes/donoraudit_2026-11-04.md, 'Sorted-upload pass', fixed 2026-11-12 before any of these runs was fingerprinted).
Usage (Colab via cjob, or M5 for testing): fp_sorted_job.py <runs.tsv: gsm run spots> [--first 1000000] [--confirm 5000000] [--dumpers 2]
IN_DIR holds runs.tsv, fp_full.py, fqsample.c, setup_tools.sh, in/{panel.tsv,panel.bed,sexgenes.tsv} and grch38_noalt_sr_mmi/ (1 GiB parts + _manifest.json).
Per run: whole run from the SRA S3 bucket (NCBI prefetch if absent) -> probe 2,000 spots for the cDNA read (longest; ties -> lowest read number)
-> fastq-dump in 8 parallel spot ranges | fqsample (splitmix64 hash of run number and spot number): first-pass set (1M expected) and disjoint confirmation set (5M expected)
-> minimap2 -ax sr | samtools sort -> fp_full.py --from-bam (unchanged pileup) -> OUT/fp/<gsm>.npz, OUT/fpconf/<gsm>.npz, OUT/manifest_<gsm>.json.
Tools: SRA_BIN / NGS_BIN (default /content/env/bin); index: MMI (default assembled from the Drive parts)."""
from concurrent.futures import ThreadPoolExecutor
import argparse, hashlib, json, os, queue, subprocess, threading, time
from pathlib import Path
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("runs"); ap.add_argument("--first", type=int, default=1000000)
ap.add_argument("--confirm", type=int, default=5000000); ap.add_argument("--dumpers", type=int, default=1); ap.add_argument("--map-threads", type=int, default=8)
ap.add_argument("--ranges", type=int, default=8)
# --serial (2026-11-13, implementation only): map each run before the next run is fetched and dumped, so the 8 fastq-dump ranges of a large
# aligned-BAM run never overlap a minimap2 job (overlap exhausted the 51 GB machines). The per-spot hash makes the selection identical.
ap.add_argument("--serial", action="store_true"); ap.add_argument("--attempts", type=int, default=4)
# --prefetch-deps (2026-11-13, implementation only): fetch with NCBI prefetch and keep the run's reference-sequence dependencies beside it,
# for aligned-BAM uploads whose dump fails when references are fetched remotely during dumping; spots and selection are unchanged.
ap.add_argument("--prefetch-deps", action="store_true")
a = ap.parse_args()
IN, OUT = Path(os.environ["IN_DIR"]), Path(os.environ["OUT_DIR"]); W = Path(os.environ.get("WORK", "/content/w")); W.mkdir(parents=True, exist_ok=True)
SB = os.environ.get("SRA_BIN", "/content/env/bin"); NB = os.environ.get("NGS_BIN", "/content/env/bin")
for d in ("fp", "fpconf"): (OUT / d).mkdir(exist_ok=True)
sh = lambda c, **k: subprocess.run(c, shell=True, check=True, **k)
log = lambda *x: print(time.strftime("%H:%M:%S"), *x, flush=True)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()


if not os.environ.get("SKIP_SETUP"):
    sh(f"bash {IN}/setup_tools.sh")
MMI = os.environ.get("MMI")
if not MMI:
    src = IN / "grch38_noalt_sr_mmi"; man = json.load(open(src / "_manifest.json")); MMI = str(W / "grch38_noalt.sr.mmi")
    sh(f"cat {' '.join(str(src / p) for p in sorted(man['parts']))} > {MMI}")
    m = md5(MMI); assert m == man["mmi_md5"], "index md5 mismatch"; log("index", m, "identical to M5:", man["identical_to_m5"])
    for p in man["parts"]: (src / p).unlink()
FQS = str(W / "fqsample"); sh(f"cc -O2 -o {FQS} {IN}/fqsample.c")
RUNS = [l.split() for l in open(IN / a.runs) if l.strip()]
todo = [r for r in RUNS if not (OUT / f"manifest_{r[0]}.json").exists()]
log(len(todo), "runs to do of", len(RUNS))
MQ = queue.Queue(maxsize=2); SEM = threading.Semaphore(a.dumpers)


def rlen(f):
    with open(f) as x: x.readline(); return len(x.readline())


def fetch(run, dst):
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
    h = subprocess.run(["curl", "-sSIf", url], capture_output=True, text=True)
    size = next((int(l.split()[1]) for l in h.stdout.splitlines() if l.lower().startswith("content-length")), 0) if h.returncode == 0 else 0
    if size > 64 << 20:                                   # 8 parallel byte ranges (S3: ~58 MB/s per connection, ~385 MB/s with 8)
        P = 8; cuts = [size * i // P for i in range(P + 1)]; parts = [Path(f"{dst}.p{i}") for i in range(P)]
        for t in range(3):
            ps = [subprocess.Popen(["curl", "-sS", "-f", "--retry", "5", "-r", f"{cuts[i]}-{cuts[i + 1] - 1}", "-o", str(parts[i]), url]) for i in range(P)]
            if all(p.wait() == 0 for p in ps) and sum(q.stat().st_size for q in parts) == size:
                sh(f"cat {' '.join(map(str, parts))} > {dst} && rm -f {dst}.p*"); return f"s3x8 {size}"
            time.sleep(10)
    for t in range(4):
        r = subprocess.run(["curl", "-sS", "-f", "--retry", "3", "-o", str(dst), "-w", "%{size_download}", url], capture_output=True, text=True)
        if r.returncode == 0 and dst.stat().st_size > 0: return f"s3 {int(r.stdout or 0)}"
        time.sleep(5 * (t + 1))
    d = W / f"pf_{run}"; sh(f"{SB}/prefetch -q -O {d} --max-size 200g {run}")
    f = next(d.rglob(f"{run}.sra*")); os.replace(f, dst); sh(f"rm -rf {d}"); return f"prefetch {dst.stat().st_size}"


def dumper(row):
    gsm, run, spots = row[0], row[1], int(row[2]) if len(row) > 2 else 0
    with SEM:
        t0 = time.time()
        if a.prefetch_deps:
            pdir = W / f"pfd_{run}"; sh(f"{SB}/prefetch -q -O {pdir} --max-size 500g {run}")
            sra = next(pdir.rglob(f"{run}.sra*")); how = f"prefetch+deps {sra.stat().st_size}"
            log(gsm, run, "prefetch dir:", sorted(x.name for x in sra.parent.iterdir())[:12])
        else:
            sra = W / f"{run}.sra"; how = fetch(run, sra)
        t1 = time.time()
        pr = W / f"probe_{run}"; sh(f"{SB}/fastq-dump -X 2000 --split-files -O {pr} {sra} >/dev/null 2>&1")
        fs = sorted(pr.glob("*.fastq"), key=lambda f: int(f.stem.rsplit("_", 1)[-1])); lens = [rlen(f) - 1 for f in fs]
        k = int(fs[max(range(len(fs)), key=lambda i: (lens[i], -i))].stem.rsplit("_", 1)[-1]); sh(f"rm -rf {pr}")
        n = int(subprocess.run(f"{SB}/vdb-dump --info {sra} | awk '/^SEQ/{{gsub(\",\",\"\",$3); print $3}}'", shell=True, capture_output=True, text=True).stdout or 0) or spots
        f1 = min(1.0, a.first / n); f2 = min(1.0 - f1, a.confirm / n)
        A, B = W / f"{gsm}.first.fq", W / f"{gsm}.conf.fq"
        P = a.ranges if n > 4 * a.ranges * 100000 else 1; cuts = [n * i // P for i in range(P + 1)]
        # fastq-dump streams (fasterq-dump --stdout spools the whole run to temporary files first); P contiguous spot ranges in parallel.
        # Runs loaded from aligned BAMs pull their reference sequences from NCBI while dumping; a failed fetch ends fastq-dump early, so the pipe runs
        # with pipefail, each range must report exactly its spot count, and a failed range is redone (selection is a per-spot hash, so a redo is identical).
        def rng(i):
            want = cuts[i + 1] - cuts[i]
            for t in range(a.attempts):
                p = subprocess.run(f"set -o pipefail; {SB}/fastq-dump --stdout --split-spot --defline-seq '@$si.$ri' --defline-qual '+' -N {cuts[i] + 1} -X {cuts[i + 1]} {sra}"
                                   f" 2>{W}/{run}.dump{i}.log | {FQS} {k} {run[3:]} {f1:.10f} {f2:.10f} {A}.{i} {B}.{i}", shell=True, capture_output=True, text=True,
                                   executable="/bin/bash")
                o = p.stdout.split(); err = open(f"{W}/{run}.dump{i}.log").read()
                rd = [int(x.split()[1]) for x in err.splitlines() if x.startswith("Read ")]
                if p.returncode == 0 and o and rd and rd[-1] == want: return o + [t]
                log(gsm, run, f"range {i} attempt {t + 1}: exit {p.returncode}, read {rd[-1] if rd else 0} of {want}; {err.strip().splitlines()[-4:] }")
                time.sleep(20 * (t + 1))
            raise RuntimeError(f"range {i} incomplete after {a.attempts} attempts")
        with ThreadPoolExecutor(P) as ex: outs = list(ex.map(rng, range(P)))
        sh(f"cat {' '.join(f'{A}.{i}' for i in range(P))} > {A} && cat {' '.join(f'{B}.{i}' for i in range(P))} > {B} && rm -f {A}.* {B}.* {W}/{run}.dump*.log")
        seen = ["spots", sum(int(o[1]) for o in outs), "first", sum(int(o[3]) for o in outs), "confirm", sum(int(o[5]) for o in outs)]
        redo = sum(o[6] for o in outs)
        sra_bytes = sra.stat().st_size
        if a.prefetch_deps: sh(f"rm -rf {W}/pfd_{run}")
        else: sra.unlink()
        info = dict(gsm=gsm, run=run, spots_listed=spots, fetch=how, sra_bytes=sra_bytes, read_lengths=lens, cdna_read=k, f_first=f1, f_confirm=f2,
                    spots_seen=int(seen[1]), spots_n=n, range_redos=redo, first=int(seen[3]), confirm=int(seen[5]), t_fetch=round(t1 - t0), t_sample=round(time.time() - t1))
        log(gsm, run, f"fetched {sra_bytes / 1e9:.1f} GB in {info['t_fetch']}s ({how.split()[0]}), sampled {info['first']}+{info['confirm']} of {info['spots_seen']} in {info['t_sample']}s")
        if a.serial: map_one(info); return
    MQ.put(info)


def mapper():
    while True:
        info = MQ.get()
        if info is None: return
        map_one(info)


def map_one(info):
        gsm, run = info["gsm"], info["run"]; t0 = time.time()
        try:
            for tag, fq, od in (("first", W / f"{gsm}.first.fq", "fp"), ("confirm", W / f"{gsm}.conf.fq", "fpconf")):
                bd = W / f"bam_{tag}"; bd.mkdir(exist_ok=True); bam = bd / f"{gsm}.bam"
                if fq.stat().st_size == 0: fq.unlink(); continue
                sh(f"{NB}/minimap2 -t {a.map_threads} -ax sr {MMI} {fq} 2>{OUT}/map_{gsm}_{tag}.log | {NB}/samtools sort -@2 -m 768M -o {bam} - 2>>{OUT}/map_{gsm}_{tag}.log && {NB}/samtools index {bam}")
                fq.unlink(); smp = IN / f"_one_{gsm}.tsv"; smp.write_text(f"{gsm}\t{run}\n")
                env = dict(os.environ, OUT_DIR=str(OUT / od), FP_NGS_BIN=NB, FP_SRA_BIN=SB)
                sh(f"python3 {IN}/fp_full.py {smp.name} --panel in/panel.tsv --bed in/panel.bed --loci in/sexgenes.tsv --from-bam {bd}", env=env,
                   stdout=subprocess.DEVNULL)
                Path(f"{OUT}/map_{gsm}_{tag}.log").unlink(missing_ok=True); smp.unlink(); bam.unlink(); Path(f"{bam}.bai").unlink()
                npz = OUT / od / f"{gsm}.npz"; z = dict(np.load(npz))
                z["info"] = np.array(f"sorted upload: random {info[tag]} of {info['spots_seen']} spots ({tag} set, splitmix64 seed {run[3:]}), cDNA read {info['cdna_read']}")
                np.savez_compressed(npz, **z); info[f"npz_{tag}"] = dict(md5=md5(npz), panel_sites=int(len(z["nuc_idx"])), n_mapped=int(z["n_mapped"]))
            info["t_map"] = round(time.time() - t0); info["status"] = "ok"
        except Exception as e:
            info["status"] = f"failed: {e}"
        json.dump(info, open(OUT / f"manifest_{gsm}.json", "w"), indent=1)
        log(gsm, info["status"], "map+pileup", info.get("t_map"), "s; sites", info.get("npz_first", {}).get("panel_sites"), info.get("npz_confirm", {}).get("panel_sites"))


def memlog():
    while True:
        m = dict(l.split(":", 1) for l in open("/proc/meminfo")) if Path("/proc/meminfo").exists() else {}
        with open(OUT / "mem.log", "a") as f: f.write(f"{time.strftime('%H:%M:%S')} avail_gb {int(m.get('MemAvailable', '0 kB').split()[0]) / 2**20:.1f} disk_free_gb {os.statvfs(W).f_bavail * os.statvfs(W).f_frsize / 1e9:.0f}\n")
        time.sleep(30)


threading.Thread(target=memlog, daemon=True).start()
mt = threading.Thread(target=mapper); mt.start()
def _safe(row):
    try: dumper(row)
    except Exception as e:
        log(row[0], row[1], "dump failed:", e); json.dump(dict(gsm=row[0], run=row[1], status=f"failed: {e}"), open(OUT / f"manifest_{row[0]}.json", "w"))


ths = [threading.Thread(target=_safe, args=(row,)) for row in todo]
for t in ths: t.start(); time.sleep(0.5)
for t in ths: t.join()
MQ.put(None); mt.join()
ok = sum(json.load(open(f)).get("status") == "ok" for f in OUT.glob("manifest_*.json")); log("done", ok, "ok of", len(RUNS))
