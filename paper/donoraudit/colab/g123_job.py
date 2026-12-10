"""GSE123604 read from its own reads (consequence analysis, 2026-11-14; defined after the identity results of 2026-11-12 were seen).
Each library of this deconvolution benchmark was sequenced in two runs. For every run: whole run from the SRA S3 bucket -> fastq-dump
in 8 spot ranges -> (1) salmon 1.10.0 quant on all reads against GENCODE v44 transcripts; (2) a per-spot hash selection (splitmix64 of run and
spot number, as in the audit) of about 4M reads -> minimap2 -ax sr -> the audit's pileup (fp_full.py, unchanged) at the 155,237-site panel.
Usage (cjob): g123_job.py runs.tsv [--fp-only]   (runs.tsv: run<TAB>gsm<TAB>spots)
--fp-only: fingerprints only, for runs whose salmon pass ran on a standard machine (12.7 GB is too little for the 8.6 GB index).
IN_DIR: runs.tsv, fp_full.py, fqsample.c, in/{panel.tsv,panel.bed,sexgenes.tsv}, grch38_noalt_sr_mmi/ and salmon_gencode_v44/ (from Drive).
Threads follow the machine (2 on a standard CPU machine, 8 on a high-memory one).
OUT_DIR: quant/<run>.sf.gz, fp/<run>.npz, manifest_<run>.json"""
import hashlib, json, os, subprocess, sys, threading, time, queue
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
IN, OUT = Path(os.environ["IN_DIR"]), Path(os.environ["OUT_DIR"]); W = Path("/content/w"); W.mkdir(parents=True, exist_ok=True)
FPONLY = "--fp-only" in sys.argv; E = "/content/env/bin"; NSEL = 4_000_000; NT = os.cpu_count() or 2; SORTM = "512M" if NT <= 2 else "768M"
for d in ("fp", "quant"): (OUT / d).mkdir(exist_ok=True)
sh = lambda c, **k: subprocess.run(c, shell=True, check=True, executable="/bin/bash", **k)
log = lambda *x: print(time.strftime("%H:%M:%S"), *x, flush=True)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()


t0 = time.time()
if not Path(f"{E}/minimap2").exists():
    sh("cd /content && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba")
    sh("/content/bin/micromamba create -y -q -p /content/env -c conda-forge -c bioconda minimap2=2.31 samtools=1.22.1 sra-tools=3.4.1 >/dev/null")
# salmon: official release binary (the bioconda 1.10.3 build segfaulted on these machines, 2026-11-14)
if not list(Path("/content").glob("salmon*linux_x86_64/bin/salmon")):
    sh("cd /content && curl -sSL -o salmon.tgz https://github.com/COMBINE-lab/salmon/releases/download/v1.10.0/salmon-1.10.0_linux_x86_64.tar.gz && tar -xzf salmon.tgz")
SAL = str(next(Path("/content").glob("salmon*linux_x86_64/bin/salmon")))
VER = {t: subprocess.run(c, shell=True, capture_output=True, text=True).stdout.strip().splitlines()[-1] for t, c in
       [("minimap2", f"{E}/minimap2 --version"), ("samtools", f"{E}/samtools --version | head -1"), ("salmon", f"{SAL} --version 2>&1"), ("sra-tools", f"{E}/fastq-dump --version | tail -2")]}
log("tools", VER, round(time.time() - t0), "s")
IDX = W / "unused" if FPONLY else IN / "salmon_gencode_v44" if (IN / "salmon_gencode_v44" / "versionInfo.json").exists() else W / "salmon_v44"
log("salmon index", IDX)
if not FPONLY and not (IDX / "versionInfo.json").exists():
    tx = W / "gencode.v44.transcripts.fa.gz"
    sh(f"curl -sS --retry 5 -o {tx} https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.transcripts.fa.gz")
    json.dump(dict(transcripts_md5=md5(tx)), open(OUT / "salmon_index_source.json", "w"))
    sh(f"{SAL} index -t {tx} -i {IDX} --gencode -p {NT} >{W}/index.log 2>&1"); log("salmon index", round(time.time() - t0), "s")
MMI = W / "grch38_noalt.sr.mmi"
if not MMI.exists():
    src = IN / "grch38_noalt_sr_mmi"; man = json.load(open(src / "_manifest.json"))
    sh(f"cat {' '.join(str(src / p) for p in sorted(man['parts']))} > {MMI}"); assert md5(MMI) == man["mmi_md5"], "index md5 mismatch"
    for p in man["parts"]: (src / p).unlink()
FQS = str(W / "fqsample"); sh(f"cc -O2 -o {FQS} {IN}/fqsample.c")
RUNS = [l.split() for l in open(IN / sys.argv[1]) if l.strip()]
todo = [r for r in RUNS if not (OUT / f"manifest_{r[0]}.json").exists()]; log(len(todo), "runs to do of", len(RUNS))
MQ = queue.Queue(maxsize=1)


def fetch(run, dst):
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
    h = subprocess.run(["curl", "-sSIf", url], capture_output=True, text=True)
    size = next((int(l.split()[1]) for l in h.stdout.splitlines() if l.lower().startswith("content-length")), 0)
    P = 8; cuts = [size * i // P for i in range(P + 1)]; parts = [Path(f"{dst}.p{i}") for i in range(P)]
    for t in range(4):
        ps = [subprocess.Popen(["curl", "-sS", "-f", "--retry", "5", "-r", f"{cuts[i]}-{cuts[i + 1] - 1}", "-o", str(parts[i]), url]) for i in range(P)]
        if size and all(p.wait() == 0 for p in ps) and sum(q.stat().st_size for q in parts) == size:
            sh(f"cat {' '.join(map(str, parts))} > {dst} && rm -f {dst}.p*"); return size
        time.sleep(15 * (t + 1))
    raise RuntimeError("S3 fetch failed")


def dump(row):
    run, gsm, spots = row[0], row[1], int(row[2]); t1 = time.time(); sra = W / f"{run}.sra"; size = fetch(run, sra); t2 = time.time()
    n = int(subprocess.run(f"{E}/vdb-dump --info {sra} | awk '/^SEQ/{{gsub(\",\",\"\",$3); print $3}}'", shell=True, capture_output=True, text=True).stdout or 0) or spots
    P = 8; cuts = [n * i // P for i in range(P + 1)]
    def rng(i):
        for t in range(4):
            f = W / f"{run}.{i}.fq"
            p = subprocess.run(f"set -o pipefail; {E}/fastq-dump --stdout --split-spot --defline-seq '@$si.$ri' --defline-qual '+' -N {cuts[i] + 1} -X {cuts[i + 1]} {sra} 2>{f}.log > {f}",
                               shell=True, executable="/bin/bash")
            rd = [int(x.split()[1]) for x in open(f"{f}.log").read().splitlines() if x.startswith("Read ")]
            if p.returncode == 0 and rd and rd[-1] == cuts[i + 1] - cuts[i]: return rd[-1]
            time.sleep(10)
        raise RuntimeError(f"range {i} incomplete")
    with ThreadPoolExecutor(P) as ex: seen = sum(ex.map(rng, range(P)))
    sra.unlink(); fqs = [W / f"{run}.{i}.fq" for i in range(P)]
    o = subprocess.run(f"cat {' '.join(map(str, fqs))} | {FQS} 1 {run[3:]} {min(1.0, NSEL / n):.10f} 0 {W}/{run}.sel.fq {W}/{run}.none.fq",
                       shell=True, capture_output=True, text=True, check=True).stdout.split()
    info = dict(run=run, gsm=gsm, spots_listed=spots, spots_n=n, spots_seen=seen, sra_bytes=size, selected=int(o[3]), t_fetch=round(t2 - t1), t_dump=round(time.time() - t2))
    log(run, gsm, f"{size / 1e9:.1f} GB, {seen} spots, selected {info['selected']}, fetch {info['t_fetch']}s dump {info['t_dump']}s")
    MQ.put((info, fqs))


def work(info, fqs):
    run = info["run"]; t3 = time.time()
    try:
        if FPONLY:
            for f in fqs: f.unlink()
            info["mode"] = "fp-only"
        else:
            q = W / f"q_{run}"
            sh(f"{SAL} quant -i {IDX} -l A -r {' '.join(map(str, fqs))} -p {NT} --validateMappings -o {q} >{q}.log 2>&1")
            sh(f"gzip -c {q}/quant.sf > {OUT}/quant/{run}.sf.gz")
            mi = json.load(open(q / "aux_info/meta_info.json")); info["salmon"] = dict(processed=mi["num_processed"], mapped=mi["num_mapped"], rate=mi["percent_mapped"],
                                                                                       library_type=json.load(open(q / "lib_format_counts.json")).get("expected_format"))
            for f in fqs: f.unlink()
            sh(f"rm -rf {q} {q}.log"); info["t_salmon"] = round(time.time() - t3)
        sh(f"rm -f {W}/{run}.none.fq {W}/{run}.*.fq.log"); t4 = time.time()
        bd = W / "bam"; bd.mkdir(exist_ok=True); bam = bd / f"{run}.bam"
        sh(f"{E}/minimap2 -t {NT} -ax sr {MMI} {W}/{run}.sel.fq 2>/dev/null | {E}/samtools sort -@1 -m {SORTM} -o {bam} - 2>/dev/null && {E}/samtools index {bam}")
        (W / f"{run}.sel.fq").unlink(); smp = IN / f"_one_{run}.tsv"; smp.write_text(f"{run}\t{run}\n")
        env = dict(os.environ, OUT_DIR=str(OUT / "fp"), FP_NGS_BIN=E, FP_SRA_BIN=E)
        sh(f"cd {IN} && python3 {IN}/fp_full.py {smp.name} --panel in/panel.tsv --bed in/panel.bed --loci in/sexgenes.tsv --from-bam {bd}", env=env, stdout=subprocess.DEVNULL)
        smp.unlink(); bam.unlink(); Path(f"{bam}.bai").unlink()
        info["npz_md5"] = md5(OUT / "fp" / f"{run}.npz"); info["t_map"] = round(time.time() - t4); info["status"] = "ok"
    except Exception as e:
        info["status"] = f"failed: {e}"
        for f in [W / f"{run}.sel.fq", *fqs]:
            if Path(f).exists(): Path(f).unlink()
    json.dump(info, open(OUT / f"manifest_{run}.json", "w"), indent=1)
    log(run, info["status"], "salmon", info.get("salmon", {}).get("rate"), "%", info.get("t_salmon"), "s, map+pileup", info.get("t_map"), "s")


def worker():
    while True:
        it = MQ.get()
        if it is None: return
        work(*it)


wt = threading.Thread(target=worker); wt.start()
for r in todo:
    try: dump(r)
    except Exception as e:
        log(r[0], "dump failed", e); json.dump(dict(run=r[0], gsm=r[1], status=f"failed: {e}"), open(OUT / f"manifest_{r[0]}.json", "w"))
MQ.put(None); wt.join()
json.dump(VER, open(OUT / "tool_versions.json", "w"))
ok = sum(json.load(open(f)).get("status") == "ok" for f in OUT.glob("manifest_*.json")); log("done", ok, "ok of", len(RUNS), round(time.time() - t0), "s")
