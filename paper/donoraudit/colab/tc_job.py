"""Tool comparison (plan notes/consequence_plan_2026-11-14.md, amendment 2, section C): donorcheck, Somalier and ntsm on the same
libraries at the first 250k, 500k and 1M spots of each library's first run (cDNA read).
Usage: tc_job.py extract   (IN_DIR: libs.tsv (sample, run, gse), tool/, grch38_noalt_sr_mmi/ from Drive) -> per-library outputs:
          fp_<depth>/<sample>.npz, som_<depth>/<sample>.somalier, ntsm_<depth>/<sample>.txt, times.tsv, versions.json
       tc_job.py compare   (IN_DIR: tool/, ref_fp/, parts/<batch>/{fp_*,som_*,ntsm_*}) -> dc_<depth>.pairs.tsv, somalier_<depth>.pairs.tsv, ntsm_<depth>.tsv"""
import json, os, subprocess, sys, time
from pathlib import Path
IN, OUT = Path(os.environ["IN_DIR"]), Path(os.environ["OUT_DIR"]); W = Path("/content/w"); W.mkdir(parents=True, exist_ok=True)
E = "/content/env/bin"; NT = os.cpu_count() or 8; DEPTHS = [250_000, 500_000, 1_000_000]
sh = lambda c, **k: subprocess.run(c, shell=True, check=True, executable="/bin/bash", **k)
out = lambda c: subprocess.run(c, shell=True, capture_output=True, text=True, executable="/bin/bash").stdout.strip()
log = lambda *x: print(time.strftime("%H:%M:%S"), *x, flush=True)
def rlen(f):
    with open(f) as x:
        x.readline(); return len(x.readline())


t0 = time.time()
MODE = sys.argv[1] if len(sys.argv) > 1 else "extract"
if MODE == "relate":                   # Somalier relate alone, pinned to the extraction version (IN_DIR: som.tar.gz with som_<depth>/)
    sh("cd /content && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba")
    sh("/content/bin/micromamba create -y -q -p /content/env -c conda-forge -c bioconda somalier=0.3.6 >/dev/null")
    sh(f"/content/bin/micromamba list -p /content/env | grep somalier > {OUT}/conda_versions.txt"); os.environ["PATH"] = f"{E}:" + os.environ["PATH"]
    sh(f"cd {W} && tar -xzf {IN}/som.tar.gz")
    for dp in DEPTHS:
        sh(f"cd {W}/som_{dp} && somalier relate -o {OUT}/somalier_{dp} *.somalier > {OUT}/somalier_{dp}.log 2>&1")
        log(dp, "somalier pairs", out(f"tail -n +2 {OUT}/somalier_{dp}.pairs.tsv | wc -l"))
    log("relate done", out("somalier --version 2>&1 | head -1"), round(time.time() - t0), "s"); sys.exit(0)
if MODE == "disc":                     # amendment 3: Somalier and ntsm on the confirmed discrepant pairs, 1M spots, one batch of whole series
    sh("cd /content && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba")
    sh("/content/bin/micromamba create -y -q -p /content/env -c conda-forge -c bioconda minimap2=2.31 samtools=1.22.1 sra-tools=3.4.1 somalier=0.3.6 ntsm=1.2.1 >/dev/null")
    sh(f"/content/bin/micromamba list -p /content/env | grep -E 'somalier|ntsm|minimap2|samtools|sra-tools' > {OUT}/conda_versions.txt"); os.environ["PATH"] = f"{E}:" + os.environ["PATH"]
    src = IN / "grch38_noalt_sr_mmi"; man = json.load(open(src / "_manifest.json")); MMI = W / "grch38.mmi"
    sh(f"cat {' '.join(str(src / p) for p in sorted(man['parts']))} > {MMI}")
    FA = W / "grch38.fa"
    sh(f"curl -sS --retry 5 https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz | gunzip > {FA} && samtools faidx {FA}")
    SITES = W / "sites.hg38.vcf.gz"; sh(f"curl -sSL --retry 5 -o {SITES} https://github.com/brentp/somalier/files/3412456/sites.hg38.vcf.gz")
    NTS = W / "human_sites_n10.fa"
    for u in ["https://raw.githubusercontent.com/JustinChu/ntsm/main/data/human_sites_n10.fa", "https://raw.githubusercontent.com/JustinChu/ntsm/master/data/human_sites_n10.fa"]:
        if subprocess.run(f"curl -sSLf --retry 3 -o {NTS} {u}", shell=True).returncode == 0 and NTS.stat().st_size > 10000: break
    log("references ready", out("somalier --version 2>&1 | head -1"), NTS.stat().st_size, round(time.time() - t0), "s")
    libs = [l.split("\t") for l in open(IN / sys.argv[2]).read().strip().splitlines()[1:]]
    sd, nd = OUT / "som", OUT / "ntsm"; sd.mkdir(exist_ok=True); nd.mkdir(exist_ok=True); rows = []
    for sample, run, gse in libs:
        d = W / sample; d.mkdir(exist_ok=True); t1 = time.time()
        try:
            sh(f"fastq-dump -X 1000000 --split-files -O {d} {run} >/dev/null 2>&1")
            fs = sorted(d.glob("*.fastq"), key=lambda f: int(f.stem.rsplit('_', 1)[-1])); lens = [rlen(f) for f in fs]
            fq = fs[max(range(len(fs)), key=lambda i: (lens[i], -i))]; bam = d / f"{sample}.bam"; ta = time.time()
            sh(f"minimap2 -t {NT} -ax sr -R '@RG\\tID:{sample}\\tSM:{sample}' {MMI} {fq} 2>/dev/null | samtools sort -@2 -o {bam} - && samtools index {bam}"); tb = time.time()
            r = subprocess.run(f"somalier extract -d {sd} --sites {SITES} -f {FA} {bam}", shell=True, capture_output=True, text=True); tc = time.time()
            subprocess.run(f"ntsmCount -t {NT} -s {NTS} {fq} > {nd}/{sample}.txt 2>{nd}/{sample}.err", shell=True); td = time.time()
            rows.append(dict(sample=sample, run=run, gse=gse, map_s=round(tb - ta, 1), somalier_extract_s=round(tc - tb, 1), ntsm_s=round(td - tc, 1), som_ok=(sd / f"{sample}.somalier").exists()))
            log(sample, run, "done", round(time.time() - t1), "s")
        except Exception as e:
            log(sample, run, "failed", e); open(OUT / "failures.txt", "a").write(f"{sample}\t{run}\t{e}\n")
        sh(f"rm -rf {d}")
    import csv
    with open(OUT / "disc_times.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    sh(f"cd {sd} && somalier relate -o {OUT}/somalier_disc *.somalier > {OUT}/somalier_disc.log 2>&1")
    sh(f"ntsmEval -a {nd}/*.txt > {OUT}/ntsm_disc.tsv 2> {OUT}/ntsm_disc.log || ntsmEval {nd}/*.txt > {OUT}/ntsm_disc.tsv 2>> {OUT}/ntsm_disc.log")
    log("disc done: somalier pairs", out(f"tail -n +2 {OUT}/somalier_disc.pairs.tsv | wc -l"), "ntsm pairs", out(f"tail -n +2 {OUT}/ntsm_disc.tsv | wc -l"), round(time.time() - t0), "s"); sys.exit(0)
if MODE == "somalier":                 # re-run of the Somalier step: BAMs with a read group naming the sample, stderr kept
    sh("cd /content && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba")
    sh("/content/bin/micromamba create -y -q -p /content/env -c conda-forge -c bioconda minimap2=2.31 samtools=1.22.1 sra-tools=3.4.1 somalier >/dev/null")
    os.environ["PATH"] = f"{E}:" + os.environ["PATH"]
    src = IN / "grch38_noalt_sr_mmi"; man = json.load(open(src / "_manifest.json")); MMI = W / "grch38.mmi"
    sh(f"cat {' '.join(str(src / p) for p in sorted(man['parts']))} > {MMI}")
    FA = W / "grch38.fa"
    sh(f"curl -sS --retry 5 https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz | gunzip > {FA} && samtools faidx {FA}")
    SITES = W / "sites.hg38.vcf.gz"; sh(f"curl -sSL --retry 5 -o {SITES} https://github.com/brentp/somalier/files/3412456/sites.hg38.vcf.gz")
    log("sites", out(f"zcat {SITES} | grep -vc '^#'"), "records; somalier", out("somalier --version 2>&1 | head -1"))
    libs = [l.split("\t") for l in open(IN / sys.argv[2]).read().strip().splitlines()[1:]]
    rows = []
    for sample, run, gse in libs:
        d = W / sample; d.mkdir(exist_ok=True)
        try:
            sh(f"fastq-dump -X {max(DEPTHS)} --split-files -O {d} {run} >/dev/null 2>&1")
            fs = sorted(d.glob("*.fastq"), key=lambda f: int(f.stem.rsplit('_', 1)[-1]))
            lens = [rlen(f) for f in fs]; cdna = fs[max(range(len(fs)), key=lambda i: (lens[i], -i))]
            for dp in DEPTHS:
                fq = d / f"r{dp}.fq"; sh(f"head -n {4 * dp} {cdna} > {fq}"); bam = d / f"{sample}.bam"; sd = OUT / f"som_{dp}"; sd.mkdir(exist_ok=True)
                ta = time.time()
                sh(f"minimap2 -t {NT} -ax sr -R '@RG\\tID:{sample}\\tSM:{sample}' {MMI} {fq} 2>/dev/null | samtools sort -@2 -o {bam} - && samtools index {bam}")
                tb = time.time()
                r = subprocess.run(f"somalier extract -d {sd} --sites {SITES} -f {FA} {bam}", shell=True, capture_output=True, text=True); tc = time.time()
                ok = (sd / f"{sample}.somalier").exists()
                rows.append(dict(sample=sample, depth=dp, map_s=round(tb - ta, 1), somalier_extract_s=round(tc - tb, 1), ok=ok, err=r.stderr.strip()[-300:].replace("\n", " ")))
                if not ok: log(sample, dp, "somalier failed:", r.stderr.strip()[-400:])
                bam.unlink(); Path(f"{bam}.bai").unlink(missing_ok=True); fq.unlink()
            sh(f"rm -rf {d}"); log(sample, "done")
        except Exception as e:
            log(sample, "failed", e)
    import csv
    with open(OUT / "somalier_times.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    log("somalier done", round(time.time() - t0), "s"); sys.exit(0)
if MODE == "compare":
    sh("cd /content && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba")
    sh("/content/bin/micromamba create -y -q -p /content/env -c conda-forge -c bioconda somalier=0.3.6 ntsm >/dev/null")
    sh(f"/content/bin/micromamba list -p /content/env | grep -E 'somalier|ntsm' > {OUT}/conda_versions.txt")
    sh(f"pip install -q {IN}/tool"); os.environ["PATH"] = f"{E}:" + os.environ["PATH"]
    if (IN / "parts.tar.gz").exists(): sh(f"cd {IN} && tar -xzf parts.tar.gz")
    log("ntsmEval help:", out("ntsmEval --help 2>&1 | head -40"))
    for dp in DEPTHS:
        for kind in ("fp", "som", "ntsm"):
            (W / f"{kind}_{dp}").mkdir(parents=True, exist_ok=True)
            sh(f"cp {IN}/parts/*/{kind}_{dp}/* {W}/{kind}_{dp}/ 2>/dev/null || true")
        sh(f"donorcheck compare {W}/fp_{dp} --reference {IN}/ref_fp --out {OUT}/dc_{dp} --quiet")
        sh(f"cd {W}/som_{dp} && somalier relate -o {OUT}/somalier_{dp} *.somalier > {OUT}/somalier_{dp}.log 2>&1")
        sh(f"ntsmEval -a {W}/ntsm_{dp}/*.txt > {OUT}/ntsm_{dp}.tsv 2> {OUT}/ntsm_{dp}.log || ntsmEval {W}/ntsm_{dp}/*.txt > {OUT}/ntsm_{dp}.tsv 2>> {OUT}/ntsm_{dp}.log")
        log(dp, "pairs: donorcheck", out(f"tail -n +2 {OUT}/dc_{dp}.pairs.tsv | wc -l"), "somalier", out(f"tail -n +2 {OUT}/somalier_{dp}.pairs.tsv | wc -l"), "ntsm", out(f"tail -n +2 {OUT}/ntsm_{dp}.tsv | wc -l"))
    json.dump({t: out(c) for t, c in [("somalier", "somalier --version 2>&1 | head -1"), ("ntsm", "ntsmCount --version 2>&1 | head -1; ntsmEval --version 2>&1 | head -1"), ("donorcheck", "donorcheck --version")]},
              open(OUT / "versions_compare.json", "w"), indent=1)
    log("compare done", round(time.time() - t0), "s"); sys.exit(0)
sh("cd /content && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba")
sh("/content/bin/micromamba create -y -q -p /content/env -c conda-forge -c bioconda minimap2=2.31 samtools=1.22.1 sra-tools=3.4.1 somalier ntsm >/dev/null")
sh(f"pip install -q {IN}/tool")
os.environ["PATH"] = f"{E}:" + os.environ["PATH"]
VER = {t: out(c) for t, c in [("minimap2", "minimap2 --version"), ("samtools", "samtools --version | head -1"), ("somalier", "somalier --version 2>&1 | head -1"),
                              ("ntsm", "ntsmCount --version 2>&1 | head -1; ntsmEval --version 2>&1 | head -1"), ("donorcheck", "donorcheck --version"), ("sra-tools", "fastq-dump --version | tail -2")]}
json.dump(VER, open(OUT / "versions.json", "w"), indent=1); log("tools", VER)
# references: minimap2 index (Drive), GRCh38 FASTA for Somalier, Somalier and ntsm site files
src = IN / "grch38_noalt_sr_mmi"; man = json.load(open(src / "_manifest.json")); MMI = W / "grch38.mmi"
sh(f"cat {' '.join(str(src / p) for p in sorted(man['parts']))} > {MMI}")
FA = W / "grch38.fa"
sh(f"curl -sS --retry 5 https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz | gunzip > {FA} && samtools faidx {FA}")
SITES = W / "sites.hg38.vcf.gz"
sh(f"curl -sSL --retry 5 -o {SITES} https://github.com/brentp/somalier/files/3412456/sites.hg38.vcf.gz")
NTS = W / "human_sites_n10.fa"
for u in ["https://raw.githubusercontent.com/JustinChu/ntsm/main/data/human_sites_n10.fa", "https://raw.githubusercontent.com/JustinChu/ntsm/master/data/human_sites_n10.fa"]:
    if subprocess.run(f"curl -sSLf --retry 3 -o {NTS} {u}", shell=True).returncode == 0 and NTS.stat().st_size > 10000: break
VER["ntsm_sites"] = f"{NTS.name} {NTS.stat().st_size if NTS.exists() else 0} bytes"; VER["somalier_sites"] = SITES.name
json.dump(VER, open(OUT / "versions.json", "w"), indent=1); log("references ready", round(time.time() - t0), "s")

libs = [l.split("\t") for l in open(IN / (sys.argv[2] if len(sys.argv) > 2 else "libs.tsv")).read().strip().splitlines()[1:]]
times = []
def rlen(f):
    with open(f) as x: x.readline(); return len(x.readline())
for sample, run, gse in libs:
    try:
        d = W / sample; d.mkdir(exist_ok=True); t1 = time.time()
        sh(f"fastq-dump -X {max(DEPTHS)} --split-files -O {d} {run} >/dev/null 2>&1")
        fs = sorted(d.glob("*.fastq"), key=lambda f: int(f.stem.rsplit('_', 1)[-1])); lens = [rlen(f) for f in fs]
        cdna = fs[max(range(len(fs)), key=lambda i: (lens[i], -i))]; tdump = time.time() - t1
        for dp in DEPTHS:
            fq = d / f"r{dp}.fq"; sh(f"head -n {4 * dp} {cdna} > {fq}")
            fp = W / f"fp_{dp}"; fp.mkdir(exist_ok=True)
            ta = time.time(); sh(f"donorcheck fingerprint --fastq {fq} --ref {MMI} --sample {sample} --run {run} --out {fp} --threads {NT} --keep-bam >/dev/null 2>&1"); tb = time.time()
            sd = W / f"som_{dp}"; sd.mkdir(exist_ok=True)
            subprocess.run(f"somalier extract -d {sd} --sites {SITES} -f {FA} {fp}/{sample}.bam >/dev/null 2>&1", shell=True); tc = time.time()
            nd = W / f"ntsm_{dp}"; nd.mkdir(exist_ok=True)
            subprocess.run(f"ntsmCount -t {NT} -s {NTS} {fq} > {nd}/{sample}.txt 2>{nd}/{sample}.err", shell=True); td = time.time()
            (fp / f"{sample}.bam").unlink(); Path(f"{fp}/{sample}.bam.bai").unlink(missing_ok=True); fq.unlink()
            times.append(dict(sample=sample, run=run, depth=dp, donorcheck_s=round(tb - ta, 1), somalier_extract_s=round(tc - tb, 1), ntsm_s=round(td - tc, 1)))
        sh(f"rm -rf {d}"); log(sample, run, "done", round(time.time() - t1), "s (dump", round(tdump), "s)")
    except Exception as e:
        log(sample, run, "failed", e); open(OUT / "failures.txt", "a").write(f"{sample}\t{run}\t{e}\n")
import csv
with open(OUT / "times.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(times[0]), delimiter="\t"); w.writeheader(); w.writerows(times)
for dp in DEPTHS:
    for kind in ("fp", "som", "ntsm"):
        sh(f"cp -r {W}/{kind}_{dp} {OUT}/{kind}_{dp}")
log("all done", round(time.time() - t0), "s")
