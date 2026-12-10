"""Stage a salmon 1.10.0 index of GENCODE v44 transcripts on the Colab account's Drive (colab_stage/salmon_gencode_v44), for g123_job.py.
Runs on a CPU machine with --with-drive; the index files are checked by MD5 after the copy."""
import hashlib, json, os, subprocess, time
OUT, ROOT = os.environ["OUT_DIR"], os.environ["DRIVE_ROOT"]; W = "/content/w"; os.makedirs(W, exist_ok=True)
sh = lambda c: subprocess.run(c, shell=True, check=True, executable="/bin/bash")
t0 = time.time()
# the bioconda salmon 1.10.3 build segfaulted on these machines (exit 139 at index start, 2026-11-14); use the official release binary
sh("cd /content && curl -sSL -o salmon.tgz https://github.com/COMBINE-lab/salmon/releases/download/v1.10.0/salmon-1.10.0_linux_x86_64.tar.gz && tar -xzf salmon.tgz")
SAL = next(str(p) for p in __import__("pathlib").Path("/content").glob("salmon*linux_x86_64/bin/salmon"))
print(subprocess.run(f"{SAL} --version", shell=True, capture_output=True, text=True), flush=True)
tx = f"{W}/gencode.v44.transcripts.fa.gz"
sh(f"curl -sS --retry 5 -o {tx} https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.transcripts.fa.gz")
m = hashlib.md5(open(tx, "rb").read()).hexdigest(); print("fasta md5", m, round(time.time() - t0), flush=True)
sh(f"zcat {tx} | grep '^>' | cut -c2- | awk -F'|' '{{print $1\"\\t\"$2\"\\t\"$6\"\\t\"$8}}' > {OUT}/tx2gene_v44.tsv")
p = os.cpu_count()
sh(f"zcat {tx} | awk '/^>/{{n++}} n<=2000' > {W}/small.fa; {SAL} index -t {W}/small.fa -i {W}/small_idx -p 2 > {OUT}/small_index.log 2>&1"); print("small index ok", flush=True)
sh(f"{SAL} index -t {tx} -i {W}/salmon_gencode_v44 --gencode -p {p} > {OUT}/index.log 2>&1"); print("index", round(time.time() - t0), flush=True)
json.dump(dict(fasta="gencode.v44.transcripts.fa.gz", fasta_md5=m, salmon="1.10.0 (official release binary)", options="--gencode, k=31"), open(f"{W}/salmon_gencode_v44/_stage.json", "w"))
dest = f"{ROOT}/colab_stage/salmon_gencode_v44"
sh(f"rclone copy {W}/salmon_gencode_v44 {dest} --transfers 8 -q")
loc = {f: hashlib.md5(open(f"{W}/salmon_gencode_v44/{f}", "rb").read()).hexdigest() for f in os.listdir(f"{W}/salmon_gencode_v44") if os.path.isfile(f"{W}/salmon_gencode_v44/{f}")}
got = dict(reversed(l.split(None, 1)) for l in subprocess.run(f"rclone md5sum {dest}", shell=True, capture_output=True, text=True).stdout.strip().splitlines())
bad = [f for f in loc if got.get(f) != loc[f]]; print("drive md5 mismatches", bad, flush=True); assert not bad
json.dump(dict(files=loc), open(f"{OUT}/manifest.json", "w"), indent=1); print("done", round(time.time() - t0), flush=True)
