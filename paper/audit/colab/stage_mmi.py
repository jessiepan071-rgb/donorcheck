"""Stage the GRCh38 no-alt minimap2 short-read index on the Colab account's Drive (donoraudit sorted-upload pass).
Same input file and minimap2 version as the M5 index: GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz (md5 a08035b6...), minimap2 2.31 -x sr.
The index md5 is compared with the M5 copy (7df9d128...). Written to <Drive>/colab_stage/grch38_noalt_sr_mmi/ as 1 GiB parts + manifest."""
import hashlib, json, os, subprocess, time
IN, OUT, ROOT = os.environ["IN_DIR"], os.environ["OUT_DIR"], os.environ["DRIVE_ROOT"]
sh = lambda c: subprocess.run(c, shell=True, check=True)
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()
t0 = time.time(); sh(f"bash {IN}/setup_tools.sh"); print("tools", round(time.time() - t0), flush=True)
W = "/content/ref"; os.makedirs(W, exist_ok=True); gz = f"{W}/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz"
sh(f"curl -sS --retry 5 -o {gz} https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz")
m_gz = md5(gz); print("fna.gz md5", m_gz, "expected a08035b6a6e31780e96a34008ff21bd6", flush=True)
assert m_gz == "a08035b6a6e31780e96a34008ff21bd6"
t1 = time.time(); sh(f"/content/env/bin/minimap2 -t 8 -x sr -d {W}/grch38_noalt.sr.mmi {gz} 2>{OUT}/index.log"); print("index", round(time.time() - t1), flush=True)
m = md5(f"{W}/grch38_noalt.sr.mmi"); same = m == "7df9d1283d5a6acc69f029cc643e6475"; print("mmi md5", m, "identical to M5:", same, flush=True)
sh(f"cd {W} && split -b 1G -d -a 2 grch38_noalt.sr.mmi grch38_noalt.sr.mmi.part")
parts = sorted(p for p in os.listdir(W) if ".part" in p); pm = {p: md5(f"{W}/{p}") for p in parts}
man = dict(mmi_md5=m, identical_to_m5=same, fna_gz_md5=m_gz, minimap2="2.31", parts=pm, bytes=os.path.getsize(f"{W}/grch38_noalt.sr.mmi"))
json.dump(man, open(f"{W}/_manifest.json", "w"), indent=1); json.dump(man, open(f"{OUT}/manifest.json", "w"), indent=1)
dest = f"{ROOT}/colab_stage/grch38_noalt_sr_mmi"
sh(f"rclone copy {W} {dest} --include 'grch38_noalt.sr.mmi.part*' --include '_manifest.json' --transfers 9 --drive-chunk-size 128M -q")
got = subprocess.run(f"rclone md5sum {dest}", shell=True, capture_output=True, text=True, check=True).stdout.split("\n")
dm = {l.split()[1]: l.split()[0] for l in got if l.strip()}
bad = [p for p in parts if dm.get(p) != pm[p]]; print("drive md5 mismatches:", bad, flush=True); assert not bad
print("done", round(time.time() - t0), flush=True)
