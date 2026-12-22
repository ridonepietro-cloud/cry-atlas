"""Ancestors (PAML codeml + GRASP, PSP indels) of the full-protein trees of every class that has one; 4 jobs in parallel.  Run: py bp07_asr.py"""
import os, sys, json, subprocess, time
from concurrent.futures import ThreadPoolExecutor
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); BP = os.path.join(ROOT, "bp")
env = dict(os.environ, ASR_MIN_OCC="0.2", ASR_PAML_TIMEOUT="43200", ASR_GRASP_THREADS="2", ASR_GRASP_MEM="1500m", PYTHONIOENCODING="utf-8")
jobs = []
for c in "app cyt gpp mcf mpf mpp pra prb tpp vip vpa vpb xpp".split():
    tr = json.load(open(os.path.join(ROOT, "site", "data", c, "trees.json"), encoding="utf-8"))["trees"]
    jobs += [(c, k) for k in ("struct_A", "seq_A") if k in tr]
jobs.sort(key=lambda j: json.load(open(os.path.join(ROOT, "site", "data", j[0], "meta.json"), encoding="utf-8"))["n_rows"])


def run(j):
    c, k = j; t0 = time.time()
    with open(os.path.join(BP, c, "work", "asr_%s.log" % k), "w") as log:
        r = subprocess.run([sys.executable, os.path.join(SC, "asr", "asr_export.py"), c, k, "--indel", "PSP"], env=env, cwd=os.path.join(SC, "asr"), stdout=log, stderr=subprocess.STDOUT)
    print(c, k, "ok" if r.returncode == 0 else "FAILED", "%.0f min" % ((time.time() - t0) / 60), flush=True)


with ThreadPoolExecutor(4) as ex:
    list(ex.map(run, jobs))
