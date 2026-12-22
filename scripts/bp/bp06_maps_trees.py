"""Per class: genome maps + synteny (18a, 18, 18b) and ML trees (20).  Run: py bp06_maps_trees.py gc|trees [codes...]"""
import os, sys, json, shutil, subprocess
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); BP = os.path.join(ROOT, "bp")
what = sys.argv[1]; CODES = sys.argv[2:] or "app cyt gpp mcf mpf mpp mtx pra prb spp tpp vip vpa vpb xpp".split()
for c in CODES:
    n = json.load(open(os.path.join(ROOT, "site", "data", c, "meta.json"), encoding="utf-8"))["n_rows"]
    log = open(os.path.join(BP, c, "work", what + ".log"), "w"); ok = True
    env = dict(os.environ, CRY_WORK=os.path.join(BP, c, "work"), CRY_PACK=c, PYTHONIOENCODING="utf-8")

    def run(*a):
        return subprocess.run([sys.executable, os.path.join(SC, a[0])] + list(a[1:]), env=env, stdout=log, stderr=subprocess.STDOUT).returncode == 0
    if what == "gc":
        env["CRY_WORK"] = os.path.join(BP, c, "work")
        ok = run("18a_gc_targets.py")
        d = os.path.join(ROOT, "work", c); os.makedirs(d, exist_ok=True)
        if ok:
            shutil.copyfile(os.path.join(BP, c, "work", "cry", "gc_targets.json"), os.path.join(d, "gc_targets.json"))
            ok = run("18_gc_ncbi.py", c) and run("18b_gc_syn.py", c)
    elif n >= 4:
        ok = run("20_trees.py", "threads=3", "parallel=2")
    else:
        print(c, "has", n, "rows: no tree"); continue
    print(what, c, n, "rows", "ok" if ok else "FAILED (see %s)" % log.name, flush=True)
