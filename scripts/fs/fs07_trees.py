"""Rebuild the trees of every tab with the homolog rows (20_trees.py).   Run: py -I fs07_trees.py [codes...]"""
import os, sys, subprocess, time
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); BP = os.path.join(ROOT, "bp")
CODES = sys.argv[1:] or "app cyt gpp mcf mpf mpp mtx pra prb spp tpp vip vpa vpb xpp cry all".split()
for c in CODES:
    work = os.path.join(ROOT, "work") if c == "cry" else os.path.join(BP, "combined" if c == "all" else c, "work")
    env = dict(os.environ, CRY_PACK=c, CRY_WORK=work, PYTHONIOENCODING="utf-8")
    par = ["threads=8", "parallel=1"] if c == "all" else ["threads=4", "parallel=2"] if c == "cry" else ["threads=2", "parallel=4"]
    t0 = time.time(); log = os.path.join(BP, "foldseek", "trees_%s.log" % c)
    ok = subprocess.run([sys.executable, "-I", os.path.join(SC, "20_trees.py")] + par, env=env, stdout=open(log, "w"), stderr=subprocess.STDOUT).returncode == 0
    print(c, "ok" if ok else "FAILED (see %s)" % log, "%.0f min" % ((time.time() - t0) / 60), flush=True)
