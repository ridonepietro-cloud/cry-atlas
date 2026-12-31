"""Add every strong module-level hit to the selection (user's choice, 2026-12-31): domain query, identity >= 40 %, Foldseek prob >= 0.99,
E <= 1e-5, domain coverage >= 0.8, not ~70 % identical to a BPPRC entry, identical sequences once.   Run: py -I fs05b_modules.py
Starts from bp/foldseek/selected_30.json (the first selection, copied on the first run), so it can be run again.  Writes selected.json."""
import os, sys, re, json, shutil, collections
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); FS = os.path.join(ROOT, "bp", "foldseek")
SEL, BASE = os.path.join(FS, "selected.json"), os.path.join(FS, "selected_30.json")
if not os.path.exists(BASE): shutil.copyfile(SEL, BASE)

# hits and their sequences: the first part of fs04 (merging), and the download helpers of fs05
g = {"__file__": os.path.join(HERE, "fs04_select.py"), "__name__": "fs04"}
exec(open(g["__file__"], encoding="utf-8").read().split("\nK = 5\n")[0], g)
f = {"__file__": os.path.join(HERE, "fs05_fetch.py"), "__name__": "fs05"}
exec(open(f["__file__"], encoding="utf-8").read().split("\ncand = json.load")[0], f)
hits, one, missing, MISS = g["hits"], f["one"], f["missing"], f["MISS"]

K = 5
kmers = lambda s: {s[i:i + K] for i in range(len(s) - K + 1)}
# BPPRC sequences from the packs as they were before the homologs (plain gaps, not run-length encoded)
rows = json.load(open(os.path.join(FS, "data_before", "all", "aln_structural.json")))["seqs"]
index = collections.defaultdict(set)
for rid, s in rows.items():
    for w in kmers(s.replace("-", "")): index[w].add(rid)


def near_bpprc(s):
    ks = kmers(s); c = collections.Counter()
    for w in ks:
        for r in index.get(w, ()): c[r] += 1
    return bool(c) and c.most_common(1)[0][1] / max(1, len(ks)) > 0.17


selected = json.load(open(BASE))
keys = {h["key"] for v in selected.values() for h in v}
seqs = {h["seq"] for v in selected.values() for h in v}
n = sum(len(v) for v in selected.values())
cand = []
for k, h in hits.items():
    ok = {t: r for t, r in h["dom"].items() if r["fident"] >= 0.4 and r["prob"] >= 0.99 and r["evalue"] <= 1e-5 and r["qcov"] >= 0.8}
    if not ok or k in keys or not h["seq"] or near_bpprc(h["seq"]): continue
    tab = max(ok, key=lambda t: ok[t]["bits"])
    cand.append((tab, -ok[tab]["bits"], k, h, ok[tab]))
print("candidates", len(cand), flush=True)

why, added = collections.Counter(), collections.Counter()
for tab, _, key, h, rec in sorted(cand, key=lambda x: x[:3]):
    c = {"key": key, "desc": h["desc"], "taxon": h["taxon"]}
    try: r = one(c)
    except Exception as e: r = "error: %s" % str(e)[:80]
    if isinstance(r, str): why[r] += 1; continue
    if r["seq"] in seqs: why["same sequence"] += 1; continue
    if not 60 <= len(r["seq"]) <= 2500: why["length"] += 1; continue
    if near_bpprc(r["seq"]): why["near BPPRC"] += 1; continue
    seqs.add(r["seq"]); n += 1; added[tab] += 1
    r.update({"id": "H%03d" % n, "key": key, "source": h["source"], "level": "dom", "also_full": tab in h["full"], "hit": rec, "taxid": h["taxid"]})
    selected.setdefault(tab, []).append(r)
    if sum(added.values()) % 50 == 0: print("fetched", sum(added.values()), flush=True)
json.dump(selected, open(SEL, "w"), indent=1)
json.dump(missing, open(MISS, "w"))
M = os.path.join(FS, "models")
print("added", sum(added.values()), dict(sorted(added.items())), "| skipped", dict(why))
print("homologs", n, "| model files", len(os.listdir(M)), "%.0f MB" % (sum(os.path.getsize(os.path.join(M, x)) for x in os.listdir(M)) / 1e6))
