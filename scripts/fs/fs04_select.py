"""Merge the local (PDB, Swiss-Prot) and web (AFDB50) Foldseek hits and rank homolog candidates per tab.   Run: py -I fs04_select.py
Full-length hit: prob >= 0.9, query and target coverage >= 0.6.  Domain hit: prob >= 0.9, domain coverage >= 0.7.  Targets that are >= ~70 % identical to a BPPRC entry are left out.
->  bp/foldseek/candidates.json  {tab: [ranked, diverse candidates]}  (the fetch step takes the first 30 that have a model)"""
import os, sys, json, gzip, glob, re, subprocess, collections
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); FS = os.path.join(ROOT, "bp", "foldseek"); DATA = os.path.join(ROOT, "site", "data")
sys.path.insert(0, SC)
from cry_common import wsl

Q = json.load(open(os.path.join(FS, "queries.json")))
QNAME = {r: q for r, q in Q.items()}
hits = {}                                       # key -> {"full": best, "dom": {tab: best}, ...}


def norm(db, name):
    """(key, source, ident of the entry)"""
    t = name.split()[0]
    if db == "pdb":
        m = re.match(r"(\w{4})-assembly\d+_(.+?)(-\d+)?$", t) or re.match(r"(\w{4})[-_](.+?)()$", t)
        if not m: return None
        return "pdb:%s_%s" % (m.group(1), m.group(2)), "PDB", t
    m = re.match(r"AF-([A-Z0-9]+)-F\d+-model", t)
    return ("up:%s" % m.group(1), "Swiss-Prot" if db == "sp" else "AFDB50", t) if m else None


def add(db, query, target, desc, taxid, taxon, fident, qcov, tcov, tlen, prob, ev, bits, tm, seq=None):
    k = norm(db, target)
    if not k: return
    key, source, tname = k
    rid, _, mod = query.partition("__"); tab = Q[rid]["pack"]
    h = hits.get(key)
    if h is None:
        h = hits[key] = {"key": key, "source": source, "target": tname, "desc": desc, "taxid": taxid, "taxon": taxon, "tlen": tlen, "full": {}, "dom": {}, "maxid": 0.0, "seq": None}
    if source == "Swiss-Prot": h["source"], h["target"] = source, tname
    if desc and (not h["desc"] or h["desc"].startswith("AF-")): h["desc"] = desc
    if seq: h["seq"] = seq
    if fident >= 0.7 and tcov >= 0.5: h["maxid"] = max(h["maxid"], fident)
    rec = {"q": rid, "mod": mod, "fident": round(fident, 3), "qcov": round(qcov, 3), "tcov": round(tcov, 3), "prob": round(prob, 3), "evalue": ev, "bits": bits, "tm": tm}
    if not mod:
        if prob >= 0.9 and qcov >= 0.6 and tcov >= 0.6 and (tab not in h["full"] or bits > h["full"][tab]["bits"]): h["full"][tab] = rec
    elif prob >= 0.9 and qcov >= 0.7:
        if tab not in h["dom"] or bits > h["dom"][tab]["bits"]: h["dom"][tab] = rec


for db in ("pdb", "sp"):
    for kind in ("full", "dom"):
        with open(os.path.join(FS, "%s_%s.tsv" % (db, kind)), encoding="utf-8", errors="replace") as f:
            for line in f:
                x = line.rstrip("\n").split("\t")
                if len(x) < 20: continue
                head = x[19].split(" ", 1); desc = head[1] if len(head) > 1 else ""
                if desc.startswith("AF-"): desc = ""
                add(db, x[0], x[1], desc, x[17], x[18], float(x[2]), float(x[13]), float(x[14]), int(x[9]), float(x[12]), float(x[10]), float(x[11]), float(x[15]))
print("local targets", len(hits), flush=True)
for p in glob.glob(os.path.join(FS, "web", "*.json.gz")):
    d = json.load(gzip.open(p, "rt", encoding="utf-8"))
    for h in d["hits"]:
        name = h["target"].split(" ", 1); ql, tl = h["qLen"], h["dbLen"]
        add("afdb50", d["query"], name[0], name[1] if len(name) > 1 else "", h.get("taxId"), h.get("taxName", ""), h["seqId"] / 100.0,
            (abs(h["qEndPos"] - h["qStartPos"]) + 1) / ql, (abs(h["dbEndPos"] - h["dbStartPos"]) + 1) / tl, tl, h["prob"], h["eval"], h["score"], None, h.get("tSeq"))
hits = {k: h for k, h in hits.items() if (h["full"] or h["dom"]) and h["maxid"] < 0.7 and 60 <= h["tlen"] <= 2500}
print("targets passing the thresholds", len(hits), flush=True)

# sequences of the local targets, from the Foldseek databases
need = {db: {h["target"]: k for k, h in hits.items() if not h["seq"] and h["source"] == s} for db, s in (("pdb", "PDB"), ("sp", "Swiss-Prot"))}
for db, path in (("pdb", "$HOME/fsdb/pdb/pdb"), ("sp", "$HOME/fsdb/sp/alphafold_swissprot")):
    if not need[db]: continue
    ids = os.path.join(FS, "need_%s.txt" % db); out = os.path.join(FS, "need_%s.fasta" % db)
    open(ids, "w", newline="\n").write("".join(t + "\n" for t in need[db]))
    sh = os.path.join(FS, "seqs.sh")
    open(sh, "w", newline="\n").write('set -e\nmkdir -p ~/fsq\n[ -s ~/fsq/%s.all.fasta ] || $HOME/tools/fsdl/foldseek/bin/foldseek convert2fasta %s ~/fsq/%s.all.fasta >/dev/null\n'
                                      'awk \'NR==FNR{w[$1]=1;next} /^>/{n=substr($1,2);p=(n in w)} p\' "%s" ~/fsq/%s.all.fasta > "%s"\n' % (db, path, db, wsl(ids), db, wsl(out)))
    subprocess.run(["wsl", "-e", "bash", wsl(sh)], check=True)
    cur = None
    for line in open(out, encoding="utf-8", errors="replace"):
        if line.startswith(">"):
            cur = need[db].get(line[1:].split()[0]);
            if cur: hits[cur]["seq"] = ""
        elif cur: hits[cur]["seq"] += line.strip()
    print(db, "sequences", sum(1 for k in need[db].values() if hits[k]["seq"]), "of", len(need[db]), flush=True)

K = 5
kmers = lambda s: {s[i:i + K] for i in range(len(s) - K + 1)}
rows = json.load(open(os.path.join(DATA, "all", "aln_structural.json")))["seqs"]
bp_index = collections.defaultdict(set)
for rid, s in rows.items():
    if rid.startswith("H"): continue
    for w in kmers(s.replace("-", "")): bp_index[w].add(rid)


def near_bpprc(s):
    ks = kmers(s); c = collections.Counter()
    for w in ks:
        for r in bp_index.get(w, ()): c[r] += 1
    return bool(c) and c.most_common(1)[0][1] / max(1, len(ks)) > 0.17


def contain(a, b): return len(a & b) / max(1, min(len(a), len(b)))


VAGUE = re.compile(r"uncharacteri[sz]ed|hypothetical|predicted protein|unnamed|^$", re.I)
out = {}
for tab in sorted({q["pack"] for q in Q.values()}):
    pool = []
    for h in hits.values():
        if not h["seq"]: continue
        # a target belongs to the tab of its best hit: full-length hits before domain hits
        kind = "full" if h["full"] else "dom"
        best = max(h[kind], key=lambda t: h[kind][t]["bits"])
        if best != tab: continue
        rec = h[kind][tab]
        pool.append((h, kind, rec))
    pool.sort(key=lambda x: (-x[2]["prob"], -x[2]["bits"]))
    picked, sets = [], []
    used_q = collections.Counter()

    def take(filt, quota):
        """round robin over the query entries so that one subfamily does not fill the tab"""
        got = 0
        groups = collections.OrderedDict()
        for x in pool:
            if filt(x): groups.setdefault((x[2]["q"], x[2]["mod"]), []).append(x)
        order = sorted(groups, key=lambda g: (used_q[g[0]], -groups[g][0][2]["bits"]))
        pos = {g: 0 for g in order}
        while got < quota:
            moved = False
            for g in order:
                v = groups[g]
                while pos[g] < len(v):
                    h, kind, rec = v[pos[g]]; pos[g] += 1
                    if any(p["key"] == h["key"] for p in picked): continue
                    ks = kmers(h["seq"])
                    if any(contain(ks, s) > 0.06 for s in sets): continue
                    if near_bpprc(h["seq"]): continue
                    picked.append({"key": h["key"], "source": h["source"], "target": h["target"], "desc": h["desc"], "taxon": h["taxon"], "taxid": h["taxid"], "tlen": h["tlen"], "level": kind, "hit": rec,
                                   "full_tabs": sorted(h["full"]), "dom_tabs": sorted(h["dom"]), "seq": h["seq"]})
                    sets.append(ks); used_q[g[0]] += 1; got += 1; moved = True
                    break
                if got >= quota: break
            if not moved: break
        return got

    named = lambda x: not VAGUE.search(x[0]["desc"] or "")
    take(lambda x: x[1] == "full" and x[0]["source"] == "PDB", 6)
    take(lambda x: x[1] == "full" and x[0]["source"] == "Swiss-Prot", 5)
    take(lambda x: x[1] == "full" and x[0]["source"] == "AFDB50" and named(x), 6)
    take(lambda x: x[1] == "full" and x[0]["source"] == "AFDB50", 5)
    take(lambda x: x[1] == "dom" and x[0]["source"] != "AFDB50" and named(x), 5)
    take(lambda x: x[1] == "dom" and x[0]["source"] == "AFDB50", 3)
    core = len(picked)
    take(lambda x: x[1] == "full", 30)
    take(lambda x: x[1] == "dom", 30)
    out[tab] = picked[:48]                      # spares for targets without a downloadable model
    print(tab, "pool", len(pool), "full", sum(1 for x in pool if x[1] == "full"), "picked", len(picked), "| core", core,
          dict(collections.Counter((p["source"], p["level"]) for p in picked[:30])), flush=True)
json.dump(out, open(os.path.join(FS, "candidates.json"), "w"), indent=1)
