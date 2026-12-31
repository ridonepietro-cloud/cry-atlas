"""Foldseek queries from the structures in the class packs -> bp/foldseek/queries.tar (full/<row>.pdb and dom/<row>__<module>.pdb) + queries.json
A module query is the residues of one module of the row that its model covers (>= MIN_DOM residues).   Run: py -I fs01_queries.py"""
import os, sys, json, glob, base64, tarfile, io, collections
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC)
sys.path.insert(0, SC)
import cry_core as CC
CODES = "cry app cyt gpp mcf mpf mpp mtx pra prb spp tpp vip vpa vpb xpp".split()
MIN_DOM = 50
OUT = os.path.join(ROOT, "bp", "foldseek"); os.makedirs(OUT, exist_ok=True)
AA1 = {v: k for k, v in CC.AA3.items() if k in "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()}


def pdb(res):
    n, out = 0, []
    for k, (aa, atoms, bf) in enumerate(res, 1):
        for name, (x, y, z) in atoms.items():
            n += 1
            out.append("ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00%6.2f\n" % (n % 100000, name if len(name) == 4 else " " + name, AA1.get(aa, "UNK"), k, x, y, z, bf))
    return "".join(out).encode()


tar = tarfile.open(os.path.join(OUT, "queries.tar"), "w"); index = {}; count = collections.Counter()


def add(path, data):
    ti = tarfile.TarInfo(path); ti.size = len(data); tar.addfile(ti, io.BytesIO(data))


for c in CODES:
    D = os.path.join(ROOT, "site", "data", c); load = lambda f: json.load(open(os.path.join(D, f), encoding="utf-8"))
    meta, res = load("meta.json"), load("residues.json"); bun = {}
    for f in glob.glob(os.path.join(D, "bundle_*.json")):
        bun.update(json.load(open(f)))
    for r in load("rows.json"):
        recs = bun.get(r["id"], {}).get("A")
        if not recs:
            continue
        rep = res[r["id"]]["A"].get("rep"); rec = next((x for x in recs if x["chain"] == rep), recs[0])
        atoms = CC.dec_chain(rec["seq"], rec); bfac = list(base64.b64decode(rec["b"]))
        mod = base64.b64decode(res[r["id"]]["A"]["mod"])
        idx = {}
        for p, i, n in rec["ix"]:
            for k in range(n):
                idx[p + k] = i + k
        full = [(aa, atoms[p], bfac[p]) for p, aa in enumerate(rec["seq"]) if "CA" in atoms[p]]
        add("full/%s.pdb" % r["id"], pdb(full)); count["full"] += 1
        parts = collections.defaultdict(list)
        for p, aa in enumerate(rec["seq"]):
            if p in idx and "CA" in atoms[p]:
                parts[mod[idx[p]]].append((aa, atoms[p], bfac[p], idx[p]))
        mods = {}
        for m, part in parts.items():
            if len(part) >= MIN_DOM:
                add("dom/%s__%d.pdb" % (r["id"], m), pdb([x[:3] for x in part])); count["dom"] += 1
                mods[m] = {"name": meta["module_ids"].get(str(m), str(m)), "n": len(part), "first": part[0][3] + 1, "last": part[-1][3] + 1}
        index[r["id"]] = {"pack": c, "len": len(full), "mods": mods}
tar.close()
json.dump(index, open(os.path.join(OUT, "queries.json"), "w"), separators=(",", ":"))
print(dict(count))
