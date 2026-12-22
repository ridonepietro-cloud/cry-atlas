"""'All' tab: pack site/data/all/ of every entry of every class tab, on the merged alignment of bp08.  One module (the classes share no domain scheme); the NODE marks of each entry are
the ones computed within its class.  Also merges the genome maps (gc.json); run 18b_gc_syn.py all afterwards.   Run: py -I bp09_all_pack.py"""
import os, sys, json, time, collections, base64, struct, glob
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); BP = os.path.join(ROOT, "bp"); DATA = os.path.join(ROOT, "site", "data")
os.environ["CRY_BUNDLE_ROWS"] = "24"
sys.path.insert(0, SC)
import cry_core as CC
import cry_pack as CP
CODES = "cry app cyt gpp mcf mpf mpp mtx pra prb spp tpp vip vpa vpb xpp".split()
PAL = ["#d64045", "#3b7cbd", "#2f8a57", "#d49a14", "#8a5cc4", "#1f9d8f", "#c2495f", "#8a94a0", "#b0793a"]
load = lambda *p: json.load(open(os.path.join(*p), encoding="utf-8"))

rows, node, gc, order, src = [], {}, None, [], {}
for c in CODES:
    work = os.path.join(ROOT, "work") if c == "cry" else os.path.join(BP, c, "work")
    models = {r["id"]: r["models"] for r in load(work, "rows.json")}
    res = load(DATA, c, "residues.json"); pack = {r["id"]: r for r in load(DATA, c, "rows.json")}
    con = load(DATA, c, "contacts.json"); bun = {}
    for f in glob.glob(os.path.join(DATA, c, "bundle_*.json")): bun.update(load(f))
    g = load(DATA, c, "gc.json")
    if gc is None: gc = dict(g, pack="all", entries={})
    gc["entries"].update(g["entries"])
    for rid in load(DATA, c, "meta.json")["orders"]["tree"]:
        p = pack[rid]
        x = {"id": rid, "label": p["label"], "species": p["species"], "gene": p["gene"], "acc": p["acc"], "header": p["header"], "class": c.capitalize(), "flags": p["flags"], "info": p["info"],
             "extra": p.get("extra", {}), "models": models[rid]}
        x["extra"]["rank"] = p["class"]
        src[rid] = (p, res[rid], con[rid], bun.get(rid) or {})
        x["models"] = []                                   # structures are taken from the class packs (the downloaded model files are temporary)
        x["has"] = p["models"]; rows.append(x); order.append(rid)

frames = []
for name, label, kind, short in (("struct", "Structure-based: the structure-based alignment of every class, merged with MAFFT (--merge); columns are comparable across classes only where the proteins are related", "structure", "Structure-based"),
                                 ("seq", "Sequence-based: the sequence-based alignment of every class, merged with MAFFT (--merge)", "sequence", "Sequence-based")):
    frames.append({"id": name, "label": label, "kind": kind, "short": short, "gapped": dict(CC.read_fasta(os.path.join(BP, "combined", "work", "aln", name + ".fa")))})
for r in rows:
    r["seq"] = frames[0]["gapped"][r["id"]].replace("-", "")
W = len(frames[0]["gapped"][order[0]])


def a_source(r):
    p = r["species"].split(); return " ".join(p[:2]) if p else "unknown"


def a_era(r):
    y = r["extra"].get("year"); return "n/a" if not y else "to 1995" if y <= 1995 else "1996-2005" if y <= 2005 else "2006-2015" if y <= 2015 else "2016 or later"


def a_model(r):
    ms = r["has"]
    if not ms: return "no model"
    if any("donor" in m for m in ms): return "model of a near-identical entry"
    exp = any(m["kind"] == "experimental" for m in ms); af = any(m["kind"] == "AF2" for m in ms)
    return "PDB + AlphaFold DB" if exp and af else "PDB only" if exp else "AlphaFold DB"


attrs = []
for key, label, short, text, fn in [("host", "Source organism", "Source", "Organism of the database record", a_source), ("era", "Year of the BPPRC entry", "Year", "Year given by BPPRC", a_era),
                                    ("model", "Structure model", "Model", "Source of the models of the entry", a_model)]:
    cnt = collections.Counter(fn(r) for r in rows); vals = [v for v, _ in cnt.most_common()]
    for r in rows: r.setdefault("attrs", {})[key] = fn(r)
    col = {v: "#b9bec4" if v in ("n/a", "unknown", "no model") else PAL[min(i, len(PAL) - 1)] for i, v in enumerate(vals)}
    attrs.append({"key": key, "label": label, "short": short, "text": text, "values": [{"id": v, "label": v, "colour": col[v], "n": cnt[v]} for v in vals]})
features = {"attrs": attrs, "arch": [], "arch_sub": [], "sgroups": [], "note": "attributes of the rows for the 'Colour entries by' bar"}
ref = load(DATA, "cry", "meta.json")["default"]["row"]                # the entry the Cry tab opens on (it has a structure)
spec = {"pack": "all", "system": "cry", "title": "All BPPRC classes", "build": "All-classes pack built %s from the 16 class packs; class alignments merged with MAFFT; AlphaFold DB models + PDB entries; RING 4.0" % time.strftime("%Y-%m-%d"),
        "seg": "pesticidal protein", "frames": frames, "order": order, "rows": rows, "modules": [("Protein", 1, W)], "ref_row": ref, "default": {"auto": True, "row": ref, "why": "the default entry of the Cry tab"},
        "node_text": "NODE marks are those computed within each class tab (contacts joining two Pfam domains); no rule is applied across classes, which share no domain scheme.",
        "node_short": "yes (as in the class tab)", "order_basis": "class by class, each in the order of its own tab", "order_short": "class",
        "inputs": {"packs": "the 16 class packs", "alignment": "MAFFT --merge of the class alignments"},
        "cry": {"modules": ["Protein"], "n_names": sum(len(r["extra"].get("names", [1])) for r in rows), "features": {"file": "features.json"}}, "features": features}
os.makedirs(os.path.join(DATA, "all"), exist_ok=True)
json.dump(gc, open(os.path.join(DATA, "all", "gc.json"), "w", encoding="utf-8"), separators=(",", ":"))
CP.build(spec)

# per-entry structure data, contacts and NODE marks of the class tabs; contacts carry no domain-pair network here
def no_net(b):
    a = bytearray(base64.b64decode(b)) if b else bytearray()
    rec = struct.calcsize("<HHBBBBBH"); assert len(a) % rec == 0
    for k in range(0, len(a), rec): a[k + 8] = 0
    return base64.b64encode(bytes(a)).decode()


def dump(name, obj): json.dump(obj, open(os.path.join(DATA, "all", name), "w", encoding="utf-8"), separators=(",", ":"))
res, con, bundles = {}, {}, {}
out = load(DATA, "all", "rows.json")
for r in out:
    p, a, c, b = src[r["id"]]
    a["A"]["mod"] = base64.b64encode(bytes([1]) * a["A"]["n"]).decode(); res[r["id"]] = a; con[r["id"]] = no_net(c)
    for m in b.get("alt", {}).values(): m["con"] = no_net(m["con"])
    bundles[r["id"]] = b
    for k in ("pdb", "source", "struct", "chainsA", "models", "n_contacts"): r[k] = p[k]
    r["n_labelled"] = 0
    r["info"] = list(dict.fromkeys(p["info"])); r["flags"] = list(dict.fromkeys(p["flags"]))
for k in range(0, len(order), 24):
    g = order[k:k + 24]; name = "bundle_%03d.json" % (k // 24)
    if any(bundles[i] for i in g):
        dump(name, {i: bundles[i] for i in g})
        for r in out:
            if r["id"] in g: r["bundle"] = name if bundles[r["id"]] else None
dump("rows.json", out); dump("residues.json", res); dump("contacts.json", con)
print("rows", len(out), "with structure", sum(1 for r in out if r["bundle"]), "NODE rows", sum(1 for v in res.values() if v["A"]["node"]), "genome maps", sum(1 for v in gc["entries"].values() if v.get("loci")))
