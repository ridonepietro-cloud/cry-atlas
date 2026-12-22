"""Build the pack of every non-Cry class (site/data/<code>/) with the shared cry_pack.build() (adaptation of 19_build_cry.py).  Run: py -I bp05_build.py [codes...]"""
import os, sys, re, json, time, collections
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); BP = os.path.join(ROOT, "bp")
os.environ.setdefault("CRY_BUNDLE_ROWS", "24")
sys.path.insert(0, SC)
import cry_core as CC
import cry_pack as CP
CLASSES = {"app": ("App", "predominantly alpha-helical pesticidal proteins (former Cry6 and others)"), "cyt": ("Cyt", "Cyt toxins"), "gpp": ("Gpp", "aegerolysin-like proteins (former Cry34)"),
           "mcf": ("Mcf", "Mcf-like (makes caterpillars floppy) toxins"), "mpf": ("Mpf", "membrane attack complex / perforin family"), "mpp": ("Mpp", "ETX / MTX2-type beta pore-forming proteins"),
           "mtx": ("Mtx", "Mtx1-like proteins"), "pra": ("Pra", "Photorhabdus insect-related toxin A component"), "prb": ("Prb", "Photorhabdus insect-related toxin B component"),
           "spp": ("Spp", "sphaericolysin-like proteins"), "tpp": ("Tpp", "Toxin_10 (Bin) family"), "vip": ("Vip", "Vip3 proteins"), "vpa": ("Vpa", "Vip2-type ADP-ribosyltransferase component"),
           "vpb": ("Vpb", "binding component of the Vip1/Vip2 and Vip4 toxins"), "xpp": ("Xpp", "holding class: homology groups not yet assigned")}
PAL = ["#d64045", "#3b7cbd", "#2f8a57", "#d49a14", "#8a5cc4", "#1f9d8f", "#c2495f", "#8a94a0", "#b0793a"]


def modules_for(gapped, resmod, NAMES):
    W = len(next(iter(gapped.values()))); K = len(NAMES); votes = [[0] * K for _ in range(W + 1)]
    for rid, g in gapped.items():
        for c, m in zip(CC.col_index(g), resmod[rid]): votes[c][m] += 1
    NEG = -10 ** 9; best = [[NEG] * K for _ in range(W + 1)]; back = [[0] * K for _ in range(W + 1)]
    best[0] = [0] * K
    for c in range(1, W + 1):
        run = (NEG, 0)
        for s in range(K):
            run = max(run, (best[c - 1][s], s)); best[c][s] = run[0] + votes[c][s]; back[c][s] = run[1]
    s = max(range(K), key=lambda t: best[W][t]); path = [0] * (W + 1)
    for c in range(W, 0, -1): path[c] = s; s = back[c][s]
    mods = []
    for c in range(1, W + 1):
        if mods and mods[-1][0] == path[c]: mods[-1][2] = c
        else: mods.append([path[c], c, c])
    return [(NAMES[k], a, b) for k, a, b in mods]


def short_species(sp):
    p = sp.split()
    if not p: return ""
    return (p[0][0] + ". " if len(p[0]) > 1 and len(p) > 1 else p[0] + " ") + " ".join(p[1:2])


for c in (sys.argv[1:] or list(CLASSES)):
    code, desc = CLASSES[c]; w = os.path.join(BP, c, "work")
    rows = json.load(open(os.path.join(w, "rows.json")))
    seg = dict(CC.read_fasta(os.path.join(w, "aln", "seqseg.fa"))); segm = json.load(open(os.path.join(w, "aln", "seqseg_modules.json")))["modules"]; NAMES = [m[0] for m in segm]
    col2mod = {x: NAMES.index(n) for n, a, b in segm for x in range(a, b + 1)}
    resmod = {r["id"]: [col2mod[x] for x in CC.col_index(seg[r["id"]])] for r in rows}
    frames = []; sp = os.path.join(w, "aln", "structseg.fa")
    n_struct = sum(1 for r in rows if any(m["kind"] == "AF2" and "donor" not in m for m in r["models"]))
    if os.path.exists(sp) and n_struct >= 2:
        frames.append({"id": "struct", "label": "Structure-based: FoldMason of the AlphaFold DB models of each module, the entries without an exact model added with MAFFT --add, segments joined", "kind": "structure", "short": "Structure-based", "gapped": dict(CC.read_fasta(sp))})
        modules = [tuple(m) for m in json.load(open(os.path.join(w, "aln", "structseg_modules.json")))["modules"]]
        frames.append({"id": "seq", "label": "Sequence-based: MAFFT L-INS-i of every module separately, joined", "kind": "sequence", "short": "Sequence-based", "gapped": seg})
    else:
        frames.append({"id": "struct", "label": "Sequence-based: MAFFT L-INS-i of every module separately, joined (fewer than two AlphaFold DB models: no structure-based frame)", "kind": "sequence", "short": "Sequence-based", "gapped": seg})
        modules = [tuple(m) for m in segm]
    if len({r["family"] for r in rows}) == 1:                          # one primary rank only (Vip3, Gpp34, Spp1 ...): colour by the secondary rank
        for r in rows:
            m = re.match(r"[A-Za-z]{3}\d+[A-Z]", r["name"]); r["family"] = m.group(0) if m else r["family"]
    fam = collections.Counter(r["family"] for r in rows); top = [f for f, _ in fam.most_common(7 if len(fam) > 8 else 8)]
    for r in rows:
        r["class"] = r["family"] if r["family"] in top else "other ranks"
        r["gene"] = r["name"][0].lower() + r["name"][1:]; r["acc"] = r["accessions"][0][1]
        sps = short_species(r["species"]); more = " +%d" % (len(r["names"]) - 1) if len(r["names"]) > 1 else ""
        r["label"] = "%s%s · %s" % (r["name"], more, sps) if sps else r["name"] + more
        r["header"] = "%s | %s | %s" % (r["name"], r["acc"], r["species"] or "unknown source")
        info = ["BPPRC %s entry%s: %s" % (code, "" if len(r["names"]) == 1 else " (%d names, identical sequence)" % len(r["names"]), ", ".join(r["names"]))]
        if r["old_names"] or r["other_names"]: info.append("Other names: " + ", ".join(r["old_names"] + r["other_names"]))
        info.append("BPPRC year %s" % (r["year"] or "n/a"))
        if r["species"]: info.append("Source: %s%s%s" % (r["species"], "; strain " + ", ".join(r["strains"][:3]) if r["strains"] else "", "; plasmid " + ", ".join(r["plasmids"][:2]) if r["plasmids"] else ""))
        if r.get("uniprot"): info.append("UniProt: " + ", ".join(r["uniprot"][:4]))
        r["info"] = info + r["info"]
        r["extra"] = {"names": r["names"], "family": r["family"], "year": r["year"], "holotype": False, "target": [], "nontarget": []}

    def a_era(r):
        y = r["year"]; return "n/a" if not y else "to 1995" if y <= 1995 else "1996-2005" if y <= 2005 else "2006-2015" if y <= 2015 else "2016 or later"

    def a_source(r):
        p = r["species"].split()
        return " ".join(p[:2]) if p else "unknown"

    def a_model(r):
        ms = r["models"]
        if not ms: return "no model"
        if any("donor" in m for m in ms): return "model of a near-identical entry"
        exp = any(m["kind"] == "experimental" for m in ms); af = any(m["kind"] == "AF2" for m in ms)
        return "PDB + AlphaFold DB" if exp and af else "PDB only" if exp else "AlphaFold DB"
    attrs_def = []
    for key, label, short, text, fn in [("host", "Source organism (GenPept)", "Source", "Organism of the GenPept record", a_source), ("era", "Year of the BPPRC entry", "Year", "Year given by BPPRC", a_era),
                                        ("model", "Structure model", "Model", "Source of the models of the entry", a_model)]:
        cnt = collections.Counter(fn(r) for r in rows); vals = [v for v, _ in cnt.most_common()]
        for r in rows: r.setdefault("attrs", {})[key] = fn(r)
        col = {v: "#b9bec4" if v in ("n/a", "unknown", "no model") else PAL[min(i, len(PAL) - 1)] for i, v in enumerate(vals)}
        attrs_def.append({"key": key, "label": label, "short": short, "text": text, "values": [{"id": v, "label": v, "colour": col[v], "n": cnt[v]} for v in vals]})
    features = {"attrs": attrs_def, "arch": [], "arch_sub": [], "sgroups": [], "note": "attributes of the rows for the 'Colour entries by' bar"}
    order = [i for i, _ in CC.read_fasta(os.path.join(w, "aln", "seq.fa"))]
    ref = next((r for r in rows if any(m["kind"] == "AF2" and "donor" not in m for m in r["models"])), rows[0])["id"]
    spec = {"pack": c, "system": "cry", "title": "%s: %s (BPPRC database)" % (code, desc), "build": "%s pack built %s from the BPPRC %s class (bpprc-db.org); AlphaFold DB models + PDB entries; RING 4.0; modules = Pfam domains" % (code, time.strftime("%Y-%m-%d"), code),
            "seg": code + " protein", "frames": frames, "order": order, "rows": rows, "modules": modules, "ref_row": ref, "default": {"auto": True, "row": ref, "why": "first entry with a model"},
            "node_text": "NODE (adapted rule of the packages): a column is a strict NODE when the contacts that join two modules (domains) at that column, over all models of the pack, have >= 2 interaction types, one not VDW, and are seen in >= %d models. Modules are the Pfam domains of the entries; a class with a single domain has no NODE columns." % CP.NODE_MIN,
            "node_short": "yes (contact with another domain at a strict NODE column)", "order_basis": "guide-tree order of the full-length alignment (MAFFT --reorder); the ML tree order is used when the Trees view is on", "order_short": "tree",
            "inputs": {"bpprc": "bpprc-db.org %s class (category_download %s)" % (code, time.strftime("%Y-%m-%d")), "structures": "AlphaFold DB (exact-sequence models), RCSB PDB entries >= 97 % identical to a row", "contacts": "RING 4.0", "modules": "Pfam via the InterPro API"},
            "cry": {"modules": [m[0] for m in modules], "n_names": sum(len(r["names"]) for r in rows), "features": {"file": "features.json"}}, "features": features}
    print("====", c, "rows", len(rows), "frames", [(f["id"], len(next(iter(f["gapped"].values())))) for f in frames], "modules", modules, flush=True)
    CP.build(spec)
