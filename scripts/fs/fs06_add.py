"""Add the Foldseek homologs (bp/foldseek/selected.json) as rows of class 'Homolog' to every class pack and to 'All'.
The BPPRC rows keep their alignment to each other (MAFFT --add); column numbers in meta / colpairs / ancestor files are moved with the inserted gap columns.
Reads the packs from bp/foldseek/data_before/ (copy of site/data made on the first run) and writes site/data/, so it can be run again.   Run: py -I fs06_add.py"""
import os, sys, json, glob, shutil, subprocess, base64, struct, collections, tempfile
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); FS = os.path.join(ROOT, "bp", "foldseek"); DATA = os.path.join(ROOT, "site", "data")
BEFORE = os.path.join(FS, "data_before"); ALN = os.path.join(FS, "aln"); RING = os.path.join(tempfile.gettempdir(), "cry_raw", "fs_ring")
sys.path.insert(0, SC)
import cry_core as CC
import cry_pack as CP
from cry_core import TYPES, SUBS, col_index, b64, pack_contacts, chain_records, runs_of
from cry_common import wsl, read_fasta
CODES = "cry app cyt gpp mcf mpf mpp mtx pra prb spp tpp vip vpa vpb xpp".split()
REC = struct.calcsize("<HHBBBBBH")
SEL = json.load(open(os.path.join(FS, "selected.json")))
if not os.path.exists(BEFORE):
    shutil.copytree(DATA, BEFORE)
load = lambda *p: json.load(open(os.path.join(*p), encoding="utf-8"))


def restore(tab):
    """the pack of a tab as it was before (files are overwritten / removed one by one: OneDrive does not let the folder itself be removed)"""
    d = os.path.join(DATA, tab); b = os.path.join(BEFORE, tab); os.makedirs(d, exist_ok=True)
    for f in os.listdir(d):
        if not os.path.exists(os.path.join(b, f)): os.remove(os.path.join(d, f))
    for f in os.listdir(b): shutil.copyfile(os.path.join(b, f), os.path.join(d, f))


def dump(tab, name, obj): json.dump(obj, open(os.path.join(DATA, tab, name), "w", encoding="utf-8"), separators=(",", ":"))


# ---- 1. RING contacts of every homolog model ----
os.makedirs(RING, exist_ok=True); os.makedirs(ALN, exist_ok=True)
files = sorted({h["model"]["struct"] for v in SEL.values() for h in v})
edge = lambda f: os.path.join(RING, os.path.basename(f) + "_ringEdges")
todo = [f for f in files if not os.path.exists(edge(f))]
if todo:
    lst = os.path.join(ALN, "ring_todo.txt"); sh = os.path.join(ALN, "run_ring.sh")
    open(lst, "w", newline="\n").write("\n".join(wsl(f) for f in todo) + "\n")
    open(sh, "w", newline="\n").write('''RING="$HOME/tools/ring_local/out/bin/ring"; H="$HOME/cry_ring"; mkdir -p "$H/in" "$H/out"
run_one() {
  f="$1"; b=$(basename "$f"); cp "$f" "$2/in/$b"; timeout 900 "$3" -i "$2/in/$b" --out_dir "$2/out" > /dev/null 2>&1
  if [ -s "$2/out/${b}_ringEdges" ]; then cp "$2/out/${b}_ringEdges" "$4/"; fi
  rm -f "$2/in/$b" "$2/out/${b}_ringNodes" "$2/out/${b}_ringEdges"
}
export -f run_one
cat "%s" | xargs -P 4 -I{} bash -c 'run_one "$@"' _ {} "$H" "$RING" "%s"
''' % (wsl(lst), wsl(RING)))
    subprocess.run(["wsl", "-e", "bash", wsl(sh)], check=True)
print("RING edge files", sum(1 for f in files if os.path.exists(edge(f))), "of", len(files), flush=True)


# ---- 2. MAFFT --add ----
def add_to(tab, frame, old, new, precise):
    stem = "%s_%s" % (tab, frame)
    p_old, p_new, p_out = (os.path.join(ALN, stem + x) for x in (".old.fa", ".new.fa", ".out.fa"))
    text_old = "".join(">%s\n%s\n" % (i, s) for i, s in old.items()); text_new = "".join(">%s\n%s\n" % (i, s) for i, s in new.items())
    same = os.path.exists(p_out) and os.path.exists(p_old) and open(p_old).read() == text_old and open(p_new).read() == text_new
    if not same:
        open(p_old, "w", newline="\n").write(text_old); open(p_new, "w", newline="\n").write(text_new)
        sh = os.path.join(ALN, stem + ".sh")
        opt = "--localpair --maxiterate 0" if precise else ""
        open(sh, "w", newline="\n").write('export MAFFT_BINARIES=$HOME/tools/mafft-linux64/mafftdir/libexec\ncd "%s"\n$HOME/tools/mafft-linux64/mafftdir/bin/mafft %s --anysymbol --thread 8 --add %s.new.fa %s.old.fa > %s.tmp 2> %s.log && mv %s.tmp %s.out.fa\n'
                                          % (wsl(ALN), opt, stem, stem, stem, stem, stem, stem))
        if os.path.exists(p_out): os.remove(p_out)
        subprocess.run(["wsl", "-e", "bash", wsl(sh)], check=True)
    out = {h.split()[0]: s.upper() for h, s in read_fasta(p_out)}
    for i, s in old.items(): assert out[i].replace("-", "") == s.replace("-", ""), (stem, i)
    for i, s in new.items(): assert out[i].replace("-", "") == s, (stem, i)
    out, colmap, W1 = pack_inserts(old, new, out, stem)
    return out, colmap, W1


def pack_inserts(old, new, out, stem):
    """The BPPRC columns stay as they were.  Residues of homologs that have no BPPRC column (inserts) are packed side by side into shared columns between two BPPRC columns,
    instead of the separate columns MAFFT --add gives every sequence (which made the alignments several times wider).  Residues of different homologs in a packed column are not aligned."""
    W0 = len(next(iter(old.values()))); at = {}                       # MAFFT output position -> old column
    for i, s in old.items():
        for a, b in zip(col_index(s), col_index(out[i])):
            assert at.setdefault(b - 1, a - 1) == a - 1, (stem, "column", a)
    cols, ins = {}, [0] * (W0 + 1)
    after = [W0] * len(next(iter(out.values()))); nxt = W0            # the old column that follows each output position
    for p in range(len(after) - 1, -1, -1):
        if p in at: nxt = at[p]
        after[p] = nxt
    for i in new:
        m, extra = {}, collections.defaultdict(str)
        for p, ch in enumerate(out[i]):
            if ch == "-": continue
            if p in at: m[at[p]] = ch
            else: extra[after[p]] += ch
        cols[i] = (m, extra)
        for k, v in extra.items(): ins[k] = max(ins[k], len(v))
    colmap, pos = [], 0
    for c in range(W0):
        pos += ins[c]; colmap.append(pos); pos += 1
    W1 = pos + ins[W0]; res = {}
    for i, s in old.items():
        res[i] = "".join("-" * ins[c] + s[c] for c in range(W0)) + "-" * ins[W0]
    for i, (m, extra) in cols.items():
        parts = []
        for c in range(W0 + 1):
            x = extra.get(c, "")
            parts.append(x.rjust(ins[c], "-") if c == 0 else x.ljust(ins[c], "-"))
            if c < W0: parts.append(m.get(c, "-"))
        res[i] = "".join(parts)
    for i, s in list(old.items()): assert res[i].replace("-", "") == s.replace("-", "") and len(res[i]) == W1, (stem, i)
    for i, s in new.items(): assert res[i].replace("-", "") == s and len(res[i]) == W1, (stem, i)
    return res, colmap, W1


def short_species(sp):
    p = (sp or "").split()
    if not p: return ""
    return (p[0][0] + ". " if len(p[0]) > 1 and len(p) > 1 else p[0] + " ") + " ".join(p[1:2])


def nice(desc):
    d = (desc or "").strip()
    for p in ("Structure of the ", "Structure of ", "Crystal structure of ", "Cryo-EM structure of ", "The structure of "):
        if d.lower().startswith(p.lower()): d = d[len(p):]; break
    return d or "uncharacterised protein"


new_data = {}                                             # tab -> {hid: (row, residues, contacts, bundle)}
entry_name = {}
for c in CODES:
    for r in load(BEFORE, c, "rows.json"): entry_name[r["id"]] = r["label"].split(" · ")[0]

for tab in CODES:
    hs = SEL.get(tab, [])
    restore(tab)
    if not hs: continue
    meta = load(BEFORE, tab, "meta.json"); rows = load(BEFORE, tab, "rows.json"); res = load(BEFORE, tab, "residues.json"); con = load(BEFORE, tab, "contacts.json")
    n_before = len(rows)
    # NODE columns of the class, as the existing rows show them (before the columns move)
    old_struct = load(BEFORE, tab, meta["frames"][0]["file"])["seqs"]
    strict_old = set()
    for r in rows:
        ci = col_index(old_struct[r["id"]])
        strict_old.update(ci[i] - 1 for i in res[r["id"]]["A"]["node"])
    maps, seqs_new = {}, {}
    for F in meta["frames"]:
        old = load(BEFORE, tab, F["file"])["seqs"]
        out, colmap, W1 = add_to(tab, F["id"], old, {h["id"]: h["seq"] for h in hs}, n_before <= 150)
        dump(tab, F["file"], {"seqs": out}); maps[F["id"]] = (colmap, W1); seqs_new[F["id"]] = out
        F["width"] = F["split"] = W1
    colmap, W = maps["struct"]
    m1 = lambda c: colmap[c - 1] + 1                      # 1-based column of the old structure frame -> new
    # module column ranges: inserted columns go to the module on their left
    mods = next(iter(meta["modules"].values()))
    starts = [1] + [m1(m["cols"][0]) for m in mods[1:]]
    ranges = {m["id"]: [starts[k], (starts[k + 1] - 1 if k + 1 < len(mods) else W)] for k, m in enumerate(mods)}
    for anchors in meta["modules"].values():
        for a in anchors: a["cols"] = ranges[a["id"]]
    meta["modules"]["Homolog"] = json.loads(json.dumps(mods))
    meta["default"]["col"] = m1(meta["default"]["col"])
    for mk in meta.get("marks") or []:
        if mk.get("cols"): mk["cols"] = [m1(x) for x in mk["cols"]]
        if mk.get("col"): mk["col"] = m1(mk["col"])
        if mk.get("rowCols"): mk["rowCols"] = {k: [m1(x) for x in v] for k, v in mk["rowCols"].items()}
    modcol = [0] * (W + 1)
    for mid, (a, b) in ranges.items():
        for c in range(a, b + 1): modcol[c] = mid
    MODNAME = {int(k): v for k, v in meta["module_ids"].items()}
    NETS = {n: k + 1 for k, n in enumerate(meta["networks"])}
    strict = {colmap[c] + 1 for c in strict_old}
    hpairs = collections.defaultdict(set); nstruct = 0; added = {}

    for h in hs:
        hid, seq = h["id"], h["seq"]; cols = col_index(seqs_new["struct"][hid]); n = len(seq)
        mod = [modcol[c] for c in cols]; pl = [255] * n; recs = []; flags = []; o = None
        try:
            m = h["model"]; S = CP.model_structure(m, seq); ch = S["chains"][S["rep_A"]]
            if ch["ident"] < 0.9 or ch["placed"] < 0.5 * len(ch["res"]): raise ValueError("model residues do not match the sequence")
            o = S
        except Exception as e:
            flags.append("model could not be used: %s" % str(e)[:120])
        if o:
            acc = {}
            if os.path.exists(edge(m["struct"])): acc = CC.edges_intra(edge(m["struct"]), o)[0]
            else: flags.append("RING gave no contacts for this model")
            for (i, j, main, sub), (d, k) in acc.items():
                ma, mb = modcol[cols[i]], modcol[cols[j]]; cross = ma != mb; net = 0
                if cross:
                    a, b = sorted((ma, mb)); net = NETS.setdefault(MODNAME[a] + "+" + MODNAME[b], len(NETS) + 1)
                vdw = main == "VDW"; mc = sub == "MC_MC"
                if (not vdw and not mc) or (cross and not (vdw and mc)):
                    recs.append([i, j, 0, TYPES.index(main), SUBS.index(sub), min(k, 255), int(round(d * 10)), net, 1])
            for x, i in zip(ch["res"], ch["idx"]):
                if i >= 0: pl[i] = 254 if m["kind"] == "experimental" else max(0, min(100, int(round(x["bfac"]))))
            nstruct += 1
            for q in recs:
                if q[7]:
                    a, b = cols[q[0]], cols[q[1]]; hpairs[(min(a, b), max(a, b))].add(hid)
        touched = {i for q in recs if q[7] for i in q[:2]}
        nodes = sorted(i for i in touched if cols[i] in strict); inf = [i for i in range(n) if i not in touched and cols[i] in strict]
        r = {"A": {"n": n, "mod": b64(mod), "conf": b64(pl), "node": nodes, "node_inf": inf, "chains": 1 if o else 0},
             "B": {"n": 0, "mod": "", "conf": "", "node": [], "node_inf": [], "chains": 0}, "pkg_node": {"A": [], "B": []}}
        bund, models = {}, []
        if o:
            bund = {"A": chain_records(o, o["order"]["A"]), "B": []}
            ch = o["chains"][o["rep_A"]]
            r["A"].update({"rep": o["rep_A"], "chain_len": len(ch["res"]), "placed": ch["placed"], "ident": round(ch["ident"], 4)})
            r["A"]["rn"] = runs_of(sorted(((i, x["resnum"]) for x, i in zip(ch["res"], ch["idx"]) if i >= 0)))
            models = [{"id": "m0", "label": m["label"], "kind": m["kind"], "file": os.path.basename(m["struct"]), "heptamer": False, "primary": True}]
        hit = h["hit"]; desc = nice(h["desc"]); short = desc if len(desc) <= 34 else desc[:32].rstrip() + "…"
        level = "full-length protein" if h["level"] == "full" else "module (domain) %s only" % next((a["name"] for a in mods if str(a["id"]) == hit["mod"]), hit["mod"])
        if h.get("also_full"): level = level.replace(" only", " (the protein also matches over its full length)")
        info = ["Foldseek homolog, not a BPPRC entry. Found with the %s of %s (%s tab), %s database." % ("full-length structure" if h["level"] == "full" else level.split(" (the protein")[0].replace(" only", ""), entry_name.get(hit["q"], hit["q"]), tab.capitalize(), h["source"]),
                "Match level: %s. Sequence identity %.0f %%, query coverage %.0f %%, target coverage %.0f %%, Foldseek probability %.2f, E-value %.1e." % (level, 100 * hit["fident"], 100 * hit["qcov"], 100 * hit["tcov"], hit["prob"], hit["evalue"]),
                "Protein: %s" % desc, "Organism: %s" % (h["species"] or "not given"),
                ("PDB entry %s (the sequence is that of the deposited construct, which may be only part of the natural protein)" % h["pdb"]) if h.get("pdb") else "UniProt: %s" % h["acc"],
                "A structural match is not evidence of pesticidal activity."]
        label = "%s · %s" % (short, short_species(h["species"])) if h["species"] else short
        row = {"id": hid, "label": "≈ " + label, "species": h["species"] or "", "gene": h["acc"], "acc": h["acc"], "accB": "", "pdb": h.get("pdb"), "header": "%s | %s | %s" % (desc, h["acc"], h["species"] or "unknown source"),
               "class": "Homolog", "pair": hid, "source": ("experimental" if o and m["kind"] == "experimental" else "AF2 monomers" if o else "none"), "struct": os.path.basename(h["model"]["struct"]) if o else "",
               "chainsA": o["order"]["A"] if o else [], "chainsB": [], "nA": n, "nB": 0, "flags": flags, "info": info, "n_contacts": len(recs), "n_labelled": sum(1 for q in recs if q[7]), "models": models,
               "extra": {"names": [desc], "family": "Homolog", "year": None, "holotype": False, "target": [], "nontarget": [], "rank": "Homolog", "homolog_of": hit["q"], "level": h["level"], "db": h["source"]},
               "bundle": None, "host": " ".join((h["species"] or "unknown").split()[:2]), "era": "n/a", "model": ("PDB only" if h.get("pdb") else "AlphaFold DB") if o else "no model"}
        if tab == "cry":                                  # the colour bar of the Cry tab has more attributes than the class tabs
            sp = h["species"] or ""
            row.update({"activity": "No data", "domtree": "not assessable", "target": "no data", "size": "long (>= 800 aa, protoxin)" if n >= 800 else "short (< 800 aa)",
                        "host": "Bt (no serovar stated)" if sp.startswith("Bacillus thuringiensis") else "other species" if sp else "unknown"})
        added[hid] = (row, r, pack_contacts(recs), bund)

    first = len(glob.glob(os.path.join(BEFORE, tab, "bundle_*.json")))
    taken = {os.path.basename(f) for f in glob.glob(os.path.join(BEFORE, tab, "bundle_*.json"))}
    ids = list(added); k = 0
    for g in [ids[i:i + 30] for i in range(0, len(ids), 30)]:
        while "bundle_%03d.json" % k in taken: k += 1
        name = "bundle_%03d.json" % k; taken.add(name)
        dump(tab, name, {i: added[i][3] for i in g})
        for i in g:
            if added[i][3]: added[i][0]["bundle"] = name
    for i in ids:
        row, r, cc, _ = added[i]; rows.append(row); res[i] = r; con[i] = cc
    meta["n_rows"] = len(rows); meta["networks"] = [n for n, v in sorted(NETS.items(), key=lambda kv: kv[1])]
    for o in ("tree", "A"):
        meta["orders"][o] = meta["orders"][o] + ids
    cp = load(BEFORE, tab, "colpairs.json")
    for cl in cp["classes"].values():
        cl["pairs"] = [[m1(a), m1(b)] + p[0:0] + rest for a, b, *rest in cl["pairs"] for p in [[]]]
    cp["split"] = W
    cp["classes"]["Homolog"] = {"n_struct": nstruct, "min": 3, "pairs": sorted([a, b, len(v), 1] for (a, b), v in hpairs.items() if len(v) >= 3)}
    meta["colpairs"]["split"] = W; meta["colpairs"]["n_struct"]["Homolog"] = nstruct
    if isinstance(meta["colpairs"]["min_support"], dict): meta["colpairs"]["min_support"]["Homolog"] = 3
    meta["homologs"] = {"n": len(ids), "method": "Foldseek (PDB, AlphaFold Swiss-Prot, AlphaFold UniProt50); class 'Homolog'; added with MAFFT --add"}
    meta["build"] += "; %d Foldseek structural homologs added" % len(ids)
    feats = load(BEFORE, tab, "features.json")
    for a in feats["attrs"]:
        vals = {v["id"]: v for v in a["values"]}
        for i in ids:
            v = added[i][0][a["key"]]
            if v not in vals:
                vals[v] = {"id": v, "label": v, "colour": "#b9bec4", "n": 0}; a["values"].append(vals[v])
            vals[v]["n"] += 1
    dump(tab, "features.json", feats)
    for f in glob.glob(os.path.join(BEFORE, tab, "asr_*.json")):
        d = load(f)
        if "cols" in d and "frame" in d:
            cm, w1 = maps[d["frame"] if d["frame"] in maps else "struct"]
            d["cols"] = [cm[x] for x in d["cols"]]; d["frame_width"] = w1
            dump(tab, os.path.basename(f), d)
    dump(tab, "meta.json", meta); dump(tab, "rows.json", rows); dump(tab, "residues.json", res); dump(tab, "contacts.json", con); dump(tab, "colpairs.json", cp)
    new_data[tab] = added
    print(tab, "rows", n_before, "->", len(rows), "| with model", nstruct, "| width", len(next(iter(old_struct.values()))), "->", W, flush=True)


# ---- 3. the All tab ----
def no_net(b):
    a = bytearray(base64.b64decode(b)) if b else bytearray()
    for k in range(0, len(a), REC): a[k + 8] = 0
    return base64.b64encode(bytes(a)).decode()


restore("all")
meta = load(BEFORE, "all", "meta.json"); rows = load(BEFORE, "all", "rows.json"); res = load(BEFORE, "all", "residues.json"); con = load(BEFORE, "all", "contacts.json")
new = {i: v[0]["header"] for t in new_data for i, v in new_data[t].items()}
hseq = {h["id"]: h["seq"] for t in new_data for h in SEL[t]}
for F in meta["frames"]:
    old = load(BEFORE, "all", F["file"])["seqs"]
    out, colmap, W = add_to("all", F["id"], old, hseq, False)
    dump("all", F["file"], {"seqs": out}); F["width"] = F["split"] = W
    print("all", F["id"], len(out), "rows, width", len(next(iter(old.values()))), "->", W, flush=True)
    if F["id"] == "struct": smap, SW = colmap, W
for anchors in meta["modules"].values():
    for a in anchors: a["cols"] = [1, SW]
meta["modules"]["Homolog"] = json.loads(json.dumps(next(iter(meta["modules"].values()))))
meta["default"]["col"] = smap[meta["default"]["col"] - 1] + 1
ids = [i for t in CODES if t in new_data for i in new_data[t]]
allmap = {i: v for t in new_data for i, v in new_data[t].items()}
taken = {os.path.basename(f) for f in glob.glob(os.path.join(BEFORE, "all", "bundle_*.json"))}; k = 0; nstruct = 0
rowmap = {}
for i in ids:
    row, r, cc, _ = allmap[i]
    row = dict(row, n_labelled=0); r = json.loads(json.dumps(r))
    r["A"]["mod"] = b64([1] * r["A"]["n"]); res[i] = r; con[i] = no_net(cc); rowmap[i] = row; rows.append(row); nstruct += bool(allmap[i][3])
for g in [ids[x:x + 30] for x in range(0, len(ids), 30)]:
    while "bundle_%03d.json" % k in taken: k += 1
    name = "bundle_%03d.json" % k; taken.add(name)
    dump("all", name, {i: allmap[i][3] for i in g})
    for i in g: rowmap[i]["bundle"] = name if allmap[i][3] else None
meta["n_rows"] = len(rows); meta["orders"]["tree"] += ids; meta["orders"]["A"] += ids
cp = load(BEFORE, "all", "colpairs.json")
for cl in cp["classes"].values():
    cl["pairs"] = [[smap[a - 1] + 1, smap[b - 1] + 1] + rest for a, b, *rest in cl["pairs"]]
cp["split"] = SW; cp["classes"]["Homolog"] = {"n_struct": nstruct, "min": 3, "pairs": []}
meta["colpairs"]["split"] = SW; meta["colpairs"]["n_struct"]["Homolog"] = nstruct
if isinstance(meta["colpairs"]["min_support"], dict): meta["colpairs"]["min_support"]["Homolog"] = 3
meta["homologs"] = {"n": len(ids), "method": "Foldseek homologs of all class tabs"}
meta["build"] += "; %d Foldseek structural homologs added" % len(ids)
feats = load(BEFORE, "all", "features.json")
for a in feats["attrs"]:
    vals = {v["id"]: v for v in a["values"]}
    for i in ids:
        v = rowmap[i][a["key"]]
        if v not in vals: vals[v] = {"id": v, "label": v, "colour": "#b9bec4", "n": 0}; a["values"].append(vals[v])
        vals[v]["n"] += 1
dump("all", "features.json", feats)
dump("all", "meta.json", meta); dump("all", "rows.json", rows); dump("all", "residues.json", res); dump("all", "contacts.json", con); dump("all", "colpairs.json", cp)
files = [os.path.join(d, f) for d, _, fs in os.walk(os.path.join(ROOT, "site")) for f in fs]
print("all tab rows", len(rows), "| site files", len(files), "size %.0f MB" % (sum(map(os.path.getsize, files)) / 1e6), "| largest %.1f MB" % (max(map(os.path.getsize, files)) / 1e6))
