"""Models of the chosen homologs: AlphaFold DB (UniProt hits) and RCSB PDB (PDB hits), first 30 usable candidates per tab.   Run: py -I fs05_fetch.py
->  bp/foldseek/models/  and  bp/foldseek/selected.json  {tab: [homolog rows]}   (resumable: files already there are not fetched again)"""
import os, sys, json, re, time, urllib.request, urllib.error
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); FS = os.path.join(ROOT, "bp", "foldseek"); M = os.path.join(FS, "models")
sys.path.insert(0, SC)
import cry_core as CC
os.makedirs(M, exist_ok=True)
MISS = os.path.join(FS, "missing.json"); missing = json.load(open(MISS)) if os.path.exists(MISS) else {}


def get(url, path, limit=15_000_000):
    if os.path.exists(path): return True
    if url in missing: return False
    for k in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "atlas-cry-pipeline/1.0"}), timeout=120) as r:
                t = r.read(limit + 1)
            if len(t) > limit: missing[url] = "too large"; break
            open(path, "wb").write(t); time.sleep(0.2); return True
        except urllib.error.HTTPError as e:
            if e.code in (400, 404): missing[url] = e.code; break
            time.sleep(5 * (k + 1))
        except Exception:
            time.sleep(5 * (k + 1))
    json.dump(missing, open(MISS, "w")); return False


def pdb_header(path, key):
    t = " ".join(l[10:80].strip() for l in open(path) if l.startswith(key))
    return t


def one(c):
    """candidate -> row fields, or a reason (str) why it is not used"""
    kind, ident = c["key"].split(":", 1)
    if re.search(r"\(fragment", c["desc"] or "", re.I): return "fragment"
    if kind == "up":
        path = os.path.join(M, "AF-%s-F1.pdb" % ident)
        if not get("https://alphafold.ebi.ac.uk/files/AF-%s-F1-model_v6.pdb" % ident, path): return "no AlphaFold DB model"
        chs = CC.parse_pdb_chains(path); ch = next(iter(chs)); seq = CC.chain_sequence(chs[ch])
        comp = pdb_header(path, "COMPND"); src = pdb_header(path, "SOURCE")
        mol = re.search(r"MOLECULE:\s*(.*?);", comp + ";"); org = re.search(r"ORGANISM_SCIENTIFIC:\s*(.*?);", src + ";")
        name = mol.group(1).title() if mol and mol.group(1).isupper() else (mol.group(1) if mol else "")
        desc = c["desc"] or name
        if "(FRAGMENT" in comp.upper(): return "fragment"
        species = c["taxon"] or (org.group(1).capitalize() if org else "")
        return {"acc": ident, "seq": seq, "desc": desc, "species": species, "model": {"label": "AlphaFold DB AF-%s" % ident, "kind": "AF2", "struct": path, "chains": [ch]}}
    pid, chain = ident.split("_", 1)
    path = os.path.join(M, "%s.cif" % pid.lower())
    if not get("https://files.rcsb.org/download/%s.cif" % pid.upper(), path): return "no PDB file"
    sch = CC.cif_scheme(path)
    if chain not in sch["chains"]: return "chain %s not in the entry" % chain
    ent = sch["entities"][sch["chains"][chain]["entity"]]; seq = ent["seq"].upper()
    res = CC.parse_cif_chains(path, {chain}).get(chain, [])
    if len(res) < 50 or not re.fullmatch(r"[A-Z]+", seq): return "chain not usable"
    desc = c["desc"] if c["desc"] and not c["desc"].lower().startswith(pid.lower()) else (ent["name"] or sch["title"])
    return {"acc": "%s_%s" % (pid.upper(), chain), "seq": seq, "desc": desc, "species": c["taxon"], "pdb": pid.upper(), "entity": ent["name"],
            "model": {"label": "PDB %s chain %s" % (pid.upper(), chain), "kind": "experimental", "struct": path, "chains": [chain], "pdb": pid.upper()}}


cand = json.load(open(os.path.join(FS, "candidates.json")))
selected, n = {}, 0
for tab, cs in sorted(cand.items()):
    out, seen, why = [], set(), {}
    for c in cs:
        if len(out) >= 30: break
        try: r = one(c)
        except Exception as e: r = "error: %s" % str(e)[:80]
        if isinstance(r, str): why[r] = why.get(r, 0) + 1; continue
        if r["seq"] in seen or not 60 <= len(r["seq"]) <= 2500: continue
        seen.add(r["seq"]); n += 1
        r.update({"id": "H%03d" % n, "key": c["key"], "source": c["source"], "level": c["level"], "hit": c["hit"], "taxid": c["taxid"]})
        out.append(r)
    selected[tab] = out
    print(tab, len(out), "skipped", why, flush=True)
    json.dump(selected, open(os.path.join(FS, "selected.json"), "w"), indent=1)
json.dump(missing, open(MISS, "w"))
files = os.listdir(M)
print("homologs", n, "| files", len(files), "%.0f MB" % (sum(os.path.getsize(os.path.join(M, f)) for f in files) / 1e6))
