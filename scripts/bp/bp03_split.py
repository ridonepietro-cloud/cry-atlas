"""After bp/run_fetch.ps1: add organism / strain / coded_by / UniProt to the rows, run the shared 14_assemble_rows on all non-Cry rows, then split rows_seed.json and rows.json per class
into bp/<code>/work (plus the genpept / afdb files the later steps read).   Run: py -I bp03_split.py"""
import os, re, sys, json, hashlib, collections, subprocess, time, urllib.request, urllib.parse
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); BP = os.path.join(ROOT, "bp")
ALL_D = os.path.join(BP, "all", "data"); ALL_W = os.path.join(BP, "all", "work")
J = lambda p, d=None: json.load(open(p, encoding="utf-8")) if os.path.exists(p) else d
rows = J(os.path.join(ALL_W, "rows_seed.json")); gp = J(os.path.join(ALL_W, "ncbi", "genpept.json"), {}); mp = J(os.path.join(ALL_W, "afdb", "map.json"), {})

# BPPRC gives a NUCLEOTIDE accession for some entries (the protein efetch finds nothing): read organism / strain / plasmid and the matching CDS from nuccore
def nuccore(acc, seq):
    import io
    from Bio import SeqIO
    u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=gbwithparts&retmode=text&tool=atlas-cry-pipeline&id=" + urllib.parse.quote(acc)
    for k in range(3):
        try:
            time.sleep(0.4); txt = urllib.request.urlopen(u, timeout=120).read().decode("utf-8", "replace"); break
        except Exception:
            txt = ""; time.sleep(4)
    if not txt.startswith("LOCUS"): return None
    out = None
    for rec in SeqIO.parse(io.StringIO(txt), "genbank"):
        src = next((f for f in rec.features if f.type == "source"), None); q = src.qualifiers if src else {}
        out = {"organism": rec.annotations.get("organism", ""), "strain": q.get("strain", []), "plasmid": q.get("plasmid", []), "definition": rec.description, "nucleotide": rec.id}
        for f in rec.features:
            tr = f.qualifiers.get("translation", [""])[0] if f.type == "CDS" else ""
            if tr and (tr == seq or tr[1:] == seq[1:]):
                out["protein_id"] = f.qualifiers.get("protein_id", [""])[0]
                out["coded_by"] = ("complement(%s:%d..%d)" if f.location.strand == -1 else "%s:%d..%d") % (rec.id, int(f.location.start) + 1, int(f.location.end))
                break
    return out


n_nuc = 0
for r in rows:
    for n, a in r["accessions"]:
        g = gp.get(a)
        if a and (not g or g.get("missing")):
            x = nuccore(a, r["seq"])
            if x: gp[a] = x; n_nuc += 1
print("entries described from their nucleotide record:", n_nuc, flush=True)
json.dump(gp, open(os.path.join(ALL_W, "ncbi", "genpept.json"), "w"))
for r in rows:
    orgs = collections.Counter(); strains, plasmids, defs, coded = [], [], [], []
    for n, a in r["accessions"]:
        g = gp.get(a)
        if not g or g.get("missing"): continue
        if g.get("organism"): orgs[g["organism"]] += 1
        strains += g.get("strain", []); plasmids += g.get("plasmid", []); defs.append(g.get("definition", ""))
        if g.get("coded_by"): coded.append([n, g["coded_by"]])
        if g.get("seq") and g["seq"] != r["seq"]:
            x = "%s: NCBI protein %s differs from the BPPRC sequence (NCBI %d aa, BPPRC %d aa)" % (n, a, len(g["seq"]), r["len"])
            if x not in r["info"]: r["info"].append(x)
    md5 = hashlib.md5(r["seq"].encode()).hexdigest().upper()
    r.update({"species": orgs.most_common(1)[0][0] if orgs else "", "strains": sorted(set(strains)), "plasmids": sorted(set(plasmids)), "definitions": sorted(set(defs))[:3],
              "coded_by": coded[:3], "year": min(r["years"]) if r["years"] else None, "uniprot": mp.get(md5, {}).get("uniprot", []), "bpprc_domains": {}, "holotype": False})
json.dump(rows, open(os.path.join(ALL_W, "rows_seed.json"), "w"), indent=0)
env = dict(os.environ, CRY_DATA=ALL_D, CRY_WORK=ALL_W, CRY_RAW=os.path.join(os.environ["TEMP"], "cry_raw", "bp"))
subprocess.run([sys.executable, os.path.join(SC, "14_assemble_rows.py")], env=env, check=True)
done = J(os.path.join(ALL_W, "rows.json"))
for c in sorted({r["cls"] for r in rows}):
    w = os.path.join(BP, c, "work"); os.makedirs(os.path.join(w, "aln"), exist_ok=True); os.makedirs(os.path.join(w, "ncbi"), exist_ok=True)
    mine = [r for r in done if r["cls"] == c]
    json.dump([r for r in rows if r["cls"] == c], open(os.path.join(w, "rows_seed.json"), "w"), indent=0)
    json.dump(mine, open(os.path.join(w, "rows.json"), "w"), indent=0)
    json.dump(gp, open(os.path.join(w, "ncbi", "genpept.json"), "w"))
    print("%-4s rows %3d with model %3d (exact AFDB %3d, experimental %2d)" % (c, len(mine), sum(1 for r in mine if r["models"]),
          sum(1 for r in mine if any(m["kind"] == "AF2" and "donor" not in m for m in r["models"])), sum(1 for r in mine if any(m["kind"] == "experimental" for m in r["models"]))))
