"""Per class: first-pass MAFFT L-INS-i of all rows -> modules from Pfam domains (InterPro API, by the UniProt accessions of identical sequences) -> segment-wise MAFFT frame (10b) and
segment-wise FoldMason frame (16b).  Classes of at most one row keep the sequence itself as frame.   Run: py -I bp04_align.py [codes...]"""
import os, sys, json, subprocess, collections, urllib.request, time, statistics
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); BP = os.path.join(ROOT, "bp")
sys.path.insert(0, SC)
import cry_core as CC
from cry_common import wsl, read_fasta
CODES = sys.argv[1:] or "app cyt gpp mcf mpf mpp mtx pra prb spp tpp vip vpa vpb xpp".split()
CACHE = os.path.join(BP, "all", "work", "pfam.json"); pf = json.load(open(CACHE)) if os.path.exists(CACHE) else {}


def pfam(acc):
    """[[short name, start, end]] of the Pfam domains of a UniProt entry (InterPro API)"""
    if acc in pf: return pf[acc]
    out, ok = [], False
    for k in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request("https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/%s/?format=json" % acc, headers={"User-Agent": "atlas-cry-pipeline/1.0"}), timeout=90) as r:
                t = r.read()
            for x in (json.loads(t).get("results", []) if t else []):
                md = x["metadata"]; name = md.get("name"); name = name.get("short") or name.get("name") if isinstance(name, dict) else name
                for p in x.get("proteins", []):
                    for loc in p.get("entry_protein_locations", []) or []:
                        fr = loc.get("fragments", [])
                        if fr: out.append([md["accession"], name, min(f["start"] for f in fr), max(f["end"] for f in fr)])
            ok = True; break
        except urllib.error.HTTPError as e:
            if e.code in (204, 404): ok = True; break
            time.sleep(4 * (k + 1))
        except Exception:
            time.sleep(4 * (k + 1))
    if ok: pf[acc] = out; json.dump(pf, open(CACHE, "w"))
    time.sleep(0.2); return out


def modules_of(rows, aln, names_cache):
    W = len(next(iter(aln.values()))); hits = collections.defaultdict(list); nann = 0
    for r in rows:
        d = []
        for a in r.get("uniprot", [])[:3]:
            d = pfam(a)
            if d: break
        if not d: continue
        nann += 1; cols = CC.col_index(aln[r["id"]]); seen = set()
        for acc, name, s, e in sorted(d, key=lambda x: x[2] - x[3]):
            if acc in seen or e > len(cols): continue
            seen.add(acc); names_cache[acc] = name or acc; hits[acc].append((cols[s - 1], cols[e - 1]))
    # keep the domains present in >= 25 % of the annotated rows, commonest first, without overlapping ones
    keep = []
    for acc, v in sorted(hits.items(), key=lambda x: -len(x[1])):
        if len(v) < max(1, 0.25 * nann): continue
        a, b = int(statistics.median(x[0] for x in v)), int(statistics.median(x[1] for x in v))
        for ka, kb, _ in keep:
            if a >= ka and a <= kb: a = kb + 1
            if b >= ka and b <= kb: b = ka - 1
            if a < ka and b > kb: b = ka - 1
        if b - a + 1 >= 25 and len(keep) < 4: keep.append((a, b, names_cache[acc]))
    keep.sort()
    if not keep: return [["Protein", 1, W]], nann
    mods, pos = [], 1
    for k, (a, b, n) in enumerate(keep):
        if a - pos >= 40: mods.append(["N-term" if k == 0 else "linker %d" % k, pos, a - 1])
        else: a = pos                                                  # short gaps belong to the next domain
        mods.append([n, a, b]); pos = b + 1
    if W - pos + 1 >= 40: mods.append(["C-term", pos, W])
    else: mods[-1][2] = W
    return mods, nann


for c in CODES:
    w = os.path.join(BP, c, "work"); al = os.path.join(w, "aln"); os.makedirs(al, exist_ok=True)
    rows = json.load(open(os.path.join(w, "rows_seed.json")))
    with open(os.path.join(al, "seq.faa"), "w", newline="\n") as f:
        for r in rows: f.write(">%s\n%s\n" % (r["id"], r["seq"]))
    if len(rows) > 1:
        sh = os.path.join(al, "run_first.sh")
        open(sh, "w", newline="\n").write('export MAFFT_BINARIES=$HOME/tools/mafft-linux64/mafftdir/libexec\ncd "%s"\n$HOME/tools/mafft-linux64/mafftdir/bin/mafft --localpair --maxiterate 100 --reorder --thread 6 seq.faa > seq.aln 2> seq.log\n' % wsl(al))
        subprocess.run(["wsl", "-e", "bash", wsl(sh)], check=True)
        aln = collections.OrderedDict((h.split()[0], s.upper()) for h, s in read_fasta(os.path.join(al, "seq.aln")))
    else:
        aln = {r["id"]: r["seq"] for r in rows}
    for r in rows: assert aln[r["id"]].replace("-", "") == r["seq"], r["id"]
    with open(os.path.join(al, "seq.fa"), "w", newline="\n") as f:
        for i, s in aln.items(): f.write(">%s\n%s\n" % (i, s))
    names = {}
    mods, nann = modules_of(rows, aln, names)
    json.dump({"frame": "seq", "width": len(next(iter(aln.values()))), "modules": mods, "n_annotated_rows": nann}, open(os.path.join(w, "modules_seq.json"), "w"), indent=1)
    print("==", c, "rows", len(rows), "with Pfam", nann, "modules", mods, flush=True)
    env = dict(os.environ, CRY_WORK=w)
    for s in ("10b_seq_frame_segments.py", "16b_struct_frame_segments.py"):
        log = os.path.join(al, s[:3] + ".log")
        r = subprocess.run([sys.executable, os.path.join(SC, s)], env=env, stdout=open(log, "w"), stderr=subprocess.STDOUT)
        print("   ", s, "ok" if r.returncode == 0 else "FAILED (%s)" % log, flush=True)
