"""'All' tab: insect species affected by the entries (BPPRC specificity export) and their phylogeny -> site/data/all/targets.json
Records are joined to entries by protein name: the exact (quaternary) name, else a tertiary-rank record (Cry1Ac) goes to the holotype-like first entry of that group (Cry1Ac1) and is marked 'group'.
Only insect orders are kept. The species tree is the Open Tree of Life synthetic tree induced on the matched species (a cladogram, no branch lengths).
Run: py -I bp10_targets.py"""
import os, sys, csv, json, re, collections, time, difflib, urllib.request, urllib.error
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D = os.path.join(ROOT, "site", "data", "all"); W = os.path.join(ROOT, "bp", "combined", "work")
INSECT = ["Lepidoptera", "Coleoptera", "Diptera", "Hemiptera", "Hymenoptera", "Blattodea", "Neuroptera", "Orthoptera", "Siphonaptera", "Thysanoptera", "Trichoptera", "Phthiraptera"]
FIX = {"Diabrotica vergifera vergifera": "Diabrotica virgifera virgifera", "Ancylostoma ceyanicum": "Ancylostoma ceylanicum", "Culex pipiens molestus": "Culex pipiens", "Culex pipiens pallens": "Culex pipiens"}


def species_name(s):
    s = " ".join(s.split()); s = FIX.get(s, s); w = s.split()
    if len(w) >= 2 and w[1].rstrip(".") in ("sp", "spp"): return w[0]                  # genus-level record
    return " ".join(w[:2]) if len(w) >= 2 else s                                       # subspecies -> species


def post(url, body, tag=""):
    cache = os.path.join(W, "otl_%s%s.json" % (url.rsplit("/", 1)[1], tag))
    key = json.dumps(body, sort_keys=True)
    if os.path.exists(cache):
        c = json.load(open(cache, encoding="utf-8"))
        if c["key"] == key: return c["reply"]
    req = urllib.request.Request(url, data=key.encode(), headers={"Content-Type": "application/json", "User-Agent": "atlas-builder"})
    reply = json.load(urllib.request.urlopen(req, timeout=120))
    json.dump({"key": key, "reply": reply, "date": time.strftime("%Y-%m-%d")}, open(cache, "w", encoding="utf-8"))
    return reply


rows = json.load(open(os.path.join(D, "rows.json"), encoding="utf-8"))
exact, group = {}, collections.defaultdict(list)
for r in rows:
    for n in r["extra"]["names"]:
        exact[n] = r["id"]
        m = re.fullmatch(r"([A-Z][a-z]+\d+[A-Z][a-z]+)(\d+)", n)
        if m: group[m.group(1)].append((int(m.group(2)), r["id"]))
recs = list(csv.DictReader(open(os.path.join(ROOT, "raw", "specificity", "association.csv"), encoding="utf-8", newline="")))
links = {}; stats = collections.Counter(); unmatched = collections.Counter(); non_insect = collections.Counter(); order_of = collections.defaultdict(collections.Counter)
for x in recs:
    name, act, order, sp = x["name"].strip(), x["activity"].strip().lower(), x["target_order"].strip(), x["target_species"].strip()
    if act not in ("yes", "no") or not sp: stats["no activity value or species"] += 1; continue
    if name in exact: rid, via = exact[name], "exact"
    elif name in group: rid, via = min(group[name])[1], "group"
    else: stats["protein not in the atlas"] += 1; unmatched[name] += 1; continue
    if order not in INSECT: stats["not an insect"] += 1; non_insect[order] += 1; continue
    s = species_name(sp); order_of[s][order] += 1
    l = links.setdefault((rid, s), {"yes": 0, "no": 0, "exact": 0, "group": 0}); l[act] += 1; l[via] += 1; stats["used " + via] += 1

names = sorted(order_of)
rep = post("https://api.opentreeoflife.org/v3/tnrs/match_names", {"names": names, "context_name": "Insects", "do_approximate_matching": True})
ott, at_genus = {}, []
for res in rep["results"]:
    m = res.get("matches") or []
    if not m: continue
    best = m[0]; n = res["name"]; hit = best["taxon"]["name"]
    if best.get("is_approximate_match") and difflib.SequenceMatcher(None, n.lower(), hit.lower()).ratio() < 0.93:
        at_genus.append(n); continue                                                    # a different species, not a spelling variant
    ott[n] = (best["taxon"]["ott_id"], hit, best.get("is_approximate_match", False), best.get("is_synonym", False))
if at_genus:                                                                            # species the tree service does not know: placed at their genus
    rep2 = post("https://api.opentreeoflife.org/v3/tnrs/match_names", {"names": sorted({n.split()[0] for n in at_genus}), "context_name": "Insects"}, "_genus")
    g = {r["name"]: r["matches"][0]["taxon"] for r in rep2["results"] if r.get("matches")}
    for n in at_genus:
        if n.split()[0] in g: ott[n] = (g[n.split()[0]]["ott_id"], g[n.split()[0]]["name"], False, False)
print("placed at genus:", at_genus)
missing = [n for n in names if n not in ott]
print("species names", len(names), "matched", len(ott), "not matched", missing)
print("approximate or synonym matches:", [(n, v[1]) for n, v in ott.items() if v[2] or v[3]])
ids = sorted({v[0] for v in ott.values()})
while True:                                                                             # the tree service lists ids it cannot place; drop them and ask again
    try:
        tr = post("https://api.opentreeoflife.org/v3/tree_of_life/induced_subtree", {"ott_ids": ids, "label_format": "id"}); break
    except urllib.error.HTTPError as e:
        msg = json.loads(e.read().decode()); bad = [int(k[3:]) for k in msg.get("unknown", {})]
        if not bad: raise
        print("not in the synthetic tree:", [n for n, v in ott.items() if v[0] in bad]); ids = [i for i in ids if i not in bad]
nwk = tr["newick"].rstrip(";")


def parse(s):
    stack = [[]]; labelled = None
    for tok in re.findall(r"\(|\)|,|[^(),]+", s):
        if tok == "(": stack.append([])
        elif tok == ")": kids = stack.pop(); node = {"k": kids, "l": None}; stack[-1].append(node); labelled = node
        elif tok == ",": labelled = None
        else:
            if labelled is not None: labelled["l"] = tok; labelled = None
            else: stack[-1].append({"k": [], "l": tok})
    return stack[0][0]


want = {"ott%d" % i for i in ids}


def prune(n):
    """nested lists of leaf ott labels; a species that is an inner node of the tree (genus record beside its species) becomes a leaf under that node"""
    kids = [k for k in (prune(c) for c in n["k"]) if k is not None]
    if n["l"] in want and n["k"]: kids.insert(0, n["l"])
    if not n["k"]: return n["l"] if n["l"] in want else None
    if not kids: return None
    return kids[0] if len(kids) == 1 else kids


tree = prune(parse(nwk))
leaf_order = []


def walk(t):
    if isinstance(t, str): leaf_order.append(t)
    else:
        for c in t: walk(c)


walk(tree)
by_ott = collections.defaultdict(list)
for n, v in ott.items(): by_ott["ott%d" % v[0]].append(n)
placed = {n: k for k, lab in enumerate(leaf_order) for n in by_ott[lab]}
species = [{"name": " / ".join(by_ott[lab]), "order": order_of[by_ott[lab][0]].most_common(1)[0][0]} for lab in leaf_order]


def index(t):
    return leaf_order.index(t) if isinstance(t, str) else [index(c) for c in t]


out_links = {}
for (rid, s), l in links.items():
    if s not in placed: stats["species without a place in the tree"] += 1; continue
    q = out_links.setdefault((rid, placed[s]), {"yes": 0, "no": 0, "exact": 0, "group": 0})
    for k in q: q[k] += l[k]
out = {"built": time.strftime("%Y-%m-%d"), "source": "BPPRC specificity export (downloaded 2026-11-24); species tree: Open Tree of Life synthetic tree, induced subtree (cladogram)",
       "species": species, "tree": index(tree), "links": [[rid, k, q["yes"], q["no"], 1 if q["exact"] else 0] for (rid, k), q in sorted(out_links.items())],
       "stats": dict(stats), "non_insect": dict(non_insect), "unmatched_top": unmatched.most_common(15), "n_unmatched_proteins": len(unmatched)}
json.dump(out, open(os.path.join(D, "targets.json"), "w", encoding="utf-8"), separators=(",", ":"))
act = [l for l in out["links"] if l[2]]
print("records:", dict(stats)); print("non-insect:", dict(non_insect))
print("species in tree", len(species), "| links", len(out["links"]), "with activity", len(act), "| entries active on an insect", len({l[0] for l in act}), "| species affected", len({l[1] for l in act}))
print("per class:", collections.Counter({r["id"]: r["class"] for r in rows}[i] for i in {l[0] for l in act}))
