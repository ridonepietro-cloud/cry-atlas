"""Rows of the 15 non-Cry classes: one row per distinct BPPRC sequence within a class (exact duplicates merged).  Writes the inputs of the shared Cry scripts:
bp/all/data/{bpprc_cry_table.tsv (all classes), bpprc_cry_structures.tsv}, bp/all/work/rows_seed.json (all rows, field 'cls').  Row ids: one letter per class + 3 digits.
Step 'details' (after 04): adds organism / strain / coded_by from GenPept and writes bp/<code>/work/rows_seed.json is done by bp03.   Run: py -I bp02_rows.py"""
import os, re, csv, json, collections
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); BP = os.path.join(ROOT, "bp")
ALL_D = os.path.join(BP, "all", "data"); ALL_W = os.path.join(BP, "all", "work"); os.makedirs(ALL_D, exist_ok=True); os.makedirs(ALL_W, exist_ok=True)
LETTER = dict(zip("app cyt gpp mcf mpf mpp mtx pra prb spp tpp vip vpa vpb xpp".split(), "A Y G F M P X R B S T V W Z Q".split()))
table, rows, missing = [], [], []
for c, L in LETTER.items():
    T = {r["name"]: r for r in csv.DictReader(open(os.path.join(BP, "data", c + "_table.tsv"), encoding="utf-8"), delimiter="\t")}
    seqs, issues = collections.OrderedDict(), collections.defaultdict(list)
    for block in open(os.path.join(BP, "raw", c + ".fasta"), encoding="utf-8").read().split(">")[1:]:
        h, _, body = block.partition("\n"); n = h.strip(); s = re.sub(r"\s+|\*", "", body).upper()
        if not s: continue
        if n in seqs and seqs[n] != s: issues[n].append("two records of this name with different sequences in the BPPRC download; the first is used"); continue
        if re.search(r"[^ACDEFGHIKLMNPQRSTVWY]", s): issues[n].append("X / non-standard residue(s) in the BPPRC sequence")
        seqs[n] = s
        T.setdefault(n, {"name": n, "old_name": "", "other_name": "", "accession": "", "year": ""})
    missing += [(c, n, T[n]["accession"]) for n in T if n not in seqs]

    def nkey(n):
        m = re.match(r"[A-Za-z]{3}(\d+)([A-Za-z]*)(\d*)", n)
        return (int(m.group(1)), m.group(2).lower(), int(m.group(3) or 0)) if m else (999, n, 0)
    by = collections.OrderedDict()
    for n in sorted(seqs, key=nkey): by.setdefault(seqs[n], []).append(n)
    table += [T[n] for n in seqs]
    for i, (s, names) in enumerate(by.items()):
        m = re.match(r"([A-Za-z]{3}\d+)", names[0])
        rows.append({"id": "%s%03d" % (L, i), "cls": c, "name": names[0], "names": names, "family": m.group(1) if m else "other", "len": len(s), "seq": s,
                     "accessions": [[n, T[n]["accession"]] for n in names], "years": [int(T[n]["year"]) for n in names if T[n]["year"].isdigit()],
                     "old_names": sorted({T[n]["old_name"] for n in names if T[n]["old_name"] and T[n]["old_name"] != n}), "other_names": sorted({T[n]["other_name"] for n in names if T[n]["other_name"]}),
                     "info": ["%s: %s" % (n, x) for n in names for x in issues.get(n, [])], "flags": []})
    print("%-4s names %3d rows %3d" % (c, len(seqs), len(by)))
with open(os.path.join(ALL_D, "bpprc_cry_table.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["name", "old_name", "other_name", "accession", "year"], delimiter="\t", extrasaction="ignore"); w.writeheader(); w.writerows(table)
# structures table of BPPRC (all non-Cry entries)
t = open(os.path.join(ROOT, "raw", "web2", "structures_.html"), encoding="utf-8", errors="replace").read(); b = t[t.find("<tbody"):]; b = b[:b.find("</tbody>")]
cl = [re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", x)).strip() for x in re.findall(r"<TD[^>]*>(.*?)</TD>", b, re.S | re.I)]
with open(os.path.join(ALL_D, "bpprc_cry_structures.tsv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["name", "old_name", "accession", "pdb", "modified", "comment", "year", "doi"])
    w.writerows(r for r in (cl[k:k + 8] for k in range(0, len(cl) - 7, 8)) if "cry" not in r[0].lower())
json.dump(rows, open(os.path.join(ALL_W, "rows_seed.json"), "w"), indent=0)
json.dump(missing, open(os.path.join(ALL_D, "no_sequence_entries.json"), "w"), indent=0)
print("total rows", len(rows), "names", len(table), "without sequence", missing)
