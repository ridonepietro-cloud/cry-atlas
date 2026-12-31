"""BPPRC Atlas: rename the Cry Atlas page and add one tab per BPPRC class (packs written by bp05_build.py).  Applied on top of every earlier Cry patch; a re-run starts from
site/index.html.pre_bpprc.  Each tab is its own system (so the tab bar switches packs); everything that was 'Cry only' applies to all tabs (html data-sys stays 'cry' for the CSS).
Run: py -I patch_bp_page.py"""
import os, re, json, shutil
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); SITE = os.path.join(os.path.dirname(SC), "site")
OUT = os.path.join(SITE, "index.html"); BASE = OUT + ".pre_bpprc"
if not os.path.exists(BASE): shutil.copyfile(OUT, BASE)
t = open(BASE, encoding="utf-8", newline="").read()


def rep(old, new, count=1):
    global t
    assert t.count(old) == count, (t.count(old), old[:90])
    t = t.replace(old, new)


def rep_re(pat, new, flags=re.S):
    global t
    n = len(re.findall(pat, t, flags)); assert n == 1, (n, pat[:80])
    t = re.sub(pat, lambda m: new, t, flags=flags)


CODES = [("cry", "Cry", "3-domain Cry toxins"), ("app", "App", "alpha-helical pesticidal proteins"), ("cyt", "Cyt", "Cyt toxins"), ("gpp", "Gpp", "aegerolysin-like proteins"),
         ("mcf", "Mcf", "Mcf-like toxins"), ("mpf", "Mpf", "MAC / perforin family"), ("mpp", "Mpp", "ETX / MTX2-type proteins"), ("mtx", "Mtx", "Mtx1-like proteins"),
         ("pra", "Pra", "Photorhabdus insect-related toxin A"), ("prb", "Prb", "Photorhabdus insect-related toxin B"), ("spp", "Spp", "sphaericolysin-like proteins"),
         ("tpp", "Tpp", "Toxin_10 (Bin) family"), ("vip", "Vip", "Vip3 proteins"), ("vpa", "Vpa", "Vip2-type component"), ("vpb", "Vpb", "binding component of Vip1/Vip2 and Vip4"),
         ("xpp", "Xpp", "not yet assigned to a homology group"),
         ("all", "All", "every entry of every class in one alignment")]
CODES = [c for c in CODES if os.path.exists(os.path.join(SITE, "data", c[0], "meta.json"))]
ORIG = {"cry": 670}
N = {c: json.load(open(os.path.join(SITE, "data", c, "meta.json"), encoding="utf-8"))["n_rows"] for c, _, _ in CODES}

rep("<title>Cry Atlas</title>", "<title>BPPRC Atlas</title>")
rep_re(r"<h1>Cry Atlas <span class=\"stamp\" style=\"font-weight:400\">[^<]*</span></h1>",
       '<h1>BPPRC Atlas <span class="stamp" style="font-weight:400">bacterial pesticidal proteins of the BPPRC database</span></h1>')
H = {c: json.load(open(os.path.join(SITE, "data", c, "meta.json"), encoding="utf-8")).get("homologs", {}).get("n", 0) for c, _, _ in CODES}     # Foldseek homologs (fs06_add.py)
btn = "".join('      <button role="tab" aria-selected="%s" data-sys="%s" title="%s: %s, %d distinct sequences%s">%s</button>\n' % ("true" if c == "cry" else "false", c, n, d, N[c] - H[c], " + %d Foldseek structural homologs" % H[c] if H[c] else "", n) for c, n, d in CODES)
rep_re(r'<nav class="tabs" role="tablist" aria-label="System" id="sysTabs">.*?</nav>', '<nav class="tabs" role="tablist" aria-label="System" id="sysTabs" style="flex-wrap:wrap">\n' + btn + '    </nav>')
packs = ", ".join('%s: { sys: "%s", dir: "%s", label: "%s (BPPRC %s class)" }' % (c, c, c, "Cry toxins" if c == "cry" else "All proteins" if c == "all" else n + " proteins", "every" if c == "all" else n) for c, n, d in CODES)
rep('var PACKS = { cry: { sys: "cry", dir: "cry", label: "Cry toxins (BPPRC Cry class)" } };\nvar SYSNAMES = ["cry"], DEFPACK = {};',
    'var PACKS = { %s };\nvar SYSNAMES = Object.keys(PACKS), DEFPACK = {};' % packs)
# the All tab has one family chip per class (16): a colour of its own for each
rep('var pal = ["c-fam", "c-fam2",', 'if (PACK === "all") fams.forEach(function (c, i) { if (c !== "Homolog") FAMTOK[c] = "c-fam" + (i ? i + 1 : ""); });\n  var pal = ["c-fam", "c-fam2",')
rep('document.documentElement.setAttribute("data-sys", SYS);', 'document.documentElement.setAttribute("data-sys", "cry");')
# rows of class 'Homolog' (not BPPRC entries) have a colour of their own
rep('Unclassified: "c-fam4" };', 'Unclassified: "c-fam4", Homolog: "c-hom" };')
rep('"c-chunky", "c-compact",', '"c-chunky", "c-compact", "c-hom",')
# large alignment files store runs of gaps as numbers (scripts/fs/fs08_rle.py): unpack on load
rep('function fetchJSON(url, tries) {', 'function unpackSeqs(d) { if (d.rle) { Object.keys(d.seqs).forEach(function (k) { d.seqs[k] = d.seqs[k].replace(/\\d+/g, function (n) { return "-".repeat(+n); }); }); d.rle = 0; } return d.seqs; }\nfunction fetchJSON(url, tries) {')
rep('S.frames.struct.seqs = d[2].seqs;', 'S.frames.struct.seqs = unpackSeqs(d[2]);')
rep('F.seqs = d.seqs; return F;', 'F.seqs = unpackSeqs(d); return F;')
# 'Cry only' behaviour -> every class tab
t = t.replace('SYS === "cry"', 'CRYSYS').replace('SYS !== "cry"', '!CRYSYS')
rep('var SYS = PACKS[PACK].sys;', 'var SYS = PACKS[PACK].sys, CRYSYS = true;')
rep('CRYSYS ? "Marked sites (ligand contacts, nematode signature)"', 'CRYSYS ? "Marked sites"')
# the species tree holds the Cry sources only
rep("</style>\n\n<div id=\"app\">", "html[data-pack]:not([data-pack=\"cry\"]) #stBtn, html[data-pack]:not([data-pack=\"cry\"]) [data-layer=\"marks\"] { display: none !important; }\n:root { --c-hom: #a0703c; }\n</style>\n\n<div id=\"app\">")
rep('document.documentElement.setAttribute("data-sys", "cry");', 'document.documentElement.setAttribute("data-sys", "cry"); document.documentElement.setAttribute("data-pack", PACK);')
rep("Maximum-likelihood trees of MotA, MotB and the concatenation, and the A-versus-B tanglegram", "Maximum-likelihood trees of the full protein and of each module, and tanglegrams between them")
if 'name="claude:search"' not in t:
    rep("<title>BPPRC Atlas</title>", '<title>BPPRC Atlas</title>\n<meta name="claude:search" content="Atlas of the bacterial pesticidal proteins of the BPPRC database, one tab per class from Cry to Xpp. A reader browses alignments, 3D structure models, residue contacts, domains, trees, reconstructed ancestors and genome maps. Also a Bt toxin browser.">')
if os.path.exists(os.path.join(SITE, "data", "all", "targets.json")):                  # All tab: window 'Insect targets' (bp10_targets.py)
    t += "\n<script>\n" + open(os.path.join(SC, "bp", "targets_window.js"), encoding="utf-8").read() + "</script>\n"
open(OUT, "w", encoding="utf-8", newline="").write(t)
print("written", OUT, len(t), "tabs", [c for c, _, _ in CODES])
