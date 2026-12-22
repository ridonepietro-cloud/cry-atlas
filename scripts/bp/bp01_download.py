"""BPPRC non-Cry classes: category pages (names, old/other names, accession, year) + full-length FASTA (category_download form).
Output cry_atlas/bp/raw/<code>_cat.html, <code>.fasta, bp/data/<code>_table.tsv.  Resumable.  Run: py -I bp01_download.py"""
import os, sys, re, csv, time, http.cookiejar, urllib.request, urllib.parse
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BP = os.path.join(ROOT, "bp"); RAW = os.path.join(BP, "raw"); DATA = os.path.join(BP, "data")
for d in (RAW, DATA): os.makedirs(d, exist_ok=True)
CODES = "app cyt gpp mcf mpf mpp mtx pra prb spp tpp vip vpa vpb xpp".split()
BASE = "https://www.bpprc-db.org"
jar = http.cookiejar.CookieJar(); op = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(jar))
op.addheaders = [("User-Agent", "atlas-cry-pipeline/1.0 (research use)")]


def get(url, data=None, ref=None):
    req = urllib.request.Request(url, data=data, headers={"Referer": ref} if ref else {})
    for k in range(4):
        try:
            with op.open(req, timeout=180) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            err = e; time.sleep(5 * (k + 1))
    raise RuntimeError("%s: %s" % (url, err))


page = get(BASE + "/categorize_database_app")          # the GET of /category_download answers 500; any category page gives the csrf token
token = re.search(r"csrfmiddlewaretoken. value=.([A-Za-z0-9]+)", page).group(1)
for c in CODES:
    hp = os.path.join(RAW, c + "_cat.html"); fp = os.path.join(RAW, c + ".fasta")
    if not os.path.exists(hp):
        open(hp, "w", encoding="utf-8").write(get(BASE + "/categorize_database_" + c)); time.sleep(1)
    if not os.path.exists(fp):
        body = urllib.parse.urlencode({"csrfmiddlewaretoken": token, "category": c}).encode()
        t = get(BASE + "/category_download", data=body, ref=BASE + "/category_download"); time.sleep(1)
        open(fp, "w", encoding="utf-8", newline="\n").write(t.replace("\r", ""))
    t = open(hp, encoding="utf-8").read(); body = t[t.find("<tbody>"):t.find("</tbody>")]
    rows = []
    for tr in re.findall(r"<tr>(.*?)</tr>", body, re.S | re.I):
        cl = [re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", x)).strip() for x in re.findall(r"<td[^>]*>(.*?)</td>", tr, re.S | re.I)]
        if len(cl) < 6: continue
        m = re.search(r'value="([^"]+)"', tr); nm = m.group(1) if m and 'name="name"' in tr else cl[1]
        a = re.search(r'/protein/([^"]+)"', tr)
        rows.append({"name": nm.strip(), "old_name": cl[2], "other_name": cl[3], "accession": (a.group(1) if a else cl[4]).strip(), "year": cl[5]})
    with open(os.path.join(DATA, c + "_table.tsv"), "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["name", "old_name", "other_name", "accession", "year"], delimiter="\t"); w.writeheader(); w.writerows(rows)
    fa = open(fp, encoding="utf-8").read()
    ls = [len(re.sub(r"\s", "", s.split("\n", 1)[1])) for s in fa.split(">")[1:] if "\n" in s]
    print("%-4s table %3d  fasta records %3d  lengths %s" % (c, len(rows), len(ls), (min(ls), max(ls)) if ls else fa[:80].replace("\n", " ")), flush=True)
