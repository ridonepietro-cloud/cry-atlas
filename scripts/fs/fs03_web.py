"""Representative queries (cl_full / cl_dom clusters) against AlphaFold DB UniProt50 on the public Foldseek web server -> bp/foldseek/web/<query>.json.gz
Sequential and slow on purpose: the server announces 0.02 requests per second.  Resumable (finished queries are skipped).   Run: py -I fs03_web.py"""
import os, sys, json, gzip, time, tarfile, collections, urllib.request, urllib.error, uuid
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "bp", "foldseek"); WEB = os.path.join(OUT, "web"); os.makedirs(WEB, exist_ok=True)
API = "https://search.foldseek.com/api"
GAP = 52.0                                                  # seconds between submissions
index = json.load(open(os.path.join(OUT, "queries.json")))


def reps(kind):
    size = collections.Counter(l.split("\t")[0] for l in open(os.path.join(OUT, "cl_%s_cluster.tsv" % kind)) if l.strip())
    return [k for k, _ in size.most_common()]


jobs = [("full", r.replace(".pdb", "")) for r in reps("full")]
for r in reps("dom"):
    rid, m = r.replace(".pdb", "").split("__"); d = index[rid]["mods"][m]
    unnamed = d["name"] in ("N-term", "C-term") or d["name"].startswith("linker")
    if index[rid]["pack"] != "cry" and unnamed and d["n"] < 100:
        continue                                            # short unnamed segments carry no domain
    if d["n"] >= 70:
        jobs.append(("dom", "%s__%s" % (rid, m)))
todo = [(k, q) for k, q in jobs if not os.path.exists(os.path.join(WEB, q + ".json.gz"))]
print("jobs", len(jobs), "to run", len(todo), "- at least %.1f h" % (len(todo) * GAP / 3600), flush=True)


def http(url, data=None, headers=None):
    wait = 60
    for attempt in range(12):
        try:
            req = urllib.request.Request(url, data=data, headers=dict({"User-Agent": "atlas-builder"}, **(headers or {})))
            return urllib.request.urlopen(req, timeout=180).read()
        except urllib.error.HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504): raise
            print("  server %d, waiting %d s" % (e.code, wait), flush=True)
        except Exception as e:
            print("  %s, waiting %d s" % (type(e).__name__, wait), flush=True)
        time.sleep(wait); wait = min(wait * 2, 1800)
    raise SystemExit("the server did not answer after repeated waits: stopped (run again to resume)")


tar = tarfile.open(os.path.join(OUT, "queries.tar"))
last = 0.0; fails = 0
for n, (kind, q) in enumerate(todo):
    pdb = tar.extractfile("%s/%s.pdb" % (kind, q)).read()
    b = uuid.uuid4().hex
    body = b"".join(b"--%s\r\nContent-Disposition: form-data; name=\"%s\"\r\n\r\n%s\r\n" % (b.encode(), k, v) for k, v in ((b"mode", b"3diaa"), (b"database[]", b"afdb50")))
    body += b"--%s\r\nContent-Disposition: form-data; name=\"q\"; filename=\"query.pdb\"\r\n\r\n%s\r\n--%s--\r\n" % (b.encode(), pdb, b.encode())
    while True:
        time.sleep(max(0.0, GAP - (time.time() - last))); last = time.time()
        t = json.loads(http(API + "/ticket", body, {"Content-Type": "multipart/form-data; boundary=" + b}))
        if t.get("status") != "RATELIMIT": break
        print("  rate limited, waiting 5 min", flush=True); time.sleep(300)
    st, t0 = t.get("status"), time.time()
    while st in ("PENDING", "RUNNING", "UNKNOWN") and time.time() - t0 < 1800:
        time.sleep(12); st = json.loads(http("%s/ticket/%s" % (API, t["id"]))).get("status")
    if st != "COMPLETE":
        print(q, "ended with", st, flush=True); fails += 1
        if fails >= 10: raise SystemExit("ten searches in a row failed: stopped")
        continue
    fails = 0
    r = json.loads(http("%s/result/%s/0" % (API, t["id"])))
    hits = []
    for res in r.get("results", []):
        al = res.get("alignments") or []
        for a in (al[0] if al and isinstance(al[0], list) else al):
            hits.append({k: a.get(k) for k in ("target", "seqId", "alnLength", "qStartPos", "qEndPos", "qLen", "dbStartPos", "dbEndPos", "dbLen", "prob", "eval", "score", "tSeq", "taxId", "taxName")})
    json.dump({"query": q, "db": "afdb50", "date": time.strftime("%Y-%m-%d"), "hits": hits}, gzip.open(os.path.join(WEB, q + ".json.gz"), "wt", encoding="utf-8"), separators=(",", ":"))
    print(n + 1, "/", len(todo), q, len(hits), "hits", flush=True)
print("done", flush=True)
