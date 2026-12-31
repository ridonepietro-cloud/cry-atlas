"""Store runs of 3 or more gaps as numbers in alignment files over 8 MB ({"rle":1}); the page unpacks them (patch_bp_page.py).  Run last: other scripts read the plain form.   Run: py -I fs08_rle.py"""
import os, re, json, glob
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
for p in glob.glob(os.path.join(ROOT, "site", "data", "*", "aln_*.json")):
    size = os.path.getsize(p)
    if size < 8e6: continue
    d = json.load(open(p))
    if d.get("rle"): continue
    packed = {k: re.sub(r"-{3,}", lambda m: str(len(m.group(0))), s) for k, s in d["seqs"].items()}
    for k, s in d["seqs"].items():
        assert re.sub(r"\d+", lambda m: "-" * int(m.group(0)), packed[k]) == s, k
    json.dump({"seqs": packed, "rle": 1}, open(p, "w"), separators=(",", ":"))
    print(os.path.relpath(p, ROOT), "%.1f -> %.2f MB" % (size / 1e6, os.path.getsize(p) / 1e6))
