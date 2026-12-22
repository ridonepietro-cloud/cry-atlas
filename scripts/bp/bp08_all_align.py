"""'All' tab: one alignment of every entry of every class.  The alignment of each class tab is kept as it is (mafft --merge: L-INS-i pair scores between classes, gap columns only are
inserted).  Run: py -I bp08_all_align.py   ->  bp/combined/work/aln/{struct,seq}.fa"""
import os, sys, json, subprocess
SC = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ROOT = os.path.dirname(SC); W = os.path.join(ROOT, "bp", "combined", "work", "aln")
sys.path.insert(0, SC)
from cry_common import wsl, read_fasta
CODES = "cry app cyt gpp mcf mpf mpp mtx pra prb spp tpp vip vpa vpb xpp".split()
os.makedirs(W, exist_ok=True)
for name, fname in (("struct", "aln_structural.json"), ("seq", "aln_seq.json")):
    ids, seqs, table = [], {}, []
    for c in CODES:
        d = os.path.join(ROOT, "site", "data", c)
        p = os.path.join(d, fname)
        if not os.path.exists(p): p = os.path.join(d, "aln_structural.json")          # Mcf has one frame only
        al = json.load(open(p, encoding="utf-8"))["seqs"]
        order = json.load(open(os.path.join(d, "meta.json"), encoding="utf-8"))["orders"]["tree"]
        table.append(" ".join(str(len(ids) + k + 1) for k in range(len(order))) + " # " + c)
        ids += order; seqs.update(al)
    assert len(set(ids)) == len(ids)
    open(os.path.join(W, name + ".sub"), "w", newline="\n").write("".join(">%s\n%s\n" % (i, seqs[i]) for i in ids))
    open(os.path.join(W, name + ".table"), "w", newline="\n").write("\n".join(table) + "\n")
    sh = os.path.join(W, "run_%s.sh" % name)
    open(sh, "w", newline="\n").write('export MAFFT_BINARIES=$HOME/tools/mafft-linux64/mafftdir/libexec\ncd "%s"\n$HOME/tools/mafft-linux64/mafftdir/bin/mafft --localpair --maxiterate 2 --anysymbol --thread 8 --merge %s.table %s.sub > %s.aln 2> %s.log\n' % (wsl(W), name, name, name, name))
    subprocess.run(["wsl", "-e", "bash", wsl(sh)], check=True)
    out = {h.split()[0]: s.upper() for h, s in read_fasta(os.path.join(W, name + ".aln"))}
    assert set(out) == set(ids)
    bad = [i for i in ids if out[i].replace("-", "") != seqs[i].replace("-", "")]
    assert not bad, bad[:5]
    open(os.path.join(W, name + ".fa"), "w", newline="\n").write("".join(">%s\n%s\n" % (i, out[i]) for i in ids))
    print(name, len(ids), "rows, width", len(out[ids[0]]), flush=True)
