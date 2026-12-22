"""Cry Atlas: interchain/intrachain Modules diagram, architecture panel, Experimental switch (2026-12-22).

Runs the shared patch of the NODE-MSA Atlas (atlas_modarch_block.js, without the IRM part) on the Cry page.
usage: py -I scripts/patch_cry_modarch.py
The page as it was before the patch is kept as site/index.html.pre_modarch_20261222; a re-run starts from that copy,
so this script is the step to repeat after any change to the block.  Any later patch of the Cry page comes after it.
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SITE = os.path.join(os.path.dirname(HERE), "site")
PAGE = os.path.join(SITE, "index.html")
BASE = PAGE + ".pre_modarch_20261222"
PATCH = os.path.join(os.path.dirname(os.path.dirname(HERE)), "jiahe_stator_handover_20260927",
                     "phylogeny_rebuild", "atlas", "patch_atlas_modarch_20261222.py")

if not os.path.exists(BASE):
    assert "function mxModules(" not in open(PAGE, encoding="utf-8").read(), "page already patched but no backup"
    shutil.copy2(PAGE, BASE)
subprocess.run([sys.executable, "-I", PATCH, BASE, PAGE], check=True)
