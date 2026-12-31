#!/bin/bash
# Foldseek of every query (full-length and module) against PDB100 and AlphaFold Swiss-Prot, run in WSL.
# Usage: bash fs02_local.sh <bp/foldseek as a WSL path>
set -e
OUT="$1"
FS=$HOME/tools/fsdl/foldseek/bin/foldseek
W=$HOME/fsq
rm -rf $W; mkdir -p $W; cd $W
tar xf "$OUT/queries.tar"
FMT="query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,prob,qcov,tcov,alntmscore,lddt,taxid,taxname,theader"
for db in pdb:$HOME/fsdb/pdb/pdb sp:$HOME/fsdb/sp/alphafold_swissprot; do
  name=${db%%:*}; path=${db#*:}
  [ -f "$path" ] || path=$(ls ${path%/*}/*.dbtype | grep -v '_' | head -1 | sed 's/\.dbtype$//')
  for set in full dom; do
    $FS easy-search $set "$path" ${name}_${set}.tsv tmp_${name}_${set} --format-output "$FMT" -e 0.01 --max-seqs 500 --threads 8 -v 1
    cp ${name}_${set}.tsv "$OUT/"
    echo "$name $set: $(wc -l < ${name}_${set}.tsv) hits"
  done
done
