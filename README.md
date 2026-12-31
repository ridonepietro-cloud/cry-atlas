# BPPRC Atlas

An interactive atlas of the bacterial pesticidal proteins of the
[Bacterial Pesticidal Protein Resource Center](https://www.bpprc-db.org/) (BPPRC): one tab per class, **1,012 distinct sequences in 16 classes**
(Cry 670; App 13, Cyt 33, Gpp 7, Mcf 6, Mpf 5, Mpp 44, Mtx 2, Pra 9, Prb 9, Spp 3, Tpp 32, Vip 121, Vpa 17, Vpb 25, Xpp 16).
Cry was downloaded 2026-11-24, the other classes 2026-12-22.

**Live page:** https://ridonepietro-cloud.github.io/cry-atlas/ (opens `site/index.html`)

**Quick guide** (select, navigate, visualise entries and groups): [docs/user_guide.md](docs/user_guide.md)

What it shows, per toxin: the sequence in a structure-based and a sequence-based alignment (both built domain by domain: N-terminus, Domain I, II, III,
C-terminal protoxin half), AlphaFold DB and PDB models, RING 4.0 contacts and the residues that connect domains (NODE residues), maximum-likelihood trees
of the whole toxin and of each domain (with a tanglegram to compare them), genome maps with gene synteny, BPPRC target-order data, and the BPPRC names, years and holotype flags.

The page is a derivative of the NODE-MSA Atlas viewer (3Dmol.js for the structures). It was made for the claude.ai artifact runtime; as a static site on GitHub Pages the
functions that need that runtime (saved subsets, curation, comments, the save-file dialog) are inactive. Everything else runs in the browser.

## The other class tabs
Alignments, structure models, contacts, genome maps, and (for classes with at least 4 sequences) trees and ancestors (ancestors are computed from the BPPRC entries only). Their domains are Pfam domains, not BPPRC annotations, so
some module labels are approximate. They have no species tree, activity data or Cry-specific layers. Mtx and Spp have trees only because of their added homologs; Mcf has a structure for 1 of 6 entries.
Pipeline: `scripts/bp/`.

## The All tab
All 1,722 entries of the 16 classes (1,012 from BPPRC plus 710 structural homologs) in one alignment: the class alignments (structure-based and sequence-based) merged with MAFFT `--merge`. The classes include unrelated
protein folds, so columns are only comparable between related proteins. Every entry is shown as a single module, its contacts and NODE residues are those of its own class
tab, and the tab has no ancestors. It has two maximum-likelihood trees of all entries (structure-based and sequence-based; IQ-TREE, LG+G4). The merge keeps each class
alignment fixed, which favours classes grouping together, and branching between unrelated folds has no evolutionary meaning.

**Insect targets** (a button on the All tab): the insect species the entries are recorded as active on in BPPRC, as a tree with one column per class, and as a tanglegram
against the toxin tree. A record given for a whole group (e.g. Cry1Ac) is shown on its first entry only; records for proteins without an Atlas entry and for non-insects
are left out. Both trees are drawn as cladograms, and crossing lines are not a test of co-evolution.

## Structural homologs (Foldseek)
Each class tab also holds **structural homologs** that are not BPPRC entries, marked *Homolog* (710 in total). Foldseek searched the PDB and AlphaFold DB with full-length
structures and with single domains: up to 30 hits per class, plus every further domain hit with at least 40 % identity, probability 0.99 or higher, E-value 1e-5 or lower and
80 % of the domain covered (identical sequences once). Each homolog's information panel says how it was found. A structural match is **not evidence of pesticidal
activity**. Pipeline: `scripts/fs/`.

## Layout
| folder | content |
|---|---|
| `site/` | the page (`index.html`) and one data pack per class in `site/data/<class>/` (rows, alignments, contacts, structure bundles, trees, genome maps, ancestors when present) |
| `scripts/` | the numbered pipeline (see `docs/README_CRY_ATLAS.md` for the run order and the decisions), the pack writer `cry_pack.py`, the verifier `verify_cry_pack.py`, `asr/` (PAML + GRASP wrappers) |
| `data/` | tables parsed from the BPPRC pages (names, accessions, domains, structures) |
| `docs/` | pipeline notes |

Raw downloads (AlphaFold DB and PDB files, RING edge files, PAML / GRASP run folders) are not in the repository; the scripts re-create them. The page that
`scripts/patch_cry_page.py` patches (`site/base/index_atlas_20261122.html`) is a copy of the NODE-MSA Atlas page and is not included.

## Data sources and terms
* **BPPRC** (bpprc-db.org): names, sequences, domain boundaries, holotypes, structure table, specificity data (manually curated from papers and patents, each source cited there).
  Please cite BPPRC as described at https://www.bpprc-db.org/cite/ and check the original publication of any specificity record you rely on.
* **AlphaFold DB** models (CC BY 4.0), **RCSB PDB** entries (CC0), **UniProt / UniParc** (CC BY 4.0), **NCBI** GenPept and nucleotide records (public data, NCBI usage policy).
* **Open Tree of Life** (opentreeoflife.org): the insect species tree of the Insect targets window (induced subtree of the synthetic tree; names matched with its name service).
* Tools: MAFFT, FoldMason, IQ-TREE, PAML (codeml), GRASP, RING 4.0 (academic licence; only the contact tables derived from it are in this repository), 3Dmol.js.
* Alignments, trees, contacts and annotations here are computed from those sources and may contain errors; sequence differences between BPPRC and NCBI are listed in the row notes.

## Licence
The code in `scripts/` and the page `site/index.html` are released under the [MIT License](LICENSE). The licence covers the code only: the BPPRC-derived tables and annotations,
the AlphaFold DB, PDB, UniProt and NCBI data in `data/` and `site/data/`, and the tools listed above keep the terms of their own sources (see the section above).
