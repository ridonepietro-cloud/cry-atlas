# network + structure steps for all non-Cry rows at once, with the shared Cry scripts redirected to bp/all
$SC = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path); $B = Join-Path (Split-Path -Parent $SC) "bp\all"
$env:CRY_DATA = "$B\data"; $env:CRY_WORK = "$B\work"; $env:CRY_RAW = "$env:TEMP\cry_raw\bp"; $env:PYTHONIOENCODING = "utf-8"
$env:CRY_PDBTERMS = "Vip3 insecticidal protein|Cyt toxin Bacillus thuringiensis|Toxin_10 insecticidal Lysinibacillus|insecticidal aerolysin Bacillus thuringiensis|Mcf toxin Photorhabdus|Photorhabdus insect-related toxin|binary toxin Vip Bacillus thuringiensis|sphaericolysin|pesticidal membrane attack complex perforin"
foreach ($s in "04_ncbi_genpept", "07_uniprot_afdb", "08b_rcsb_candidates", "08c_pdb_entities", "12_fetch_structures", "13_ring") {
    "=== $(Get-Date -Format HH:mm:ss) $s"
    py -I "$SC\$s.py"
    if ($LASTEXITCODE) { "FAILED $s"; exit 1 }
}
"=== done"
