#!/usr/bin/env bash
# End-to-end check: annotate the bundled Drosophila dpp example and make sure
# MAKER produces gene models. Run inside the container:
#   docker run --rm maker:3.01.04 bash /opt/maker/docker/smoke_test.sh
set -euo pipefail

DATA=/opt/maker/data
WORK=${1:-$(mktemp -d)}
mkdir -p "$WORK" && cd "$WORK"

echo "== Tool versions"
maker --version
blastn -version | head -1 || true
exonerate --version | head -1 || true
RepeatMasker -v 2>/dev/null | head -1 || true
augustus --version 2>&1 | head -1 || true

echo "== Generating control files"
maker -CTL

# Every required executable must have been found on PATH.
for exe in makeblastdb blastn blastx tblastx RepeatMasker exonerate snap augustus; do
    if ! grep -Eq "^${exe}=/" maker_exe.ctl; then
        echo "FAIL: $exe not found in maker_exe.ctl" >&2
        exit 1
    fi
done

set_opt() { sed -i "s#^$1=[^ ]*#$1=$2#" maker_opts.ctl; }
set_opt genome          "$DATA/dpp_contig.fasta"
set_opt est             "$DATA/dpp_est.fasta"
set_opt protein         "$DATA/dpp_protein.fasta"
set_opt est2genome      1
set_opt protein2genome  1
set_opt model_org       "${MODEL_ORG-simple}"   # runs RepeatMasker; real taxa need Dfam partitions (README)
set_opt cpus            2

echo "== Running MAKER"
maker -base dpp maker_opts.ctl maker_bopts.ctl maker_exe.ctl

echo "== Collecting output"
gff3_merge -d dpp.maker.output/dpp_master_datastore_index.log -o dpp.all.gff
fasta_merge -d dpp.maker.output/dpp_master_datastore_index.log -o dpp

if grep -q "FAILED" dpp.maker.output/dpp_master_datastore_index.log; then
    echo "FAIL: a contig failed" >&2; exit 1
fi
genes=$(awk -F'\t' '$2=="maker" && $3=="gene"' dpp.all.gff | wc -l)
echo "gene models: $genes"
[ "$genes" -gt 0 ] || { echo "FAIL: no gene models produced" >&2; exit 1; }
echo "PASS"
