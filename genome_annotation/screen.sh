#!/usr/bin/env bash
# Run on one annotated protein FASTA per plant assembly.
set -euo pipefail
profile=${1:?Provide PF00067.17 HMM}
proteins=${2:?Provide one assembly protein FASTA}
out=${3:?Provide an unused output directory}
grep -Eq '^ACC[[:space:]]+PF00067\.17[[:space:]]*$' "$profile"
mkdir "$out"
hmmsearch --cut_ga --cpu "${THREADS:-8}" --tblout "$out/proteins.tbl" --domtblout "$out/domains.tbl" "$profile" "$proteins" > "$out/search.log"
