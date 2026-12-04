#!/bin/bash
set -euo pipefail
p="$(cd "$(dirname "$0")" && pwd)"
export PATH="${DLK1_RSEM_BIN:-$HOME/.local/share/dlk1-rsem/usr/bin}:$PATH"
export PERL5LIB="${DLK1_RSEM_PERL:-$HOME/.local/share/dlk1-rsem/usr/share/perl5}:${PERL5LIB:-}"
work="$(mktemp -d)"
trap 'rm -rf -- "$work"' EXIT
cd "$work"
for model in M21 M21_plus6 M39 M39_plus6; do
    rsem-prepare-reference --bowtie2 "$p/$model.fa" "$model" > "$model.prepare.log" 2>&1 || { cat "$model.prepare.log"; exit 1; }
    for fq in "$p"/ENCFF*.fq.gz; do
        bam="$(basename "$fq" .fq.gz)"
        prefix="${bam}_${model}"
        rsem-calculate-expression --bowtie2 --num-threads 4 --seed 41 --no-bam-output "$fq" "$model" "$prefix" > "$prefix.log" 2>&1 || { tail -15 "$prefix.log"; exit 1; }
        cp "$prefix.isoforms.results" "$p/"
    done
done
