#!/usr/bin/env bash
set -euo pipefail
SH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
. "$SH_DIR/detect_vars.sh"
data="$SH_DIR/../../example/happy"
work=$(mktemp -d "$TMPDIR/happy-hg38-decomp.XXXXXXXX")
cd "$work"
region=chr21:9026781-9026782
subset() {
    bcftools view -r "$region" "$data/$1" -Oz -o "$2.vcf.gz"
    bcftools index -t "$2.vcf.gz"
}
subset pg-hg38.bcf truth
subset NA12878-Platypus-chr21.vcf.gz query
# Both samples carry TG on both chromosomes. Truth encodes two SNPs;
# the query encodes one MQ-filtered MNV. Use ALL, not PASS, counts.
for mode in split intact; do
    opts=()
    query_count=2
    if [[ $mode == intact ]]; then
        opts+=(--no-decompose)
        query_count=1
    fi
    "$PYTHON" "$HCDIR/hap.py" truth.vcf.gz query.vcf.gz -o "$mode" \
        -r "$data/hg38.chr21.fa" -f "$data/pg-hg38-conf.bed.gz" -l "$region" \
        --engine xcmp --threads 1 --gender none --preprocess-truth "${opts[@]}"
    bcftools query -f '%POS %REF %ALT[ %GT:%BD]\n' "$mode.vcf.gz" > actual
    if [[ $mode == split ]]; then
        printf '%s\n' '9026781 C T 1|1:TP 1/1:TP' '9026782 A G 1|1:TP 1/1:TP' > expected
    else
        printf '%s\n' '9026781 C T 1|1:TP ./.:.' '9026781 CA TG ./.:. 1/1:TP' '9026782 A G 1|1:TP ./.:.' > expected
    fi
    diff -u expected actual
    "$PYTHON" -I - "$mode.summary.csv" "$query_count" <<'PY'
import csv
import sys

with open(sys.argv[1], newline='') as stream:
    counts = [(r['Type'], r['TRUTH.TOTAL'], r['TRUTH.TP'], r['TRUTH.FN'],
               r['QUERY.TOTAL'], r['QUERY.FP'], r['QUERY.UNK'])
              for r in csv.DictReader(stream) if r['Filter'] == 'ALL']
expected = [('SNP', '2', '2', '0', sys.argv[2], '0', '0')]
if counts != expected:
    sys.exit(f'Expected {expected}, got {counts}')
PY
done
