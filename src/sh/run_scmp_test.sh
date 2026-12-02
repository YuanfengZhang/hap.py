#!/bin/bash

# Simple performance and consistency test.
#

set +e

DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
. ${DIR}/detect_vars.sh

# The neighborhood-distance contract is independent of the historical golden data retained below.
DISTANCE_CONTRACT_ROOT=$(mktemp -d "${TMPDIR}/happy-distance-contract.XXXXXXXXXX") || exit 1
"${PYTHON}" -I "${DIR}/run_scmp_distance_regression.py" \
    --bin-dir "${HCDIR}" --work-dir "${DISTANCE_CONTRACT_ROOT}/results" || exit 1

echo "SCMP test for ${HCVERSION} from ${HCDIR}"


HG19=${DIR}/../../example/chr21.fa

TMP_OUT=`mktemp -t happy.XXXXXXXXXX`

${PYTHON} ${HCDIR}/hap.py \
			 	-l chr21 \
			 	${DIR}/../../example/happy/PG_NA12878_chr21.vcf.gz \
			 	${DIR}/../../example/happy/NA12878_chr21.vcf.gz \
			 	-f ${DIR}/../../example/happy/PG_Conf_chr21.bed.gz \
			 	-r ${DIR}/../../example/chr21.fa \
			 	-o ${TMP_OUT} \
                --no-adjust-conf-regions \
                --no-leftshift --no-decompose \
                --engine=scmp-distance \
			 	--force-interactive

if [[ $? != 0 ]]; then
	echo "hap.py failed!"
	exit 1
fi

# This script checks if the extended precision / recall figures have changed significantly
${PYTHON} ${DIR}/compare_extended.py ${TMP_OUT}.extended.csv ${DIR}/../../example/happy/test-distancebased.extended.csv
if [[ $? != 0 ]]; then
	echo "All extended differs! -- diff ${TMP_OUT}.extended.csv ${DIR}/../../example/happy/test-distancebased.extended.csv"
	exit 1
fi

# Exercise allele matching through hap.py with sequence-resolved calls.
# The native unsupported-ALT checks run separately in run_tests.sh.
SOMATIC_DIR=$(mktemp -d "${TMPDIR}/happy-scmp-somatic.XXXXXXXX") || exit 1
(
    set -eu
    cd "$SOMATIC_DIR"
    printf '>chrT\n%s\n' "$(printf 'ACGT%.0s' {1..80})" > ref.fa
    samtools faidx ref.fa
    printf 'chrT\t0\t320\n' > confident.bed
    for sample in truth query; do
        {
            echo '##fileformat=VCFv4.2'
            echo '##contig=<ID=chrT,length=320>'
            echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
            printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$sample"
            printf 'chrT\t21\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'
            if [[ $sample == truth ]]; then
                printf 'chrT\t101\t.\tAC\tA\t50\tPASS\t.\tGT\t0/1\n'
            else
                printf 'chrT\t101\t.\tA\tAT\t50\tPASS\t.\tGT\t0/1\n'
            fi
        } > "$sample.vcf"
    done
    "$PYTHON" "$HCDIR/hap.py" truth.vcf query.vcf -r ref.fa -f confident.bed \
        -l chrT --gender none --threads 1 --no-adjust-conf-regions \
        --no-leftshift --no-decompose --engine=scmp-somatic -o result
    "$PYTHON" - <<'PYTEST'
import csv

with open('result.summary.csv', newline='') as stream:
    columns = ('TRUTH.TP', 'TRUTH.FN', 'QUERY.FP', 'QUERY.UNK')
    observed = {(row['Type'], row['Filter']): tuple(int(row[c]) for c in columns)
                for row in csv.DictReader(stream)}
expected = {(kind, filt): counts for filt in ('ALL', 'PASS')
            for kind, counts in [('SNP', (1, 0, 0, 0)), ('INDEL', (0, 1, 1, 0))]}
if observed != expected:
    raise SystemExit(f'scmp-somatic: {observed} != {expected}')
PYTEST
) || exit 1
rm -rf "$SOMATIC_DIR"

rm -f ${TMP_OUT}*
echo "scmp test SUCCEEDED!"
