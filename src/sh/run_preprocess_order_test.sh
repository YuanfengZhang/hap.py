#!/usr/bin/env bash
set -euo pipefail
cd "$(mktemp -d "${TMPDIR:?}/order-check.XXXXXXXX")"
printf '>chr1\nC' > ref.fa
printf 'A%.0s' {1..5999} >> ref.fa
printf '\n' >> ref.fa
samtools faidx ref.fa
printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=6000>' '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' > input.vcf
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n' >> input.vcf
row() {
    printf 'chr1\t%s\t.\t%s\t%s\t.\tPASS\t.\tGT\t%s\t%s\n' "$@" >> input.vcf
}
for p in {300..409}; do
    row "$p" A T 1/1 0/0
done
row 850 AA A 0/0 1/1
row 4000 AAA GAG '0|1' 0/0
row 4001 A T '1|0' 0/0
bcftools view -Oz -o input.vcf.gz input.vcf
bcftools index -t input.vcf.gz
fmt='%POS\t%REF\t%ALT[\t%GT]\n'
for keep in default keep; do
    opts=()
    refgt=./.
    if [[ $keep == keep ]]; then
        opts+=(--keep-hom-ref)
        refgt=0/0
    fi
    printf '1\tCA\tC\t%s\t1/1\n' "$refgt" > expected
    for p in {300..409}; do
        printf '%s\tA\tT\t1/1\t0/0\n' "$p"
    done >> expected
    for p in 4000 4001 4002; do
        alt=G
        gt='0|1'
        if [[ $p == 4001 ]]; then
            alt=T
            gt='1|0'
        fi
        printf '%s\tA\t%s\t%s\t0/0\n' "$p" "$alt" "$gt"
    done >> expected
    for ext in vcf.gz bcf; do
        for mode in native 1 2; do
            out=$keep.$mode.$ext
            if [[ $mode == native ]]; then
                preprocess 'input.vcf.gz:*' -r ref.fa -V 1 -L 1 -o "$out" "${opts[@]}"
            else
                pre.py input.vcf.gz "$out" -r ref.fa --threads "$mode" -w 10 --decompose --gender none --keep-duplicates "${opts[@]}"
            fi
            bcftools index -f "$out"
            diff -u expected <(bcftools query -f "$fmt" "$out")
            diff -u <(head -1 expected) <(bcftools query -r chr1:1-1 -f "$fmt" "$out")
        done
    done
done
# Only the second interval owns the deletion at 850; the MNV at 4000 retains both atoms.
for region in 1-419 420-3999 4000-4000; do
    preprocess 'input.vcf.gz:*' -r ref.fa -V 1 -L 1 -l "chr1:$region" -o part.vcf.gz
    bcftools query -f '%POS\n' part.vcf.gz > positions
    case $region in
        1-419) diff -u <(seq 300 409) positions ;;
        420-3999) diff -u <(echo 1) positions ;;
        *) diff -u <(printf '4000\n4002\n') positions ;;
    esac
done
