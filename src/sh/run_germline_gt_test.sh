#!/usr/bin/env bash
set -euo pipefail
w=$(mktemp -d "${TMPDIR:?}/germline.XXXXXXXX")
cd "$w"
printf '>chr1\nAACAAAAAAA\n' > ref.fa
printf 'chr1\t10\t6\t10\t11\n' > ref.fa.fai
printf '%s\n' '##fileformat=VCFv4.2' '##contig=<ID=chr1,length=10>' '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' > in.vcf
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr1\t2\t.\tAC\tGT\t.\tPASS\t.\tGT\t0|0\n' >> in.vcf
bcftools view -Oz -o in.vcf.gz in.vcf
bcftools index -t in.vcf.gz
for cli in pre.py preprocess; do
    for mode in default keep; do
        opts=()
        [[ $mode == default ]] || opts+=(--keep-hom-ref)
        out=$cli.$mode.vcf.gz
        if [[ $cli == pre.py ]]; then
            pre.py in.vcf.gz "$out" -r ref.fa --threads 1 --gender none --decompose "${opts[@]}"
        else
            preprocess 'in.vcf.gz:*' -o "$out" -r ref.fa -V 1 -L 1 "${opts[@]}"
        fi
        bcftools query -f '%POS\t%REF\t%ALT[\t%GT]\n' "$out" > actual
        : > expected
        [[ $mode == default ]] || printf '2\tA\tG\t0|0\n3\tC\tT\t0|0\n' > expected
        diff -u expected actual
    done
done
# Check reference, partially missing, unphased, haploid, and missing calls on the same MNV.
sed '/^#CHROM/,$d' in.vcf > multi.vcf
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR\tP\tU\tH\tN\tZ\nchr1\t2\t.\tAC\tGT\t.\tPASS\t.\tGT\t0/0\t1|.\t0/1\t1\t./.\t0/.\n' >> multi.vcf
bcftools view -Oz -o multi.vcf.gz multi.vcf
bcftools index -t multi.vcf.gz
for cli in pre.py preprocess; do
    out=$cli.multi.vcf.gz
    if [[ $cli == pre.py ]]; then
        pre.py multi.vcf.gz "$out" -r ref.fa --threads 1 --gender none --decompose --keep-hom-ref
    else
        preprocess 'multi.vcf.gz:*' -o "$out" -r ref.fa -V 1 -L 1 --keep-hom-ref
    fi
    bcftools query -f '%POS\t%REF\t%ALT[\t%GT]\n' "$out" > actual
    printf '%s\n' $'2\tA\tG\t0/0\t1|.\t0/1\t1\t./.\t0/.' $'3\tC\tT\t0/0\t1|.\t0/1\t1\t./.\t0/.' > expected
    diff -u expected actual
done

# The phased record must not overtake the preceding unphased record.
printf '>chr1\nAACACAAAAA\n' > order.fa
samtools faidx order.fa
sed '/^#CHROM/,$d' in.vcf > order.vcf
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr1\t3\t.\tC\tG\t.\tPASS\t.\tGT\t1/0\nchr1\t4\t.\tA\tT\t.\tPASS\t.\tGT\t0|1\n' >> order.vcf
bcftools view -Oz -o order.vcf.gz order.vcf
bcftools index -t order.vcf.gz
for cli in preprocess pre.py; do
    out=$cli.order.vcf.gz
    if [[ $cli == pre.py ]]; then
        pre.py order.vcf.gz "$out" -r order.fa --threads 1 --gender none --decompose
    else
        preprocess 'order.vcf.gz:*' -o "$out" -r order.fa -V 1 -L 1
    fi
    bcftools query -f '%POS\t%REF\t%ALT[\t%GT]\n' "$out" > actual
    printf '3\tC\tG\t0/1\n4\tA\tT\t0|1\n' > expected
    diff -u expected actual
done
