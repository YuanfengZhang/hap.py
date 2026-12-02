"""Check reconstructed haplotypes, not only GT separators."""

import os
import subprocess
import tempfile
from pathlib import Path


def run() -> None:
    root = Path(tempfile.mkdtemp(dir=os.environ['TMPDIR']))
    ref = root / 'ref.fa'
    ref.write_text('>chr1\nAACAAAAAAA\n')
    Path(str(ref) + '.fai').write_text('chr1\t10\t6\t10\t11\n')
    cases = [
        (['2 A G 1|0:2', '3 C T 1|0:2'], ('GT', 'AC')),
        (['2 A G 0|1:2', '3 C T 1|0:2'], ('AT', 'GC')),
        (['2 AC GT 0|1:.'], ('AC', 'GT')),
        (['2 A C,G 2|1:2'], ('GC', 'CC')),
        (['2 A G 1|0:2', '2 A C 0|1:2'], ('GC', 'CC')),
        (['2 A C 0|1:2', '2 A G 1|0:2'], ('GC', 'CC')),
    ]
    for i, (records, expected) in enumerate(cases):
        source = root / f'{i}.vcf'
        source.write_text('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10>\n'
                          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                          '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
                          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n' + ''.join(
                              f'chr1\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT:PS\t{gt}\n'
                              for p, r, a, gt in (line.split() for line in records)))
        inp = str(source) + '.gz'
        subprocess.run(['bcftools', 'view', '-Oz', '-o', inp, source], check=True)
        subprocess.run(['bcftools', 'index', '-t', inp], check=True)
        for cli in ['preprocess', 'pre.py']:
            out = root / f'{i}.{cli}.vcf.gz'
            args = (
                [cli, inp + ':*', '-o', out, '-V', '1', '-L', '1']
                if cli == 'preprocess'
                else [cli, inp, out, '--threads', '1', '--decompose', '--gender', 'none']
            )
            subprocess.run([*args, '-r', ref], check=True)
            rows = subprocess.check_output(
                ['bcftools', 'query', '-f', '%POS\t%REF\t%ALT[\t%GT\t%PS]\n', out],
                text=True,
            )
            seq = [list('AC'), list('AC')]
            for line in rows.splitlines():
                pos, base, alts, gt, ps = line.split('\t')
                assert ps == records[0].split(':')[-1], (i, cli, line)
                assert len(gt.split('|')) == 2, (i, cli, line)
                for slot, allele in enumerate(gt.split('|')):
                    if int(allele):
                        seq[slot][int(pos) - 2] = alts.split(',')[int(allele) - 1]
            assert tuple(map(''.join, seq)) == expected, (i, cli, rows, seq)


if __name__ == '__main__':
    run()
