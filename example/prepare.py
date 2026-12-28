"""Generate a small SAGE-style VCF and matching synthetic Ensembl cache."""
from pathlib import Path
import subprocess

data = Path('data')
data.mkdir()
sequence = 'ACGT' * 25250
(data / 'ref.fa').write_text('>chr21\n' + sequence + '\n')
subprocess.run(['samtools', 'faidx', 'data/ref.fa'], check=True)
subprocess.run(['samtools', 'dict', '-o', 'data/ref.dict', 'data/ref.fa'], check=True)
(data / 'genes.csv').write_text(
    'GeneId,GeneName,Chromosome,Strand,GeneStart,GeneEnd,KaryotypeBand,Synonyms\n'
    'ENSGTEST21,TEST21,21,1,30050,50200,q22,\n')
(data / 'exons.csv').write_text(
    'GeneId,CanonicalTranscriptId,Strand,TransId,TransName,BioType,TransStart,TransEnd,'
    'ExonRank,ExonStart,ExonEnd,ExonPhase,ExonEndPhase,CodingStart,CodingEnd\n'
    'ENSGTEST21,21,1,21,ENSTTEST21,protein_coding,30050,50200,1,30050,50200,0,0,30050,50200\n')
for mode, pos in [('somatic', 50100), ('germline', 30100)]:
    path = data / f'{mode}.vcf'
    path.write_text('##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description="Passed">\n##contig=<ID=chr21,length=101000>\n'
                    '##INFO=<ID=TIER,Number=1,Type=String,Description="Variant tier">\n'
                    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCase-T\n'
                    f'chr21\t{pos}\t.\tT\tC\t200\tPASS\tTIER=HOTSPOT\tGT\t0/1\n')
    subprocess.run(['bgzip', path], check=True)
    subprocess.run(['tabix', '-p', 'vcf', str(path) + '.gz'], check=True)
(data / 'pon.tsv').write_text(
    'Chromosome\tPosition\tRef\tAlt\tSampleCount\tMaxSampleReadCount\tTotalReadCount\n'
    'chr21\t50100\tT\tC\t11\t8\t55\n')


# Test-only annotations. The cohort has one matching somatic allele.
(data / "gnomad.csv").write_text("Chromosome,Position,Ref,Alt,Frequency\nchr21,50100,T,C,0.00001\n")
(data / "map.bed").write_text("chr21\t0\t101000\t0.99\n")
(data / "block.bed").write_text("chr21\t1000\t1100\n")
header = ("##fileformat=VCFv4.2\n##contig=<ID=chr21,length=101000>\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
(data / "block.vcf").write_text(header + "chr21\t500\t.\tT\tC\t.\tPASS\t.\n")
(data / "clinvar.vcf").write_text(header)
