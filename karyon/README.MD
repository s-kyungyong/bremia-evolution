

samtools view -b -q 30 -F 2308 ../../001.Merge_Final/266A/266A.dedup.sorted.bam > 266A.primary.bam
samtools view -b -q 30 -F 2308 ../../001.Merge_Final/266B/266B.dedup.sorted.bam > 266B.primary.bam
samtools view -b -q 30 -F 2308 ../../001.Merge_Final/266C/266C.dedup.sorted.bam > 266C.primary.bam

for bam in *.bam; do samtools index $bam; done

mosdepth --by 10000 --threads 16 266A.mosdepth 266A.primary.bam
mosdepth --by 10000 --threads 16 266B.mosdepth 266B.primary.bam
mosdepth --by 10000 --threads 16 266C.mosdepth 266C.primary.bam
