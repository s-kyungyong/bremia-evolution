
# Mitochondria analyses

## Data availability 
-to do: update clean collection data

## Software version

```
bcftools v1.23.1
iqtree v3.1.1
plink v1.9.0-b.8
mosdepth v0.3.10
```

---

### 1. Sample assessment

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated alignment outputs  

```
for folder in is *; do
  f="${folder%/}"
  mosdepth -Q 20 --fast-mode -t 4 ${f}/${f} ${f}/${f}.dedup.sorted.bam
done
```

```
#get mean coverage
for folder in */; do
    f="${folder%/}"

    awk -v name="$f" '
    $1 == "mitochondria" {
        mean_cov = $4 
    }
    END {
            print name "\t" mean_cov
    }' "${folder}/${f}.mosdepth.summary.txt"
done
```
```
#get breadth (10X or more coverage)
for f in */*.per-base.bed.gz; do
    name=$(basename "$(dirname "$f")")

    zcat "$f" | \
    awk -v n="$name" '
    $1 == "mitochondria" {
        len = $3 - $2
        genome += len
        if ($4 >= 10) covered += len
    }
    END {
        if (genome > 0)
            print n "\t" covered / genome
        else
            print n "\tNA"
    }'
done
```
<p align="center">
  <img width="568" height="552" alt="image" src="https://github.com/user-attachments/assets/ababefc8-a5e7-4333-a126-85e79ee43864" />
</p>
For mitochondrial genomes across 216 samples, the minimum mean coverage is 197X, the median is 2,336X and the mean is 3,540. The minimum breadth is 0.780, the median is 0.912 and the mean is 0.906.

---

### 2. SNP calling   

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated alignment outputs  
• `reference.fa`: BlacSF5-v10.2.fasta (SF5 nuclear genome) + SF5_mito.fasta (SF5 mitochondrial genome)  

**📥 Outputs**  
• `mitochondria.vcf.gz`: variant call output for mitochondria

  
⚙️⚙️⚙️ 
```
bcftools mpileup \
  -f /quobyte/fzmichelgrp/skyungyong/01.Bremia-GenoPheno/0000.Reference/SF5.reference.fa \
  -r mitochondria \
  -b bam.list \
  -a FORMAT/DP,FORMAT/AD,FORMAT/SP \
  --threads 8 \
  -Ou 2> mpileup.mitochondria.log | \
bcftools call \
  -mv \
  -Oz \
  --ploidy 1 \
  --threads 8 \
  -o mitochondria.raw.vcf.gz \
  2> call.mitochondria.log
``` 



### 1. VCF processing

**📥 Inputs**  
• `*.mito.g.vcf.gz`: variant calling files for mitochondria

**📥 Outputs**  
• `all_mito.filtered.vcf.gz`: merged and filtered mitocondrial SNPs

  
⚙️⚙️⚙️ 
```
#merge & filter 
bcftools merge -Oz -o all_mito.vcf.gz *.mito.g.vcf.gz
bcftools view -v snps all_mito.vcf.gz -Ou | bcftools filter -e 'QUAL<30' -Ou | bcftools view  -i 'F_MISSING<0.3' -Oz -o all_mito.filtered.vcf.gz
```
---

### 2. Phylogenetic tree

**📥 Inputs**  
• `all_mito.filtered.vcf.gz`: merged and filtered mitocondrial SNPs

**📥 Outputs**  
• `all_mito.filtered.min4.phy.iqtree`: iqtree output. The unrooted tree is in this log


⚙️⚙️⚙️ 
```
vcf2phylip.py --input all_mito.filtered.vcf.gz
iqtree -s all_mito.filtered.min4.phy \
  -st DNA \
  -m GTR+F+ASC \
  -B 1000 --bnni \
  -nt AUTO
```





---

### 3. PCA analysis

**📥 Inputs**  
• `all_mito.filtered.vcf.gz`: merged and filtered mitocondrial SNPs

**📥 Outputs**  
• `*.pca.eigenv*`: plink output

⚙️⚙️⚙️ 
```
plink --vcf all_mito.filtered.vcf.gz --allow-extra-chr --make-bed --out mito
plink --bfile mito --allow-extra-chr --pca --out mito.pca
```




