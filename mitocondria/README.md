
# Mitochondria analyses

## Data availability 
-to do: update clean collection data

## Software version

```
bcftools v1.23.1
iqtree v3.1.1
plink v1.9.0-b.8
```
---
bcftools v1.23.1
iqtree v3.1.1

---
### 4. SNP calling   

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated alignment outputs  
• `reference.fa`: BlacSF5-v10.2.fasta (SF5 nuclear genome) + SF5_mito.fasta (SF5 mitochondrial genome)  

**📥 Outputs**  
• `*.vcf.gz`: variant calls  

  
⚙️⚙️⚙️ 
```
gatk HaplotypeCaller \
    -R "$reference" \
    -I "$dedup_bam" \
    -O "${accession}.vcf.gz"
```

```
gatk HaplotypeCaller \
  -R reference.fa \
  -I sample.dedup.bam \
  -L mitochondria \
  --sample-ploidy 1 \
  -ERC GVCF \
  -O sample.mito.g.vcf.gz
``` 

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




