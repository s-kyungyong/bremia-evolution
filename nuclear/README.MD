# Nuclear genome analyses

## Data availability 
The following files are available in [Zenodo](https://doi.org/10.5281/zenodo.21223912).  
• `BlacSF5-v10.2.fasta`  
• `SF5_mitochondria.fasta`  
• `nuclear.raw.vcf.gz` 

## Software version

```
mosdepth v0.3.10
plink v1.9.0-b.8 #for distance calculation (--distance square 1-ibs)
plink v2.0.0-a.6.9LM
bcftools v1.23.1
admixture v1.3.0
splitstree v6.5.1
```

---


### 1. Sample filtering

Out of 205 samples, 161 samples were selected by mean depth and breadth. The cutoffs were 11X depth and 0.578 breadth (with 10X or more depth). Please refer to Table S4. 

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated read alignment

⚙️⚙️⚙️ 
```
#for all 205 samples
for folder in */; do
  f="${folder%/}"
  mosdepth -Q 20 --fast-mode -t 4 ${f}/${f} ${f}/${f}.dedup.sorted.bam
done
```

```
#calculate depth
for folder in */; do
    f="${folder%/}"

    awk -v name="$f" '
    $1 != "mitochondria" && $1 != "total" {
        sum_cov += $4 * $2;
        sum_len += $2
    }
    END {
        if (sum_len > 0) {
            print name "\t" sum_cov / sum_len
        } else {
            print name "\tNA"
        }
    }' "${folder}/${f}.mosdepth.summary.txt"
done
```

```
#calculate breadth
for f in */*.per-base.bed.gz; do
    name=$(basename "$(dirname "$f")")

    zcat "$f" | \
    awk -v n="$name" '
    $1 !~ /mitochondria/ {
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
---

### 2. Variant calling   

**📥 Inputs**  
• `bam.list`: a list that contains paths to *.dedup.sorted.bam  
• `reference.fa`: BlacSF5-v10.2.fasta (SF5 nuclear genome) + SF5_mitochondria.fasta (SF5 mitochondrial genome)   

**📥 Outputs**  
• `nuclear.raw.vcf.gz`: joint variant call output for all chromosomes

⚙️⚙️⚙️ 
```  
chromosomes=(Chr1 Chr2 Chr3 Chr4 Chr5 Chr6 Chr7 Chr8 Chr9 Chr10 Chr11 Chr12 Chr13 Chr14 Chr15 Chr16 Chr17)
selected=${chromosomes[$SLURM_ARRAY_TASK_ID]}

bcftools mpileup \
  -f reference.fa \
  -r "$selected" \
  -b bam.list \
  -a FORMAT/DP,FORMAT/AD,FORMAT/SP \
  --threads 4 \
  -Ou 2> mpileup.${selected}.log | \
bcftools call \
  -mv \
  -Oz \
  --threads 4 \
  -o ${selected}.raw.vcf.gz \
  2> call.${selected}.log
```  
```  
#concat all chromosomal variant calls
bcftools concat --threads 4 -Oz -o nuclear.raw.vcf.gz *.gz 
```  

---

### 3. Variant filtering

**📥 Inputs**  
• `nuclear.raw.vcf.gz`: joint variant call output for all chromosomes

**📥 Outputs**  
• `nuclear.raw.biallelic.filtered.vcf.gz`: filtered joint SNP call output for all chromosomes

```  
bcftools view \
  -m2 -M2 -v snps \
  nuclear.raw.vcf.gz \
| bcftools filter \
  -i 'QUAL>=30' \
| bcftools filter \
  -e 'FMT/DP<5' \
  -S . \
| bcftools +fill-tags \
  -- -t AC,AN,AF,MAF,F_MISSING \
| bcftools view \
  -i 'F_MISSING<0.2 && AC>=2 && AC<=AN-2' \
  -Oz -o nuclear.raw.biallelic.filtered.vcf.gz

bcftools index -t nuclear.raw.biallelic.filtered.vcf.gz
```  

---
### 4. Principal component analysis

**📥 Inputs**  
• `nuclear.raw.biallelic.filtered.vcf.gz`: filtered joint SNP call output for all chromosomes

**📥 Outputs**  
• `nuclear.filtered.ldpruned.bed`: intermediate bed output  
• `nuclear.filtered.ldpruned.pca.eigenval`: eigenvalues from plink  
• `nuclear.filtered.ldpruned.pca.eigenvec`: eigenvectors from plink  

```  
plink2 \
  --vcf nuclear.raw.biallelic.filtered.vcf.gz  \
  --set-all-var-ids @:#:\$r:\$a \
  --allow-extra-chr \
  --make-bed \
  --out nuclear.filtered

plink2 \
  --bfile nuclear.filtered \
  --allow-extra-chr \
  --indep-pairwise 50 10 0.2 \
  --out nuclear.filtered.ld

plink2 \
  --bfile nuclear.filtered \
  --allow-extra-chr \
  --extract nuclear.filtered.ld.prune.in \
  --make-bed \
  --out nuclear.filtered.ldpruned

plink2 \
  --bfile nuclear.filtered.ldpruned \
  --allow-extra-chr \
  --pca \
  --out nuclear.filtered.ldpruned.pca
```  

``` 
#analyze PC
nuclear_genome_PCA.R
``` 

---

### 5. Admixture analysis

**📥 Inputs**  
• `nuclear.filtered.ldpruned.bed`: intermediate bed output  

**📥 Outputs**  
• `nuclear.filtered.ldpruned.*.Q`: admixture inference output  
• `nuclear.filtered.ldpruned.*.P`: admixture inference output


```  
for K in {2..10}; do
  admixture -j32 --cv nuclear.filtered.ldpruned.bed $K | tee log${K}.out
done
```  
```  
# Cross-validation errors were similar across K values,
# with the minimum observed at K = 5.
grep 'CV' log*.out
log10.out:CV error (K=10): 0.21222
log2.out:CV error (K=2): 0.22251
log3.out:CV error (K=3): 0.21971
log4.out:CV error (K=4): 0.21453
log5.out:CV error (K=5): 0.20820
log6.out:CV error (K=6): 0.21445
log7.out:CV error (K=7): 0.21443
log8.out:CV error (K=8): 0.20969
log9.out:CV error (K=9): 0.21265
```  

``` 
#visualize admixture
Rscript admixture_visualization.R
``` 


```
# Convert to PLINK binary first (admixtools2 reads PLINK bed/bim/fam directly)
plink2 --vcf nuclear.raw.biallelic.filtered.vcf.gz \
  --make-bed \
  --allow-extra-chr \
  --set-missing-var-ids @:# \
  --out nuclear.raw.biallelic.filtered
```


### 6. NeighborNet

**📥 Inputs**  
• `nuclear.raw.biallelic.filtered.vcf.gz`: filtered joint SNP call output for all chromosomes

**📥 Outputs**  
• `nuclear_neighbornet_with_traits.nex`: nexus file for neighbornet analysis for splitstree  

``` 
plink \
  --allow-extra-chr \
  --distance square 1-ibs \
  --out nuclear.ibs \
  --vcf nuclear.raw.biallelic.filtered.vcf.gz
``` 


awk '$2=="Europe" || $2 =="USA"' poplist.txt | cut -f1 > eu_usa_samples.txt

bcftools view \
  -S eu_usa_samples.txt \
  -a \
  -m2 -M2 -v snps \
  -Oz \
  -o eu_usa.full_snps.vcf.gz \
  ../01.NUCLEAR/inclusive/inclusive.all_snps.biallelic.filtered.vcf.gz

bcftools index -t eu_usa.full_snps.vcf.gz


awk '$2 =="USA"' poplist.txt | cut -f1 > usa_samples.txt

bcftools view \
  -S usa_samples.txt \
  -a \
  -m2 -M2 -v snps \
  -Oz \
  -o usa.full_snps.vcf.gz \
  ../01.NUCLEAR/inclusive/inclusive.all_snps.biallelic.filtered.vcf.gz

bcftools index -t eu_usa.full_snps.vcf.gz


``` 
#combine distance matrix with metadata 
Rscript distance2nexus.R
``` 
