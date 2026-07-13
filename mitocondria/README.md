
# Mitochondria analyses

## Data availability 
The following files are available in [Zenodo](https://doi.org/10.5281/zenodo.21223912).  
• `BlacSF5-v10.2.fasta`  
• `SF5_mitochondria.fasta`  
• `mitochondria.raw.vcf.gz`  

## Software version

```
bcftools v1.23.1
raxml-ng v2.0.0
plink v2.0.0-a.6.9LM
mosdepth v0.3.10
```

---

### 1. Sample assessment

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated read alignments

⚙️⚙️⚙️ 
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
  <img width="563" height="557" alt="image" src="https://github.com/user-attachments/assets/7e6da6d9-d427-46db-b68e-d4e26a47888a" />
</p>

```
minimum coverage: 197X
median coverage: 2,345X 
mean coverage: 3,633X 
minimum breadth: 0.780
median breadth: 0.912
mean breadth: 0.907
```

---

### 2. SNP calling   

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated read alignments  
• `reference.fa`: BlacSF5-v10.2.fasta (SF5 nuclear genome) + SF5_mitochondria.fasta (SF5 mitochondrial genome)  

**📥 Outputs**  
• `mitochondria.vcf.gz`: variant call output for mitochondria

  
⚙️⚙️⚙️ 
```
# bam.list contains paths to all BAM files analyzed here
bcftools mpileup \
  -f reference.fa \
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

---

### 3. VCF processing

**📥 Inputs**  
• `mitochondria.raw.vcf.gz`: raw mitochondrial variant calls

**📥 Outputs**  
• `mitochondria.filtered.vcf.gz`: filtered mitocondrial SNPs

  
⚙️⚙️⚙️ 
```
bcftools view -v snps mitochondria.raw.vcf.gz -Ou | bcftools filter -e 'QUAL<30' -Ou | bcftools view  -i 'F_MISSING<0.3' -Oz -o mitochondria.filtered.vcf.gz
```
---

### 4. Phylogenetic tree

**📥 Inputs**  
• `mitochondria.filtered.vcf.gz`: merged and filtered mitochondrial SNPs

**📥 Outputs**  
• `mt_GTR_ASC_all.*`: RAxML-NG output files


⚙️⚙️⚙️ 
```
vcf2phylip.py --input mitochondria.filtered.vcf.gz #355 sites
raxml-ng \
  --all \
  --msa mitochondria.filtered.min4.phy \
  --model GTR+ASC_LEWIS \
  --tree pars{20},rand{20} \
  --bs-trees 500 \
  --prefix mt_GTR_ASC_all \
  --threads auto
```


---

### 5. PCA analysis

**📥 Inputs**  
• `mitochondria.filtered.vcf.gz`: merged and filtered mitocondrial SNPs  

**📥 Outputs**  
• `mito.pca.eigenval*`: eigenvalues from plink  
• `mito.pca.eigenvec`: eigenvectors from plink   

⚙️⚙️⚙️ 
```
plink2 --vcf mitochondria.filtered.vcf.gz --allow-extra-chr --make-bed --out mito
plink2 --bfile mito --allow-extra-chr --pca --out mito.pca
```




