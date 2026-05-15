# Nuclear genome analyses

## Data availability 
-to do: update clean collection data

## Software version

```
mosdepth v0.3.10
iqtree v3.1.1
plink v1.9.0-b.8
```

---


### 1. Sample filtering

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated alignment outputs  

**📥 Outputs**  
• ``: s

⚙️⚙️⚙️ 
```
#for all 205 samples
for folder in is *; do
  f="${folder%/}"
  mosdepth -Q 20 --fast-mode -t 4 ${f}/${f} ${f}/${f}.dedup.sorted.bam
done
```

```
#print coverage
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

<p align="center">

</p>
We used 11X depth and 0.578 breadth as cutoffs and selected 161 samples for downstream analyses. 

---

### 2. SNP calling   

**📥 Inputs**  
• `*.dedup.sorted.bam`: deduplicated alignment outputs  
• `reference.fa`: BlacSF5-v10.2.fasta (SF5 nuclear genome) + SF5_mito.fasta (SF5 mitochondrial genome)  

**📥 Outputs**  
• `mitochondria.vcf.gz`: variant call output for mitochondria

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
bcftools concat --threads 4 -Oz -o balanced.all_snps.vcf.gz *.gz #or inclusive.all_snps.vcf.gz
```  

---

### 3. SNP filtering

```  
bcftools view \
  -m2 -M2 -v snps \
  inclusive.all_snps.vcf.gz \
| bcftools filter \
  -i 'QUAL>=30' \
| bcftools filter \
  -e 'FMT/DP<5' \
  -S . \
| bcftools +fill-tags \
  -- -t AC,AN,AF,MAF,F_MISSING \
| bcftools view \
  -i 'F_MISSING<0.2 && AC>=2 && AC<=AN-2' \
  -Oz -o inclusive.all_snps.biallelic.filtered.vcf.gz

tabix -p inclusive.all_snps.biallelic.filtered.vcf.gz
```  

```  
plink2 \
  --vcf inclusive.all_snps.biallelic.filtered.vcf.gz  \
  --set-all-var-ids @:#:\$r:\$a \
  --allow-extra-chr \
  --make-bed \
  --out inclusive.filtered

plink2 \
  --bfile inclusive.filtered \
  --allow-extra-chr \
  --indep-pairwise 50 10 0.2 \
  --out inclusive.filtered.ld

plink2 \
  --bfile inclusive.filtered \
  --allow-extra-chr \
  --extract inclusive.filtered.ld.prune.in \
  --make-bed \
  --out inclusive.filtered.ldpruned

plink2 --bfile inclusive.filtered.ldpruned --allow-extra-chr --pca --out inclusive.filtered.ldpruned.pca
```  

plink2 --vcf inclusive.all_snps.vcf.gz \
       --set-all-var-ids @:#:\$r:\$a \
       --new-id-max-allele-len 100 \
       --make-pgen \
       --out inclusive_pgen

plink2 --pfile inclusive_pgen \
  --maf 0.02 \
  --geno 0.05 \
  --mind 0.05 \
  --snps-only \
  --make-pgen \
  --out inclusive_qc_refined



Hetrokaryon

while read -r folder cov; do
    vcf=$(find "$folder" -maxdepth 1 -name "*.vcf" | head -n 1)

    if [ -z "$vcf" ]; then
        echo "No VCF found in $folder; skipping"
        continue
    fi

    echo "Processing $folder with coverage $cov"
    
    python ../../Software/VCFvariance/VCFvariance.exact_replicate.py \
        -i "$vcf" \
        -e mitochondria \
        -c "$cov"

done < folder2cov.list

