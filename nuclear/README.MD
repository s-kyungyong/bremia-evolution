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
#for all 174 samples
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


bcftools norm -m -both -Oz -f ../../../0000.Reference/SF5.reference.fa --threads 4 -o inclusive.all_snps.norm.vcf.gz inclusive.all_snps.vcf.gz
tabix -p vcf cohort.norm.vcf.gz

plink2 --vcf balanced.all_snps.norm.vcf.gz \
       --set-all-var-ids @:#:\$r:\$a \
       --new-id-max-allele-len 100 \
       --make-pgen \
       --out balanced_pgen


plink2 --pfile balanced_pgen \
  --maf 0.02 \
  --geno 0.05 \
  --mind 0.05 \
  --snps-only \
  --make-pgen \
  --out balanced_qc_refined
