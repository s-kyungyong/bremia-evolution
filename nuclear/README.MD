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



bcftools mpileup \
  -f /quobyte/fzmichelgrp/skyungyong/01.Bremia-GenoPheno/0000.Reference/SF5.reference.fa \
  -b bam.list \
  -a FORMAT/DP,FORMAT/AD,FORMAT/SP \
  --threads 64 \
  -Ou | \
bcftools call \
  -mv \
  -Oz \
  --threads 64 \
  -o cohort.raw.vcf.gz

