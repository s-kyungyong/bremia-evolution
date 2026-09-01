# Mitochondrial analyses

## Data availability

The following files are available from [Zenodo](https://doi.org/10.5281/zenodo.21223912):

- `BlacSF5-v10.2.fasta`
- `SF5_mitochondria.fasta`
- `mitochondria.raw.vcf.gz`

## Software versions

```text
bcftools v1.23.1
raxml-ng v2.0.0
plink 2.0.0-a.6.9LM
mosdepth v0.3.10
```

## 1. Sample assessment

**Input**

- `*.dedup.sorted.bam`: duplicate-marked read alignments

Generate mitochondrial coverage summaries for each isolate:

```bash
for folder in */; do
  sample="${folder%/}"
  mosdepth \
    -Q 20 \
    --fast-mode \
    -t 4 \
    "$sample/$sample" \
    "$sample/$sample.dedup.sorted.bam"
done
```

Extract mean mitochondrial coverage:

```bash
for folder in */; do
  sample="${folder%/}"

  awk -v name="$sample" '
    $1 == "mitochondria" {
      mean_cov = $4
    }
    END {
      print name "\t" mean_cov
    }
  ' "$folder/$sample.mosdepth.summary.txt"
done
```

Calculate the fraction of the mitochondrial genome covered at ≥10×:

```bash
for file in */*.per-base.bed.gz; do
  sample=$(basename "$(dirname "$file")")

  zcat "$file" | \
    awk -v name="$sample" '
      $1 == "mitochondria" {
        length = $3 - $2
        genome += length
        if ($4 >= 10) covered += length
      }
      END {
        if (genome > 0)
          print name "\t" covered / genome
        else
          print name "\tNA"
      }
    '
done
```

<p align="center">
  <img width="563" height="557" alt="Mitochondrial sequencing depth and breadth" src="https://github.com/user-attachments/assets/7e6da6d9-d427-46db-b68e-d4e26a47888a" />
</p>

```text
Minimum coverage: 197×
Median coverage: 2,345×
Mean coverage: 3,633×
Minimum breadth: 0.780
Median breadth: 0.912
Mean breadth: 0.907
```

## 2. Variant calling

**Inputs**

- `bam.list`: paths to duplicate-marked BAM files, one per line
- `reference.fa`: combined SF5 nuclear and mitochondrial reference

**Output**

- `mitochondria.raw.vcf.gz`: raw mitochondrial variant calls

```bash
bcftools mpileup \
  -f reference.fa \
  -r mitochondria \
  -b bam.list \
  -a FORMAT/DP,FORMAT/AD,FORMAT/SP \
  --threads 8 \
  -Ou \
  2> mpileup.mitochondria.log | \
bcftools call \
  -mv \
  -Oz \
  --ploidy 1 \
  --threads 8 \
  -o mitochondria.raw.vcf.gz \
  2> call.mitochondria.log

bcftools index -t mitochondria.raw.vcf.gz
```

## 3. VCF processing

**Input**

- `mitochondria.raw.vcf.gz`: raw mitochondrial variant calls

**Output**

- `mitochondria.filtered.vcf.gz`: filtered mitochondrial SNPs

```bash
bcftools view \
  -v snps \
  mitochondria.raw.vcf.gz \
  -Ou | \
bcftools filter \
  -e 'QUAL<30' \
  -Ou | \
bcftools view \
  -i 'F_MISSING<0.3' \
  -Oz \
  -o mitochondria.filtered.vcf.gz

bcftools index -t mitochondria.filtered.vcf.gz
```

## 4. Phylogenetic analysis

**Input**

- `mitochondria.filtered.vcf.gz`: filtered mitochondrial SNPs

**Outputs**

- `mitochondria.filtered.min4.phy`: PHYLIP alignment
- `mt_GTR_ASC_all.*`: RAxML-NG output files

```bash
vcf2phylip.py --input mitochondria.filtered.vcf.gz  # 355 sites

raxml-ng \
  --all \
  --msa mitochondria.filtered.min4.phy \
  --model GTR+ASC_LEWIS \
  --tree pars{20},rand{20} \
  --bs-trees 500 \
  --prefix mt_GTR_ASC_all \
  --threads auto
```

## 5. PCA

**Input**

- `mitochondria.filtered.vcf.gz`: filtered mitochondrial SNPs

**Outputs**

- `mito.pca.eigenval`: eigenvalues
- `mito.pca.eigenvec`: eigenvectors

```bash
plink2 \
  --vcf mitochondria.filtered.vcf.gz \
  --allow-extra-chr \
  --make-bed \
  --out mito

plink2 \
  --bfile mito \
  --allow-extra-chr \
  --pca \
  --out mito.pca
```
