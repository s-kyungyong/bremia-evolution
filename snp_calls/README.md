
# Detecting SNPs

## Data availability 


## Software version

```
fastqc v0.12.1
multiqc v1.33
fastp v1.1.0
bwa v2.3
samtools v1.23
picard v3.4.0
---

### 1. Read trimming

**📥 Inputs**
• `R1`: Raw read pair 1
• `R2`: Raw read pair 2

**📥 Outputs**
• `trimmed R1`: "trimmed/trimmed_${R1}"
• `trimmed R2`: "trimmed/trimmed_${R2}"

⚙️ **Download RNA-seq datasets from NCBI**  
```
out1="trimmed/trimmed_${R1}"
out2="trimmed/trimmed_${R2}"

fastp \
  -i "$R1" -I "$R2" \
  -o "$out1" -O "$out2" \
  -w "$THREADS" \
  --detect_adapter_for_pe \
  --trim_poly_g \
  --cut_tail --cut_window_size 4 --cut_mean_quality 15 \
  --length_required 40
```

### 2. Read alignment

**📥 Inputs**
• `trimmed R1`: "trimmed/trimmed_${R1}"
• `trimmed R2`: "trimmed/trimmed_${R2}"

**📥 Outputs**
• `trimmed R1`: "trimmed/trimmed_${R1}"
• `trimmed R2`: "trimmed/trimmed_${R2}"

```
# ${r1} = trimmed R1
# ${r2} = trimmed R2
bwa-mem2 mem -t "$THREADS" "$ref" "$r1" "$r2" 2> "$log" | \
samtools sort -@ "$THREADS" -o "$bam" - 2>> "$log"

# 2. Index the BAM
samtools index -@ "$THREADS" "$bam" 2>> "$log"

# 3. Generate statistics
samtools flagstat -@ "$THREADS" "$bam" > "$stats" 2>> "$log"
```
