
# Read processing and alignment

## Data availability 
Raw sequencing datasets are available in [NCBI](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA387192). 
Note that this BioProject contains reads from other studies. Please refer to the [metadata](../data/genotype_metadata.txt) to download samples from this study.  
  
The following files are available in [Zenodo](https://doi.org/10.5281/zenodo.21223912).  
• `BlacSF5-v10.2.fasta`  
• `SF5_mitochondria.fasta`  

## Software version

```
fastp v1.0.1
bwa v2.2.1
samtools v1.23.1
picard v3.0.0
```
---

### 1. Read trimming

**📥 Inputs**  
• `r1`: raw read pair 1  
• `r2`: raw read pair 2  

**📥 Outputs**  
• `out1`: trimmed read pair 1  
• `out2`: trimmed read pair 2  

  
⚙️⚙️⚙️ 
```
out1="trimmed/trimmed_${r1}"
out2="trimmed/trimmed_${r2}"

fastp \
  -i "$r1" -I "$r2" \
  -o "$out1" -O "$out2" \
  -w "$THREADS" \
  --detect_adapter_for_pe \
  --trim_poly_g \
  --cut_tail --cut_window_size 4 --cut_mean_quality 15 \
  --length_required 40
```
---
### 2. Read alignment  

**📥 Inputs**  
• `r1`: trimmed read pair 1  
• `r2`: trimmed read pair 2  
• `reference.fa`: BlacSF5-v10.2.fasta (SF5 nuclear genome) + SF5_mitochondria.fasta (SF5 mitochondrial genome)

**📥 Outputs**  
• `*.bam`: alignment outputs  
• `*.sorted.bam`: coordinate-sorted alignment files
• `*.sorted.bam.bai`: BAM index files
  
⚙️⚙️⚙️ 
```
bwa-mem2 index -p Bremia reference.fa
bwa-mem2 mem -t "$THREADS" Bremia "$r1" "$r2" 2> "$log" | \
samtools sort -@ "$THREADS" -o "$raw_bam" - 2>> "$log"
samtools index -@ "$THREADS" "$raw_bam" 2>> "$log"
```
---
### 3. Duplicate marking  

For merged bam files, the same read group was assigned to all reads, and this step was run.   

**📥 Inputs**  
• `*.bam`: read alignments

**📥 Outputs**  
• `*.dedup.sorted.bam`: deduplicated read alignments

  
⚙️⚙️⚙️ 
```
picard MarkDuplicates \
  I="$raw_bam" \
  O="$dedup_bam" \
  M="$dedup_metrics" \
  CREATE_INDEX=true \
  VALIDATION_STRINGENCY=SILENT \
  2>> "$log"
```


