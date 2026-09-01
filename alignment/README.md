# Read processing and alignment

## Data availability

Raw sequencing datasets are available through [NCBI BioProject PRJNA387192](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA387192). This BioProject also contains reads from other studies; the isolates included in this study are identified in the [genotype metadata](../data/genotype_metadata.txt).

The following reference sequences are available from [Zenodo](https://doi.org/10.5281/zenodo.21223912):

- `BlacSF5-v10.2.fasta` — SF5 nuclear genome
- `SF5_mitochondria.fasta` — SF5 mitochondrial genome

## Software versions

```text
fastp v1.0.1
bwa-mem2 v2.2.1
samtools v1.23.1
Picard v3.0.0
```

## Workflow

The commands below use shell variables so that they can be applied to each sequencing dataset and isolate.

### 1. Prepare the combined reference

The SF5 nuclear and mitochondrial assemblies were concatenated before indexing.

**Inputs**

- `BlacSF5-v10.2.fasta`
- `SF5_mitochondria.fasta`

**Output**

- `reference.fa`

```bash
cat BlacSF5-v10.2.fasta SF5_mitochondria.fasta > reference.fa

bwa-mem2 index -p Bremia reference.fa
samtools faidx reference.fa
```

### 2. Trim paired-end reads

**Inputs**

- `r1`: raw read pair 1
- `r2`: raw read pair 2

**Outputs**

- `out1`: trimmed read pair 1
- `out2`: trimmed read pair 2
- `fastp_json`: machine-readable trimming report
- `fastp_html`: HTML trimming report

```bash
out1="trimmed/trimmed_${r1}"
out2="trimmed/trimmed_${r2}"

fastp \
  -i "$r1" -I "$r2" \
  -o "$out1" -O "$out2" \
  -w "$THREADS" \
  --detect_adapter_for_pe \
  --trim_poly_g \
  --cut_tail --cut_window_size 4 --cut_mean_quality 15 \
  --length_required 40 \
  --json "$fastp_json" \
  --html "$fastp_html"
```

### 3. Align each sequencing dataset

Each sequencing dataset was aligned separately to the combined nuclear–mitochondrial reference. The resulting alignments were coordinate-sorted and indexed.

**Inputs**

- `r1`: trimmed read pair 1
- `r2`: trimmed read pair 2
- `reference.fa`: combined reference

**Outputs**

- `raw_bam`: coordinate-sorted BAM
- `raw_bam.bai`: BAM index

```bash
bwa-mem2 mem -t "$THREADS" Bremia "$r1" "$r2" 2> "$log" | \
  samtools sort -@ "$THREADS" -o "$raw_bam" - 2>> "$log"

samtools index -@ "$THREADS" "$raw_bam" 2>> "$log"
```

### 4. Merge multiple datasets per isolate

When more than one sequencing dataset was available for an isolate, the coordinate-sorted BAM files were merged before downstream processing. This step was omitted for isolates represented by a single dataset.

```bash
samtools merge \
  -@ "$THREADS" \
  -o "$merged_bam" \
  "${isolate_bams[@]}"

samtools index -@ "$THREADS" "$merged_bam"
```

After merging, all reads from an isolate were assigned the same isolate-level read group. For isolates represented by a single dataset, `input_bam` refers directly to the aligned BAM.

```bash
samtools addreplacerg \
  -@ "$THREADS" \
  -r "ID:$sample" \
  -r "SM:$sample" \
  -r "LB:$sample" \
  -r "PL:ILLUMINA" \
  -o "$rg_bam" \
  "$input_bam"

samtools index -@ "$THREADS" "$rg_bam"
```

### 5. Mark duplicate reads

Duplicates were marked after isolate-level alignments had been prepared.

**Input**

- `rg_bam`: isolate-level alignment with read-group information

**Outputs**

- `dedup_bam`: duplicate-marked BAM
- `dedup_bam.bai`: BAM index
- `dedup_metrics`: Picard duplicate metrics

```bash
picard MarkDuplicates \
  I="$rg_bam" \
  O="$dedup_bam" \
  M="$dedup_metrics" \
  CREATE_INDEX=true \
  VALIDATION_STRINGENCY=SILENT \
  2>> "$log"
```

Duplicate reads were marked rather than removed. Downstream tools were configured to ignore reads carrying the duplicate flag when appropriate.

### 6. Alignment quality assessment

Basic mapping and alignment statistics can be generated for each duplicate-marked BAM as follows:

```bash
samtools flagstat \
  -@ "$THREADS" \
  "$dedup_bam" > "$flagstat_output"

samtools stats \
  -@ "$THREADS" \
  "$dedup_bam" > "$stats_output"

samtools idxstats \
  "$dedup_bam" > "$idxstats_output"
```
