# Loss-of-heterozygosity analyses

## Data availability

Primary inputs and joint variant calls are deposited on [Zenodo](https://doi.org/10.5281/zenodo.21223912):

- [`BlacSF5-v10.2.fasta`](https://doi.org/10.5281/zenodo.21223912): nuclear reference assembly used for read alignment and variant calling
- [`SF5_mitochondria.fasta`](https://doi.org/10.5281/zenodo.21223912): mitochondrial reference combined with the nuclear assembly during alignment
- [`nuclear.raw.vcf.gz`](https://doi.org/10.5281/zenodo.21223912): joint nuclear variant calls used as input for SNP filtering


## Software

```text
PLINK v1.9.0-b.8
manta v1.6.0
samtools v1.23.1
bcftools v1.23.1
mosdepth v0.3.10
```
---

## 1. Identify low-divergence groups

**Inputs**

- `nuclear.raw.biallelic.filtered.vcf.gz`: filtered biallelic nuclear SNP dataset

**Outputs**

- `isolate_ibs.mdist.id`: sample identifiers for the distance matrix
- `isolate_ibs.mdist`: square pairwise \(1-\mathrm{IBS}\) distance matrix
- `poppr_dummy.vcf.gz`: thinned VCF used to initialize the `poppr` object
- `ldg_cutoff_summary.tsv`: numbers and sizes of groups across tested distance thresholds
- `LDG.list`: isolate-to-LDG assignments used by downstream analyses

Calculate genome-wide pairwise distances and create a small VCF containing the same isolates:

```bash
plink \
  --vcf nuclear.raw.biallelic.filtered.vcf.gz \
  --distance square 1-ibs \
  --out isolate_ibs

plink \
  --vcf nuclear.raw.biallelic.filtered.vcf.gz \
  --double-id \
  --geno 0.01 \
  --thin-count 5000 \
  --recode vcf-iid bgz \
  --out poppr_dummy
```

Assign isolates to LDGs using complete-linkage clustering with a \(1-\mathrm{IBS}\) threshold of 0.044:

```bash
Rscript find_low_divergence_group.R
```
---

## 2. Define confidently mappable windows

**Inputs**

- `*.dedup.sorted.bam`: deduplicated read alignments
- corresponding BAM indexes (`*.bam.bai`)
- combined SF5 reference used for alignment

**Outputs**

- `*.filtered.bam` and `*.filtered.bam.bai`: mapping-quality- and flag-filtered alignments
- `mosdepth_1kb/*.mosdepth.regions.bed.gz`: mean depth in 1-kb windows
- `mosdepth_1kb/*.mosdepth.thresholds.bed.gz`: numbers of bases meeting the 1×, 5×, and 10× thresholds
- `confident_windows_1kb/*.window_classes_1kb.bed`: per-isolate strict, soft, and hard window classifications
- `mosdepth_1kb_confident_summary.tsv`: combined per-isolate coverage summary

Filter alignments and calculate depth in 1-kb windows:

```bash
samtools view \
  -@ "${threads}" \
  -b \
  -q 30 \
  -F 3844 \
  -o "${outbam}" \
  "${inbam}"

samtools index -@ "${threads}" "${outbam}"

mosdepth \
  -n \
  --by 1000 \
  --thresholds 1,5,10 \
  --threads "${threads}" \
  "${prefix}" \
  "${outbam}"
```

Classify windows using normalized coverage and the fraction of bases with at least 10× depth:

```bash
python3 define_windows.py \
  --input_dir mosdepth_1kb \
  --output_dir confident_windows_1kb \
  --summary mosdepth_1kb_confident_summary.tsv \
  --regions_glob "*.mosdepth.regions.bed.gz" \
  --threshold_suffix ".mosdepth.thresholds.bed.gz" \
  --threshold_label 10X \
  --normalization_min_fraction 0.1 \
  --strict_lower_fraction 0.8 \
  --strict_upper_fraction 1.2 \
  --soft_lower_fraction 0.7 \
  --soft_upper_fraction 1.3 \
  --min_fraction_10x 0.5 \
  --atomic_window_bp 1000
```

---

## 3. Calculate directional allele-balance shifts

**Inputs**

- `nuclear.raw.vcf.gz` and `nuclear.raw.vcf.gz.tbi`: joint nuclear variant calls containing allele-depth fields
- `LDG.list`: isolate-to-LDG assignments from Section 1
- `confident_windows_1kb/*.window_classes_1kb.bed`: per-isolate window classifications from Section 2

**Outputs**

For each LDG:

- `directional_shifts/LDG*.pair_ab_bins.tsv.gz`: pairwise allele-balance summaries
- `directional_shifts/LDG*.directional_shift_bins.tsv.gz`: classified directional-shift bins
- `directional_shifts/LDG*.directional_shift_tracks.tsv`: provisional directional tracks
- `directional_shifts/LDG*.directional_shift_parameters.tsv`: analysis parameters

For every multi-isolate LDG, calculate pairwise differences in median allele balance in 3-kb summary bins. Genotypes require depth of at least 15, and candidate bins require at least 10 informative sites.

```bash
awk 'NR > 1 && $2 != "Singleton" {print $2}' LDG.list |
  sort -u |
  while read -r LDG; do
    python3 make_directional_bins.py \
      --vcf nuclear.raw.vcf.gz \
      --metadata LDG.list \
      --sample-column Identifier \
      --lineage-column LDG \
      --window-class-dir confident_windows_1kb \
      --output-prefix "directional_shifts/${LDG}" \
      --lineage "${LDG}" \
      --summary-bin-bp 3000 \
      --min-depth 15 \
      --min-informative-sites 10 \
      --seed-min-abs-median-dmab 0.10 \
      --seed-min-directional-consistency 0.75 \
      --soft-min-abs-median-dmab 0.08 \
      --soft-min-directional-consistency 0.65 \
      --max-track-gap-bp 10000 \
      --max-hard-run-bp 2000 \
      --bcftools-threads 8
  done
```

---

## 4. Fit pairwise LOH HMMs

**Inputs**

- `LDG.list`: isolate-to-LDG assignments
- `directional_shifts/LDG*.directional_shift_bins.tsv.gz`: classified directional-shift bins from Section 3

**Outputs**

For each within-LDG isolate pair:

- `*.hmm_model_comparison.tsv`: fitted candidate-model comparison
- `*.hmm_parameters.tsv`: selected-model parameters
- `*.hmm_input_bins.tsv.gz`: bins supplied to the HMM
- `*.hmm_bins.tsv.gz`: posterior state probabilities by bin
- `*.hmm_tracks.tsv`: refined LOH-compatible tracks
- `*.hmm_state_diagnostics.tsv`: state-identifiability diagnostics

Fit the pair-specific HMM to every within-LDG isolate pair:

```bash
mkdir -p loh_hmm_pairwise

awk 'NR > 1 && $2 != "Singleton" {print $1, $2}' LDG.list |
  sort -k2,2 -k1,1 |
  awk '
  {
      sample[$2, ++count[$2]] = $1
      groups[$2] = 1
  }
  END {
      for (group in groups)
          for (i = 1; i <= count[group]; i++)
              for (j = i + 1; j <= count[group]; j++)
                  print group, sample[group, i], sample[group, j]
  }' |
  while read -r LDG sample_a sample_b; do
    mkdir -p "loh_hmm_pairwise/${LDG}"

    python3 fit_loh_hmm.py \
      --directional-bins "directional_shifts/${LDG}.directional_shift_bins.tsv.gz" \
      --lineage "${LDG}" \
      --sample-a "${sample_a}" \
      --sample-b "${sample_b}" \
      --output-prefix "loh_hmm_pairwise/${LDG}/${LDG}_${sample_a}_vs_${sample_b}" \
      --initial-bg-duration-grid 50,200,1000 \
      --prescreen-iterations 3 \
      --prescreen-keep 2 \
      --posterior-threshold 0.90 \
      --max-missing-gap-bp 15000
  done
```

---

## 5. Aggregate LOH-compatible tracks

**Inputs**

- `karyotype.tsv`: isolate metadata containing `Identifier`, `Karyon`, and `LDG`
- `loh_hmm_pairwise/LDG*/*.hmm_tracks.tsv`: pairwise LOH-compatible tracks from Section 4
- `SF5.reference.fa.fai`: chromosome sizes from the indexed SF5 reference

**Outputs**

- `karyogram/homokaryon.canonical_events.tsv`: aggregated LDG-level events and their carriers
- `karyogram/homokaryon.ldg_eligibility.tsv`: LDG inclusion and completion summary
- `karyogram/homokaryon.karyogram_bins.tsv`: LDG-weighted event frequencies by genomic bin
- `karyogram/homokaryon.summary_stats.tsv`: aggregate analysis statistics
- `karyogram/homokaryon.karyogram.pdf`: Figure 7B karyogram

[`aggregate_loh_karyogram.R`](aggregate_loh_karyogram.R) combines pairwise HMM tracks into LDG-level canonical events while preventing LDGs with more isolate pairs from contributing disproportionate weight. The input karyotype table must contain `Identifier`, `Karyon`, and `LDG` columns.

```bash
Rscript aggregate_loh_karyogram.R \
  --karyotype karyotype.tsv \
  --tracks-dir loh_hmm_pairwise/ \
  --karyon-class Homokaryon \
  --chrom-sizes SF5.reference.fa.fai \
  --merge-gap-bp 5000 \
  --karyogram-bin-bp 100000 \
  --exclude-ldg LDG12,LDG26,LDG30 \
  --output-prefix karyogram/homokaryon
```

---

## 6. Identify structural-variant breakpoints

**Inputs**

- deduplicated BAM and BAM-index files for isolates `115`, `12165`, `74`, and `11009`
- the indexed combined SF5 reference
- `manta/<isolate>/results/variants/diploidSV.vcf.gz`: per-isolate Manta calls

**Outputs**

- `compared_isolates.manta.breakpoints.tsv`: combined, sample-labeled structural-variant breakpoint table used in Section 7

Manta was run separately for the isolate pairs used to examine interruptions between LOH-compatible tracks. 

```bash
configManta.py \
  --bam 12165.dedup.sorted.bam \
  --referenceFasta reference.fa \
  --runDir manta/12165

manta/12165/runWorkflow.py" -m local -j 20
```

Convert the single-isolate Manta VCFs to the combined breakpoint table accepted by the chromosome plotting script:

```bash
python3 manta_vcf_to_breakpoints.py \
  --input 115=manta/115/results/variants/diploidSV.vcf.gz \
  --input 12165=manta/12165/results/variants/diploidSV.vcf.gz \
  --input 74=manta/74/results/variants/diploidSV.vcf.gz \
  --input 11009=manta/11009/results/variants/diploidSV.vcf.gz \
  --output compared_isolates.manta.breakpoints.tsv
```

The output retains breakpoint confidence intervals, filtering status, precision, genotype quality, and paired-read and split-read support.
---
## 7. Plot chromosome-level LOH profiles

**Inputs**

- pair-specific `*.hmm_bins.tsv.gz` and `*.hmm_tracks.tsv` files from Section 4
- `mosdepth_1kb_confident_summary.tsv` and `confident_windows_1kb/*.window_classes_1kb.bed` from Section 2
- `compared_isolates.manta.breakpoints.tsv` from Section 6 when breakpoint annotations are requested

**Outputs**

- chromosome-level LOH profile PDFs for Figures 7C, 7D, and S11
- `*.breaks.tsv`: classifications of interruptions within refined LOH-compatible tracks
- `*.breaks.summary.tsv`: counts of retained structural-variant breakpoints and classified interruptions

[`plot_pair_loh_ab_chromosome.R`](plot_pair_loh_ab_chromosome.R) plots normalized coverage, HMM posterior probability, relative allele-balance shift, refined LOH-compatible tracks, and optional structural-variant or mapping-break annotations.

Figure 7C:

```bash
Rscript plot_pair_loh_ab_chromosome.R \
  --hmm-bins loh_hmm_pairwise/LDG5/LDG5_115_vs_12165.hmm_bins.tsv.gz \
  --hmm-tracks loh_hmm_pairwise/LDG5/LDG5_115_vs_12165.hmm_tracks.tsv \
  --coverage-summary mosdepth_1kb_confident_summary.tsv \
  --window-class-dir confident_windows_1kb \
  --sv-breakpoints compared_isolates.manta.breakpoints.tsv \
  --isolate 115 \
  --comparator 12165 \
  --chromosome Chr12 \
  --sv-min-alt-support 5 \
  --sv-min-split-support 5 \
  --sv-require-pass FALSE \
  --sv-require-precise TRUE \
  --sv-buffer-bp 5000 \
  --mapping-gap-bp 10000 \
  --mapping-buffer-bp 5000 \
  --break-max-gap-bp 0 \
  --coverage-smooth-windows 1 \
  --output LDG5_115_vs_12165.Chr12.pdf
```

Figure 7D:

```bash
Rscript plot_pair_loh_ab_chromosome.R \
  --hmm-bins loh_hmm_pairwise/LDG19/LDG19_12174_vs_12184.hmm_bins.tsv.gz \
  --hmm-tracks loh_hmm_pairwise/LDG19/LDG19_12174_vs_12184.hmm_tracks.tsv \
  --coverage-summary mosdepth_1kb_confident_summary.tsv \
  --window-class-dir confident_windows_1kb \
  --isolate 12174 \
  --comparator 12184 \
  --chromosome Chr12 \
  --coverage-smooth-windows 1 \
  --output LDG19_12174_vs_12184.Chr12.pdf
```
---
## 8. Compare overlapping LOH-compatible regions

**Inputs**

- `nuclear.raw.vcf.gz` and `nuclear.raw.vcf.gz.tbi`: joint nuclear variant calls
- `karyogram/homokaryon.canonical_events.tsv`: canonical LOH-compatible events from Section 5
- `confident_windows_1kb/*.window_classes_1kb.bed`: per-isolate window classifications from Section 2

**Outputs**

- `results/loh_pairwise.tract_<isolate>.bed`: canonical event intervals carried by each focal isolate
- `results/loh_pairwise.overlap_115_12174.bed`: overlap between the two focal isolates’ canonical events
- `results/loh_pairwise.<sample_a>_vs_<sample_b>.sites.tsv.gz`: jointly callable site-level genotype data
- `results/loh_pairwise.summary.tsv`: genotype-category summaries by pair and region
- `results/loh_pairwise.summary_by_class_pair.tsv`: summaries stratified by coverage-class pairing
- `results/chr12_windowed_ibs.pdf`: Figure 7E
- `results/chr12_windowed_ibs.windowed_ibs.tsv`: plotted window-level \(1-\mathrm{IBS}\) values

[`calculate_windowed_ibs.py`](calculate_windowed_ibs.py) extracts jointly callable SNPs, classifies pairwise genotype differences, and writes site-level data for the within-LDG and between-LDG comparisons. It also derives the overlap between the canonical LOH-compatible events carried by isolates 115 and 12174.

```bash
python3 calculate_windowed_ibs.py \
  --vcf nuclear.raw.vcf.gz \
  --region Chr12 \
  --loh-track karyogram/homokaryon.canonical_events.tsv \
  --carrier 115,12174 \
  --pair 115:12165 \
  --pair 115:12174 \
  --window-class-dir confident_windows_1kb \
  --coverage-classes strict,soft \
  --matched-class-only \
  --min-genotype-depth 15 \
  --min-hom-allele-fraction 0.90 \
  --min-het-allele-depth 2 \
  --write-site-level \
  --output-prefix results/loh_pairwise
```

Plot pairwise \(1-\mathrm{IBS}\) in 10-kb windows containing at least 50 jointly callable SNPs:

```bash
Rscript plot_windowed_ibs.R \
  --sites-a results/loh_pairwise.115_vs_12165.sites.tsv.gz \
  --sites-b results/loh_pairwise.115_vs_12174.sites.tsv.gz \
  --label-a "115 vs. 12165 (within LDG5)" \
  --label-b "115 vs. 12174 (LDG5 vs LDG19)" \
  --shade-bed results/loh_pairwise.overlap_115_12174.bed \
  --shade-label "Shared LOH-compatible sequence" \
  --window-bp 10000 \
  --min-sites-per-window 50 \
  --xlim-mb 0,6.1 \
  --out results/chr12_windowed_ibs.pdf
```

This produces Figure 7E and the genotype-category summaries used to compare opposite homozygous alleles inside the overlapping regions.

[`make_shared_loh_core.py`](make_shared_loh_core.py) provides an additional comparator-support-based reconstruction of the shared LOH core directly from pairwise HMM tracks. It was used as a diagnostic check of the overlap but is not required to generate Figure 7E.

Figure 7A is generated from the annotated NeighborNet workflow documented in [`nuclear/`](../nuclear/). Figures 7B-E are reproduced by the scripts in this directory.
