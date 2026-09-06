# Loss-of-heterozygosity analyses

This directory contains the workflow used to identify low-divergence groups (LDGs) and detect chromosome-scale, LOH-compatible allele-balance shifts among closely related isolates.

## Data availability

The joint and filtered nuclear VCF files used by this workflow were generated as described in [`nuclear/`](../nuclear/). Deduplicated read alignments were generated as described in [`alignment/`](../alignment/). Large input files and derived analysis outputs are available through [Zenodo](https://doi.org/10.5281/zenodo.21223912).

## Software

```text
PLINK v1.9.0-b.8
samtools
bcftools v1.23.1
mosdepth v0.3.10
R with poppr, adegenet, vcfR, and ggplot2
Python 3 with numpy, pandas, scipy, and numba
```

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

## 2. Define confidently mappable windows

**Inputs**

- `*.dedup.sorted.bam`: deduplicated read alignments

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

The script writes one `*.window_classes_1kb.bed` file per isolate and a combined coverage summary.

## 3. Calculate directional allele-balance shifts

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

For each LDG, the script writes pairwise allele-balance bins, classified directional-shift bins, provisional directional tracks, and a parameter table.

## 4. Fit pairwise LOH HMMs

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

Each comparison produces model-comparison and parameter tables, HMM input and posterior bins, state diagnostics, and the final LOH-compatible track calls.

## 5. Reproduce Figure 7

The final R plotting script used to aggregate LOH-compatible tracks and generate the Figure 7 panels has not yet been deposited. This section will be completed after that script is recovered from the cluster.

## Derived outputs

The workflow produces:

- isolate assignments to LDGs;
- per-isolate coverage and mappability classifications;
- pairwise directional allele-balance summaries;
- HMM model fits and posterior probabilities;
- chromosome-scale LOH-compatible track calls.
