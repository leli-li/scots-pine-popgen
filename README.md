# Scots Pine Population Genetics: A Hands-on Introduction
This project explores genetic variation among Scots pine (*Pinus sylvestris*) samples from four sampling sites using publicly available target-capture SNP data. It is a hands-on introduction to population genetics and population genomics, from genotype quality control (QC) to principal component analysis (PCA) and pairwise Hudson FST.

The workflow below documents the commands, key parameters, and reasons for analytical decisions. It is intended for readers new to population genetics, with basic familiarity with the command line.

**Current status:** Technical QC, main-panel PCA, pairwise Hudson FST, within-site SNP-panel heterozygosity and PCA sensitivity analyses are complete.

## Workflow overview
```mermaid
flowchart TD
    A["Public Scots pine target-capture VCF"] --> B["Subset: 64 samples, 89,903 SNPs"]
    B --> C["Genotype-level masking"]
    C --> D["Variant → sample → variant missingness filtering"]
    D --> E["Final QC: 56 samples, 59,364 variants"]
    E --> F["Main panel: MAF ≥ 0.05 — 2,379 SNPs"]
    E --> G["Sensitivity panel: MAF ≥ 0.01 — 16,274 SNPs"]
    F --> H["LD pruning: 1,534 SNPs"]
    H --> I["Main PCA"]
    F --> J["Pairwise Hudson FST"]
    F --> N["Within-site SNP-panel heterozygosity"]
    F --> K["Unpruned PCA"]
    G --> L["LD pruning + PCA"]
    I --> M["PCA geometry comparison"]
    K --> M
    L --> M
    classDef qc fill:#dbeafe,stroke:#64748b,color:#172554;
    classDef done fill:#dcfce7,stroke:#51845a,color:#14532d;
    class B,C,D,E qc;
    class I,J,K,L,M,N done;
```

## Data and sampling design
The source data are from the [GenTree gene sequence variation dataset](https://doi.org/10.57745/DV2X0M) (Pyhäjärvi et al., 2023, version 3). The first 16 sample IDs in VCF order from each of four sampling sites were selected before downstream analysis. This is a deterministic learning subset, not random sampling or a representative national sampling design.

| Sampling site | Initial samples | After QC |
|---|---:|---:|
| DE_PS_11 | 16 | 15 |
| ES_PS_02 | 16 | 14 |
| IT_PS_08 | 16 | 14 |
| NO_PS_16 | 16 | 13 |
| **Total** | **64** | **56** |

These labels refer to sampling sites, not entire national populations. The data represent targeted genomic regions rather than randomly sampled genome-wide neutral markers.

## Current results
### Main PCA
PCA summarizes major patterns of sample-level genotype variation. The main PCA uses 1,534 LD-pruned SNPs (minor allele frequency, MAF ≥ 0.05). IT_PS_08 and ES_PS_02 form distinct groups in PC1–PC2, while DE_PS_11 and NO_PS_16 largely overlap. The axes are labelled by PC number because the first ten eigenvalues alone do not provide the total variance denominator.

![PC1 vs PC2 of the LD-pruned main SNP panel](figures/maf05_pca_PC1_PC2.png)

### Pairwise Hudson FST
FST describes allele-frequency differentiation between predefined sampling sites. Here the unpruned MAF 0.05 panel (2,379 input SNPs) is used.

| Sampling site 1 | Sampling site 2 | Hudson FST |
|---|---|---:|
| DE_PS_11 | ES_PS_02 | 0.0510465 |
| DE_PS_11 | IT_PS_08 | 0.0735994 |
| DE_PS_11 | NO_PS_16 | -0.000303616 |
| ES_PS_02 | IT_PS_08 | 0.0894652 |
| ES_PS_02 | NO_PS_16 | 0.0549596 |
| IT_PS_08 | NO_PS_16 | 0.0798737 |

![Pairwise Hudson FST heatmap](figures/maf05_pairwise_fst.png)

The slightly negative DE_PS_11–NO_PS_16 estimate is retained and interpreted as approximately zero differentiation for this panel. This is consistent with the substantial overlap in PC1–PC2, although PCA and FST describe different aspects of genetic variation. These are exploratory estimates, not significance tests, percentages of genetic distance, divergence times or migration rates. Uncertainty has not yet been quantified. Neither analysis establishes adaptation, ancestry or migration history.

## Step-by-step workflow
Run the commands in Bash from the repository root, one section at a time. The raw data and intermediate results are not bundled; download the source files and generate the required outputs before running the plotting scripts. The recorded environment is platform-specific in part; the GSL build pin may require adjustment on another platform. The reorganized workflow has not been independently rerun end to end.

### Environment management

#### Check dependencies and tools
```bash
cat environment.yml
```

```yaml
name: forest-popgen
channels:
  - conda-forge
  - bioconda
dependencies:
  - python=3.12
  - bcftools=1.22
  - plink2=2.0.0a7.post13
  - numpy=2.3
  - pandas=2.3
  - matplotlib=3.10
  - scipy=1.18.1
  - gsl=2.7=h6e638da_0
```

#### Create and activate the Conda environment
```bash
conda env create --prefix ./env --file environment.yml
conda activate ./env
```

#### Check executable paths
```bash
command -v python bcftools plink2
bcftools --version
plink2 --version
```

#### Create directories
```bash
mkdir -p results/00_subset results/01_qc/01_baseline results/01_qc/02_masking results/01_qc/03_missingness results/02_panels results/03_main/01_pca results/03_main/02_fst
```

### Download source data
```bash
mkdir -p data/source
```

Download `PS_GM_v5.3.1.vcf.gz` and its corresponding `.tbi` index into `data/source/` from the [version 3 dataset record](https://entrepot.recherche.data.gouv.fr/dataset.xhtml?persistentId=doi:10.57745/DV2X0M&version=3.0). These are the Scots pine (*Pinus sylvestris*) targeted-sequencing data.

#### Check file integrity

Copy the recorded MD5 checksum from the dataset website. Decompression is not necessary. The command uses `md5sum` (install it if it is not available).

```bash
echo "c2cca82b91426b837a2616ee48013251  data/source/PS_GM_v5.3.1.vcf.gz" | md5sum -c
gzip -tv data/source/PS_GM_v5.3.1.vcf.gz
```

### 01 Extract a subset

#### Extract sample IDs
```bash
bcftools query -l  data/source/PS_GM_v5.3.1.vcf.gz > results/00_subset/sample_ids.txt
```

#### Count samples by sampling site
```bash
cat results/00_subset/sample_ids.txt| cut -d "_" -f 1,2,3 | sort | uniq -c
```

```text
  23 CH_PS_05
  22 CH_PS_06
  22 DE_PS_11
  18 DE_PS_12
  19 ES_PS_01
  22 ES_PS_02
   9 FI_PS_18
  10 FI_PS_19
  20 FR_PS_03
  24 FR_PS_04
  20 GB_PS_13
  19 GB_PS_14
  18 GR_PS_09
  13 GR_PS_10
  17 IT_PS_07
  21 IT_PS_08
  19 LT_PS_20
  19 LT_PS_21
  17 NO_PS_15
  19 NO_PS_16
   8 RU_PS_22
  17 RU_PS_23
  15 SE_PS_17
```

#### Select the first 16 samples in VCF order from each site: DE_PS_11 / ES_PS_02 / IT_PS_08 / NO_PS_16
```bash
for site in DE_PS_11 ES_PS_02 IT_PS_08 NO_PS_16; do
    grep "^${site}_" results/00_subset/sample_ids.txt | head -n 16
done > results/00_subset/selected_sample_lists
# Check the selected samples
wc -l results/00_subset/selected_sample_lists
cut -d_ -f1,2,3 results/00_subset/selected_sample_lists | sort | uniq -c
```

#### Extract selected sample columns and biallelic PASS SNPs from the VCF
```bash
# -m2 = minimum 2 alleles
# -M2 = maximum 2 alleles
# -v snps: extract SNPs
# -f PASS: retain variants that passed the source filters
# -Oz: output a compressed VCF
bcftools view data/source/PS_GM_v5.3.1.vcf.gz -S results/00_subset/selected_sample_lists -m2 -M2 -v snps -f PASS -Oz -o results/00_subset/selected_samples.vcf.gz
# Check the sample count
bcftools query -l results/00_subset/selected_samples.vcf.gz | wc -l
# Generate a new index
bcftools index -t results/00_subset/selected_samples.vcf.gz
```

#### Generate baseline QC statistics
```bash
# -s -: sample-level statistics on all samples
bcftools stats -s - results/00_subset/selected_samples.vcf.gz > results/01_qc/01_baseline/selected_samples_stats.txt
```

### 02 Find and mask low-confidence genotypes

Mask low-confidence genotype calls without removing samples or variants.

```bash
mkdir -p results/01_qc/02_masking
# Check plugins
export BCFTOOLS_PLUGINS="$CONDA_PREFIX/libexec/bcftools"
bcftools plugin -l
# Run genotype masking
# -Oz: output a compressed VCF
# -o: specify the output file
# -- : separates general bcftools options from setGT plugin options
# -t q: select target genotypes by query (q)
# -i: define the query expression
# -n .: set selected genotypes to missing (.)
# FMT/: refers to sample-level FORMAT fields
# DP: read depth for each genotype call
# GQ: genotype quality (Phred-scaled confidence in the genotype call)
# |: sample-level OR; any of these conditions can trigger masking for a genotype.
bcftools +setGT results/00_subset/selected_samples.vcf.gz -Oz -o results/01_qc/02_masking/masked.vcf.gz -- -t q -i 'FMT/DP<10 | FMT/GQ<20 | FMT/DP="." | FMT/GQ="."' -n .
```

### 03 Explore and filter sample-level and variant-level missingness
```bash
mkdir -p results/01_qc/03_missingness
plink2 --version
# Calculate both sample-level and variant-level genotype missingness.
# --allow-extra-chr: allow nonstandard chromosome/contig names
# --missing: generate both sample and variant missingness reports
# --out: specify the output file prefix
plink2 --vcf results/01_qc/02_masking/masked.vcf.gz --allow-extra-chr --missing --out results/01_qc/03_missingness/masked
# Summarize variant-level missingness
cat results/01_qc/03_missingness/masked.vmiss |grep -v "#" |cut -f 5| sort | uniq -c |sort -k1,1nr
```

#### 03.1 Initial variant-level missingness filtering
```bash
# --geno 0.40: remove variants with missing genotype rates > 40%
# --make-pgen: save the filtered dataset in PLINK 2 binary format
plink2 --vcf results/01_qc/02_masking/masked.vcf.gz --allow-extra-chr --geno 0.40 --make-pgen --out results/01_qc/03_missingness/variant_filtered
```

#### 03.2 Sample-level missingness filtering
##### 03.2.1 Sample-level missingness calculation after initial variant filtering
```bash
plink2 --pfile results/01_qc/03_missingness/variant_filtered --allow-extra-chr --missing sample-only --out results/01_qc/03_missingness/sample_missingness
# Sort samples by missingness
cat results/01_qc/03_missingness/sample_missingness.smiss|grep -v "#" |sort -k4,4nr
```

##### 03.2.2 Remove samples with missing genotype rates > 40%
```bash
# --pfile: read a PLINK 2 binary dataset
# --mind 0.40: Missingness of INDividuals; apply individual-level missingness filtering
# --make-pgen: save the filtered dataset in PLINK 2 format
plink2 --pfile results/01_qc/03_missingness/variant_filtered --allow-extra-chr --mind 0.40 --make-pgen --out results/01_qc/03_missingness/sample_filtered
```

#### 03.3 Final variant-level missingness filtering
```bash
# --geno 0.30: remove variants with missing genotype rates > 30%
# --make-pgen: save the filtered dataset in PLINK 2 format
plink2 --pfile results/01_qc/03_missingness/sample_filtered --allow-extra-chr --geno 0.30 --make-pgen --out results/01_qc/03_missingness/final_qc
```

#### 03.4 Recalculate missingness at both levels
```bash
# Check missingness after filtering, since removing variants can change sample missingness.
plink2 --pfile results/01_qc/03_missingness/final_qc --allow-extra-chr --missing --out results/01_qc/03_missingness/final_qc_missingness
# Check variant-level missingness
cat results/01_qc/03_missingness/final_qc_missingness.vmiss |grep -v "#" |cut -f 5| sort | uniq -c |sort -k1,1nr
# Check sample-level missingness
cat results/01_qc/03_missingness/final_qc_missingness.smiss|grep -v "#" |sort -k4,4nr
```

```text
                    final QC
                  56 samples
                      │
                  MAF ≥ 0.05
                      │
                 2379 SNPs
                 /         \
                /           \
       LD pruning             No LD pruning
            ↓                    ↓
       1534 SNPs              2379 SNPs
            ↓                    ↓
           PCA                  FST
            ↓                    ↓
   sample covariance      allele-frequency
      structure            differentiation
```

### 04 MAF (minor allele frequency) filtering
```bash
# MAF filtering is analysis-specific rather than a pure technical QC step.
# Rare variants are not necessarily low-quality; they may carry information about population-specific variation or recent demographic history.
# Compare MAF >= 0.05 with a more permissive MAF >= 0.01 panel to assess sensitivity to rare-variant inclusion.
mkdir -p results/02_panels

# Summarize allele frequencies
plink2 \
  --pfile results/01_qc/03_missingness/final_qc \
  --allow-extra-chr \
  --freq \
  --out results/02_panels/final_qc_freq
head results/02_panels/final_qc_freq.afreq
```

#### 04.1 Main analysis: retain variants with MAF >= 0.05
```bash
# --maf 0.05: retain variants with MAF >= 0.05
# --set-all-var-ids: assign readable variant IDs as CHROM:POS:REF:ALT
# @:#:$r:$a
# │
# ├─ @   = CHROM / contig
# ├─ #   = POS
# ├─ $r  = REF
# ├─ $a  = ALT
# │
# └─ '@:#:$r:$a'
#        ↓
# contig:position:REF:ALT
# --make-pgen: save the main-analysis dataset in PLINK 2 format
plink2 \
  --pfile results/01_qc/03_missingness/final_qc --allow-extra-chr \
  --maf 0.05 \
  --set-all-var-ids '@:#:$r:$a' \
  --make-pgen \
  --out results/02_panels/maf05
```

### 05 LD (linkage disequilibrium) pruning
```bash
# Goal:
# Reduce redundant weighting of locally correlated variants before PCA.
# --pfile: read the PLINK 2 dataset containing variants with MAF >= 0.05
# --allow-extra-chr: allow non-standard chromosome/contig names
# --indep-pairwise 50kb 0.2:
#   examine pairs of variants within a 50-kb physical window on the same contig
#   and greedily prune variants until no tested pair has genotype-count r^2 > 0.2

# Important:
# Variants excluded by LD pruning are not "bad" variants.
# LD pruning is analysis-specific: here it reduces the disproportionate weighting of highly correlated local variants in PCA.

# Output:
# *.prune.in  = variant IDs retained after LD pruning
# *.prune.out = variant IDs excluded by LD pruning
# This command produces variant lists; it does NOT create a new PGEN dataset.
mkdir -p results/03_main/01_pca
```

#### 05.1 LD pruning for the MAF >= 0.05 main-analysis panel
```bash
# --pfile: read the MAF >= 0.05 PLINK 2 dataset
# --indep-pairwise 50kb 0.2:
#   search for correlated variant pairs within 50-kb physical windows on the same contig and prune variants until no tested pair has r^2 > 0.2
# 50 kb is the search-window size, NOT an assumed biological LD-decay distance.
# r^2 = 0.2 is an analysis threshold, NOT a universal biological cutoff.
plink2 \
  --pfile results/02_panels/maf05 \
  --allow-extra-chr \
  --indep-pairwise 50kb 0.2 \
  --out results/03_main/01_pca/maf05_ld
```

### 06 PCA (principal component analysis)
```bash
# Describe major axes of variance-standardized genotype variation among the 56 Scots pine samples without pre-assigning genetic clusters.
mkdir -p results/03_main/01_pca
```

#### 06.1 PCA of the LD-pruned MAF >= 0.05 main-analysis panel
```bash
# LD pruning was used for PCA to reduce redundant weighting of correlated SNPs
# Input:
#   maf05 PLINK dataset = MAF >= 0.05 main-analysis panel
#   maf05_ld.prune.in   = variant IDs retained after LD pruning

# --extract: use only the variants retained by LD pruning for PCA
# --pca 10: calculate the first 10 principal components (PCs)
# meanimpute:
#   For PCA calculation only, replace a missing genotype with the mean genotype value at that variant.
#   This does NOT modify the original genotype dataset or turn missing calls
#   into real observations.
# --seed 2026: record a reproducible seed. Exact PCA itself does not depend on random initialization here.

# Output:
# maf05_pca.eigenvec = PC coordinates for each sample
# maf05_pca.eigenval = eigenvalues for PC1-PC10
# maf05_pca.log      = PLINK run log
plink2 \
  --pfile results/02_panels/maf05 \
  --allow-extra-chr \
  --extract results/03_main/01_pca/maf05_ld.prune.in \
  --pca 10 meanimpute \
  --threads 2 \
  --memory 2048 \
  --seed 2026 \
  --out results/03_main/01_pca/maf05_pca
# Check results
head -5 results/03_main/01_pca/maf05_pca.eigenvec
cat results/03_main/01_pca/maf05_pca.eigenval
tail -10 results/03_main/01_pca/maf05_pca.log
```

#### 06.2 Plot PCA
```bash
mkdir -p figures scripts/figures
python scripts/figures/plot_pca.py
```

### 07 Hudson FST on the unpruned panel
```bash
# Quantify allele-frequency differentiation between each pair of sampling sites.
# FST uses the unpruned MAF >= 0.05 main-analysis panel.
mkdir -p results/03_main/02_fst
```

#### 07.1 Generate sampling-site labels from the current analysis samples
```bash
# Source: maf05.psam contains the 56 samples retained after QC

# Sample IDs encode the sampling site:
#   DE_PS_11_01 -> DE_PS_11
#   ES_PS_02_03 -> ES_PS_02
#
# This step only derives sampling-site labels from existing sample IDs.
# It does not infer populations from the genotype data.
awk 'BEGIN{OFS="\t"; print "#FID","IID","population"} \
     NR>1 {
       split($1,a,"_");
       print 0,$1,a[1]"_"a[2]"_"a[3]
     }' \
  results/02_panels/maf05.psam \
  > results/03_main/02_fst/populations.tsv
```

##### Check sampling-site labels and counts
```bash
head results/03_main/02_fst/populations.tsv
```

```text
#FID	IID	population
0	DE_PS_11_01	DE_PS_11
0	DE_PS_11_02	DE_PS_11
0	DE_PS_11_03	DE_PS_11
0	DE_PS_11_05	DE_PS_11
0	DE_PS_11_06	DE_PS_11
0	DE_PS_11_07	DE_PS_11
0	DE_PS_11_08	DE_PS_11
0	DE_PS_11_09	DE_PS_11
0	DE_PS_11_10	DE_PS_11
```

```bash
cut -f3 results/03_main/02_fst/populations.tsv | tail -n +2 | sort | uniq -c
```

```text
  15 DE_PS_11
  14 ES_PS_02
  14 IT_PS_08
  13 NO_PS_16
```

#### 07.2 Pairwise Hudson FST among the four sampling sites
```bash
# --pfile: use the MAF >= 0.05 main panel (2379 variants before any FST-specific exclusions due to missing/undefined estimates)
# method=hudson: use the Hudson FST estimator.
# cols=nobs: report the number of variants contributing valid estimates.
# --pheno: load sample-level sampling-site labels as a categorical variable
# --fst population: use the loaded "population" variable to define groups for pairwise FST
# Four sampling sites give 6 pairwise comparisons.
plink2 \
  --pfile results/02_panels/maf05 \
  --allow-extra-chr \
  --pheno results/03_main/02_fst/populations.tsv \
  --fst population method=hudson cols=nobs \
  --threads 2 \
  --memory 2048 \
  --out results/03_main/02_fst/fst

# Check results
cat results/03_main/02_fst/fst.fst.summary
```

#### 07.3 Plot Hudson FST
```bash
python scripts/figures/plot_fst.py
```


### 08 SNP-panel heterozygosity
From between-site genetic differentiation to within-site genetic diversity.
- **Observed heterozygosity (Hobs):** The proportion of heterozygous genotypes among all non-missing diploid genotype calls at a given SNP within a sampling site.
- **Expected heterozygosity (HE):** The expected proportion of heterozygous genotypes under random allele pairing, given the estimated within-site allele frequencies. For a biallelic SNP, `HE = 2p(1-p)`.

Hobs describes the observed genotype composition, whereas HE describes the expected heterozygosity based on allele frequencies.

Use the same unpruned MAF05 SNP panel for all four sampling sites. Do not reapply MAF filtering within individual sites, as this would create different SNP panels and compromise comparability.

These estimates describe diversity conditional on the selected SNP panel rather than genome-wide nucleotide diversity.

#### 08.1 Calculate genotype and allele counts separately for each sampling site
```bash
mkdir -p results/03_main/03_diversity

# --pfile: Load the PLINK 2 dataset (.pgen, .pvar, .psam).
# --allow-extra-chr: Allow nonstandard chromosome/contig names.
# --pheno: Load the sample-to-site assignment table.
# --keep-cat-pheno: Specify the categorical phenotype used for filtering.
# --keep-cat-names: Retain samples belonging to the specified site.
# --bad-freqs: Allow PLINK 2 to proceed when allele frequencies need to be
#              estimated from fewer than 50 founders without an external
#              frequency reference.
# --freq counts: Report per-variant allele counts rather than frequencies.
# --geno-counts: Report per-variant hard-called genotype counts.
# --threads: Limit the number of computational threads.
# --memory: Set the PLINK workspace memory size in MiB.
# --out: Specify the output file prefix.
#
# Output:
# .acount: Per-variant allele counts and total observed allele-copy counts.
# .gcount: Per-variant genotype counts and missing genotype counts.
# .log: Execution details, parameters, sample counts and variant counts.
#
# Note:
# --bad-freqs bypasses a software safeguard but does not eliminate
# statistical uncertainty associated with small sample sizes.
for site in DE_PS_11 ES_PS_02 IT_PS_08 NO_PS_16
do
    plink2 \
        --pfile results/02_panels/maf05 \
        --allow-extra-chr \
        --pheno results/03_main/02_fst/populations.tsv \
        --keep-cat-pheno population \
        --keep-cat-names "$site" \
        --bad-freqs \
        --freq counts \
        --geno-counts \
        --threads 2 \
        --memory 2048 \
        --out "results/03_main/03_diversity/${site}"
done
```

#### 08.2 Check genotype counts (.gcount)
```bash
# HOM_REF_CT: Homozygous REF genotype count.
# HET_REF_ALT_CTS: REF/ALT heterozygous genotype counts.
# TWO_ALT_GENO_CTS: Genotype counts involving two ALT copies
#                  (homozygous ALT genotypes for biallelic SNPs).
# HAP_REF_CT: Haploid REF genotype count.
# HAP_ALT_CTS: Haploid ALT genotype counts.
# MISSING_CT: Missing genotype count.
head -5 results/03_main/03_diversity/DE_PS_11.gcount
```

Example:
```text
#CHROM  ID                   REF ALT HOM_REF_CT HET_REF_ALT_CTS TWO_ALT_GENO_CTS HAP_REF_CT HAP_ALT_CTS MISSING_CT
super1  super1:358071:G:A     G   A   6          7               0                0          0           2
```
| Genotype | Count |
|---|---:|
| G/G (0/0) | 6 |
| G/A (0/1) | 7 |
| A/A (1/1) | 0 |
| Missing | 2 |
| Total | 15 |

#### 08.3 Check allele counts (.acount)
```bash
# ALT_CTS: Number of observed ALT allele copies.
# OBS_CT: Total number of observed allele copies.
head -5 results/03_main/03_diversity/DE_PS_11.acount
```
For diploid, biallelic SNPs with hard-called genotypes, when both reports use the same samples:
```text
N_called = HOM_REF_CT + HET_REF_ALT_CTS + TWO_ALT_GENO_CTS
ALT_CTS  = HET_REF_ALT_CTS + 2 * TWO_ALT_GENO_CTS
OBS_CT   = 2 * N_called

Per-SNP observed heterozygosity:
Hobs = HET_REF_ALT_CTS / N_called

Per-SNP expected heterozygosity:
p = ALT_CTS / OBS_CT
HE = 2 * p * (1 - p)
```
- Missing genotypes are excluded from both calculations.
- SNPs with no observed genotypes within a site have undefined heterozygosity.
- Monomorphic SNPs with valid observations are retained.
- HE is calculated without finite-sample bias correction.

#### 08.4 Within-site diversity: heterozygosity calculation and summarization
##### Concept note: Homozygosity vs. monomorphism
Homozygous/heterozygous and monomorphic/polymorphic describe genetic variation at different levels.

| Terminology | Level of observation | What is examined? |
|---|---|---|
| Homozygous / Heterozygous | Individual genotype level | The two allele copies at a given locus within a diploid individual |
| Monomorphic / Polymorphic | Sample-set level | All observed allele copies at a given locus across a set of individuals |

Consider three diploid trees, each carrying two sets of chromosomes.

| SNP | 🌲 Tree 1 | 🌲 Tree 2 | 🌲 Tree 3 | Site status |
|---|---|---|---|---|
| SNP1 | A/A | A/A | A/A | Monomorphic |
| SNP2 | C/C | T/T | C/C | Polymorphic |
| SNP3 | G/A | G/G | A/A | Polymorphic |

Pay particular attention to SNP2.

Although all three individuals are homozygous at SNP2, the SNP is polymorphic across the sample set because two distinct alleles (C and T) are observed.

Therefore, a polymorphic SNP does not necessarily contain heterozygous individuals. Homozygosity describes the allelic composition of an individual genotype, whereas monomorphism describes the absence of observed allelic variation at a locus across a given sample set.

Whether a locus is monomorphic or polymorphic depends on the sample set being examined.

##### Calculate and summarize heterozygosity
```bash
python scripts/summarize_diversity.py
```

Across the four sampling sites, observed heterozygosity ranged from 0.244 to 0.252 and expected heterozygosity from 0.216 to 0.220 on the unpruned MAF05 panel.


### 09 Sensitivity analysis

A one-factor-at-a-time sensitivity analysis was conducted using the main PCA as a common reference.
Each sensitivity analysis changes one filtering decision while keeping the other analysis settings unchanged.
- MAF sensitivity: lower the MAF threshold from 0.05 to 0.01 while retaining the same LD-pruning parameters.
- LD sensitivity: omit LD pruning while retaining the MAF threshold of 0.05.

The combined effects of lowering the MAF threshold and omitting LD pruning were not evaluated.

| PCA configuration | MAF threshold | LD pruning |
|---|---|---|
| Main analysis | 0.05 | Yes |
| MAF sensitivity | 0.01 | Yes |
| LD sensitivity | 0.05 | No |
| Not evaluated | 0.01 | No |

#### 09.1 Sensitivity to MAF filtering

##### 09.1.1 Construct the sensitivity panel with MAF >= 0.01

```bash
# --maf 0.01: retain variants with MAF >= 1% in the biallelic SNP panel
plink2 \
  --pfile results/01_qc/03_missingness/final_qc --allow-extra-chr \
  --maf 0.01 \
  --set-all-var-ids '@:#:$r:$a' \
  --make-pgen \
  --out results/02_panels/maf01
```

##### 09.1.2 LD pruning for the MAF >= 0.01 sensitivity panel

```bash
mkdir -p results/04_sensitivity/01_maf01_pca
# Use the same LD-pruning parameters as in the main analysis to assess sensitivity to the inclusion of lower-frequency variants.
# LD pruning is performed again on the new panel, so the retained SNP set may differ.
# --pfile: read the MAF >= 0.01 PLINK 2 dataset
# --indep-pairwise 50kb 0.2:
#   examine correlated variant pairs within 50-kb physical windows
#   on the same contig and greedily prune variants until
#   no tested pair of retained variants has unphased allele-count r^2 > 0.2
plink2 \
  --pfile results/02_panels/maf01 \
  --allow-extra-chr \
  --indep-pairwise 50kb 0.2 \
  --out results/04_sensitivity/01_maf01_pca/maf01_ld

# Check the numbers of retained and excluded variants
wc -l results/04_sensitivity/01_maf01_pca/maf01_ld.prune.in
wc -l results/04_sensitivity/01_maf01_pca/maf01_ld.prune.out
tail -10 results/04_sensitivity/01_maf01_pca/maf01_ld.log
```

##### 09.1.3 PCA of the LD-pruned MAF >= 0.01 panel
```bash
# Use the same PCA settings as the main analysis.
# Assess whether the major patterns of genotype structure are robust to the inclusion of lower-frequency variants.

# Input:
# maf01: MAF >= 0.01 sensitivity panel.
# maf01_ld.prune.in: Variant IDs retained after LD pruning.
# Output:
# maf01_pca.eigenvec: Sample-level PC coordinates.
# maf01_pca.eigenval: Eigenvalues for PC1-PC10.
# maf01_pca.log: PLINK execution log.
plink2 \
  --pfile results/02_panels/maf01 \
  --allow-extra-chr \
  --extract results/04_sensitivity/01_maf01_pca/maf01_ld.prune.in \
  --pca 10 meanimpute \
  --threads 2 \
  --memory 2048 \
  --seed 2026 \
  --out results/04_sensitivity/01_maf01_pca/maf01_pca

# Check results
head -5 results/04_sensitivity/01_maf01_pca/maf01_pca.eigenvec
cat results/04_sensitivity/01_maf01_pca/maf01_pca.eigenval
tail -10 results/04_sensitivity/01_maf01_pca/maf01_pca.log
```

#### 09.2 Sensitivity to LD pruning
```bash
# Perform PCA using the same MAF >= 0.05 panel without LD pruning.
# Keep the sample set, MAF threshold and PCA settings unchanged.
# Omitting --extract allows all variants in the MAF05 panel to contribute to PCA.
# Assess whether LD pruning affects the observed genotype structure.
mkdir -p results/04_sensitivity/02_unpruned_pca
plink2 \
  --pfile results/02_panels/maf05 \
  --allow-extra-chr \
  --pca 10 meanimpute \
  --threads 2 \
  --memory 2048 \
  --seed 2026 \
  --out results/04_sensitivity/02_unpruned_pca/maf05_unpruned_pca

# Check results
head -5 results/04_sensitivity/02_unpruned_pca/maf05_unpruned_pca.eigenvec
cat results/04_sensitivity/02_unpruned_pca/maf05_unpruned_pca.eigenval
tail -10 results/04_sensitivity/02_unpruned_pca/maf05_unpruned_pca.log
```

#### 09.3 Visual comparison of PCA configurations
```bash
python scripts/plot_pca_comparison.py
```

#### 09.4 Quantitative comparison of PCA configurations
This analysis compares the PC1–PC2 coordinates across the three PCA results above (the main analysis and two sensitivity analyses) to assess the robustness of the observed genotype structure to changes in MAF filtering and LD pruning.

Each sensitivity PCA is compared separately with the main PCA.

```bash
mkdir -p results/04_sensitivity/03_comparison
python scripts/compare_PCA.py
```

The script calculates:
1. Procrustes disparity after alignment.
2. Pearson correlation of pairwise Euclidean distances.

Both methods use the unweighted PC1–PC2 coordinates of the same 56 individuals.

##### Procrustes alignment
Procrustes alignment generally involves translation, rotation, reflection and uniform scaling without changing the shape of each configuration, although absolute distances may change.

Procrustes analysis is not a dimensionality reduction method. It compares existing ordination coordinates rather than generating new principal components.

```text
High-dimensional genotype data
              ↓
             PCA          ← Dimensionality reduction
              ↓
2D sample coordinates (PC1 and PC2)
              ↓
       Sample matching    ← Match individuals by sample ID
              ↓
         Procrustes       ← Geometric alignment
              ↓
    2D aligned coordinates
              ↓
          Disparity       ← Quantification of geometric differences
```

The PCA configurations can be compared by matching corresponding individuals using their sample IDs.

Procrustes disparity is the sum of squared differences between corresponding coordinates after alignment. A lower disparity indicates greater geometric similarity.

##### Pearson correlation of pairwise Euclidean distances
PCA provides individual coordinates, but the raw coordinates may differ in sign, orientation and scale across PCA results.

To compare the relationships between individuals, we first calculate the Euclidean distance between each pair of individuals within each original PCA result, before Procrustes alignment.

Each PCA result produces a vector of 1,540 distances from 56 individuals (56 × 55 / 2 unique pairs).

Pearson correlation is then calculated between the two matched distance vectors to assess the similarity of distance patterns across PCA results.

A higher positive correlation indicates more similar relative distance patterns.

The correlation is reported as a descriptive measure without a p-value because the pairwise distances are not independent.

##### Check the results
```bash
cat results/04_sensitivity/03_comparison/pca_comparison.tsv
```

| Comparison               | Individuals | Individual pairs | Procrustes disparity | Pearson r |
| ------------------------ | ----------- | ---------------- | -------------------- | --------- |
| Main vs. MAF sensitivity | 56          | 1,540            | 0.0770               | 0.8961    |
| Main vs. LD sensitivity  | 56          | 1,540            | 0.0259               | 0.9775    |

The PC1–PC2 configuration was more similar to the main PCA when LD pruning was omitted than when the MAF threshold was lowered.


## References
- Pyhäjärvi et al. (2023). [GenTree gene sequence variation dataset](https://doi.org/10.57745/DV2X0M). Recherche Data Gouv, version 3. Check the dataset record for its reuse terms.
- [bcftools documentation](https://samtools.github.io/bcftools/bcftools.html).
- [PLINK 2 documentation](https://www.cog-genomics.org/plink/2.0/).