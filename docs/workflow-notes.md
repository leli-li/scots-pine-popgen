# Explore genetic variation among Scots pine samples from four sampling sites using publicly available target-capture SNP data.

# Environment management
## check dependencies and tools
cat environment.yml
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
  - pytest=9.0
  - psutil=7.2
  - pyyaml=6.0
  - gsl=2.7=h6e638da_0

## Create and activate the Conda environment
conda env create --prefix ./env --file environment.yml
conda activate ./env

## Check executable paths
command -v python bcftools plink2
bcftools --version
plink2 --version

## Check executable paths
mkdir -p results/00_subset results/01_qc/01_baseline results/01_qc/02_masking results/01_qc/03_missingness results/02_panels results/03_main/01_pca results/03_main/02_fst
# Download source data
mkdir -p data/source
## Download DNA sequence variation data (VCF files and their TBI index files) of Pinus sylvestris through targeted sequencing
## Download PS_GM_v5.3.1.vcf.gz and its corresponding .tbi file from https://entrepot.recherche.data.gouv.fr/dataset.xhtml?persistentId=doi:10.57745/DV2X0M&version=3.0

## Copy the MD5 checksum for PS_GM_v5.3.1.vcf.gz from the website
## Check file integrity
echo "c2cca82b91426b837a2616ee48013251  data/source/PS_GM_v5.3.1.vcf.gz" | md5sum -c
gzip -tv data/source/PS_GM_v5.3.1.vcf.gz
## Decompression is not necessary

# 01 Extract a subset
## Extract sample IDs
bcftools query -l  data/source/PS_GM_v5.3.1.vcf.gz > results/00_subset/sample_ids.txt
### Count samples by sampling site
cat results/00_subset/sample_ids.txt| cut -d "_" -f 1,2,3 | sort | uniq -c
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

## Select the first 16 samples in VCF order from each site: DE_PS_11 / ES_PS_02 / IT_PS_08 / NO_PS_16
: > results/00_subset/selected_sample_lists
for site in DE_PS_11 ES_PS_02 IT_PS_08 NO_PS_16; do grep "^${site}_" results/00_subset/sample_ids.txt | head -n 16 >> results/00_subset/selected_sample_lists;done
### check
wc -l results/00_subset/selected_sample_lists
cut -d_ -f1,2,3 results/00_subset/selected_sample_lists | sort | uniq -c

## Extract selected sample columns and biallelic PASS SNPs from the VCF
### -m2 = minimum 2 alleles
### -M2 = maximum 2 alleles
### -v snps: extract SNPs
### -f PASS: retain variants that passed the source filters
### -Oz: output a compressed VCF
bcftools view data/source/PS_GM_v5.3.1.vcf.gz -S results/00_subset/selected_sample_lists -m2 -M2 -v snps -f PASS -Oz -o results/00_subset/selected_samples.vcf.gz
### check
bcftools query -l results/00_subset/selected_samples.vcf.gz | wc -l
## Generate a new index
bcftools index -t results/00_subset/selected_samples.vcf.gz

## Generate baseline QC statistics
### -s -: sample-level statistics on all samples
bcftools stats -s - results/00_subset/selected_samples.vcf.gz > results/01_qc/01_baseline/selected_samples_stats.txt

# 02 Find and mask low-confidence genotypes
## Mask low-confidence genotype calls without removing samples or variants
mkdir -p results/01_qc/02_masking
## check plugins
export BCFTOOLS_PLUGINS="$CONDA_PREFIX/libexec/bcftools"
bcftools plugin -l
## run mask command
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

# 03 Explore and filter sample-level and variant-level missingness
mkdir -p results/01_qc/03_missingness
plink2 --version
## Calculate both sample-level and variant-level genotype missingness.
# --allow-extra-chr: allow nonstandard chromosome/contig names
# --missing: generate both sample and variant missingness reports
# --out: specify the output file prefix
plink2 --vcf results/01_qc/02_masking/masked.vcf.gz --allow-extra-chr --missing --out results/01_qc/03_missingness/masked
### Summarize variant-level missingness
cat results/01_qc/03_missingness/masked.vmiss |grep -v "#" |cut -f 5| sort | uniq -c |sort -k1,1nr

## 03.1 Initial variant-level missingness filtering
# --geno 0.40: remove variants with missing genotype rates > 40%
# --make-pgen: save the filtered dataset in PLINK 2 binary format
plink2 --vcf results/01_qc/02_masking/masked.vcf.gz --allow-extra-chr --geno 0.40 --make-pgen --out results/01_qc/03_missingness/variant_filtered

## 03.2.1 Sample-level missingness calculation after initial variant filtering
plink2 --pfile results/01_qc/03_missingness/variant_filtered --allow-extra-chr --missing sample-only --out results/01_qc/03_missingness/sample_missingness
### Sort samples by missingness
cat results/01_qc/03_missingness/sample_missingness.smiss|grep -v "#" |sort -k4,4nr

## 03.2.2 Remove samples with missing genotype rates > 40%
# --pfile: read a PLINK 2 binary dataset
# --mind 0.40: Missingness of INDividuals; apply individual-level missingness filtering
# --make-pgen: save the filtered dataset in PLINK 2 format
plink2 --pfile results/01_qc/03_missingness/variant_filtered --allow-extra-chr --mind 0.40 --make-pgen --out results/01_qc/03_missingness/sample_filtered

## 03.3 Final variant-level missingness filtering
# --geno 0.30: remove variants with missing genotype rates > 30%
# --make-pgen: save the filtered dataset in PLINK 2 format
plink2 --pfile results/01_qc/03_missingness/sample_filtered --allow-extra-chr --geno 0.30 --make-pgen --out results/01_qc/03_missingness/final_qc

## 03.4 Recalculate missingness at both levels
# Check missingness after filtering, since removing variants can change sample missingness.
plink2 --pfile results/01_qc/03_missingness/final_qc --allow-extra-chr --missing --out results/01_qc/03_missingness/final_qc_missingness
### check variant-level missingness
cat results/01_qc/03_missingness/final_qc_missingness.vmiss |grep -v "#" |cut -f 5| sort | uniq -c |sort -k1,1nr
### check sample-level missingness
cat results/01_qc/03_missingness/final_qc_missingness.smiss|grep -v "#" |sort -k4,4nr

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

# 04 MAF (minor allele frequency) filtering
# MAF filtering is analysis-specific rather than a pure technical QC step.
# Rare variants are not necessarily low-quality; they may carry information about population-specific variation or recent demographic history.
# Planned: compare MAF >= 0.05 with a more permissive MAF >= 0.01 panel to assess sensitivity to rare-variant inclusion.
mkdir -p results/02_panels

# Summarize allele frequencies
plink2 \
  --pfile results/01_qc/03_missingness/final_qc \
  --allow-extra-chr \
  --freq \
  --out results/02_panels/final_qc_freq
head results/02_panels/final_qc_freq.afreq

# 04.1 Main analysis: retain variants with MAF >= 0.05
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


# 05 LD (linkage disequilibrium) pruning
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

## 05.1 LD pruning for the MAF >= 0.05 main-analysis panel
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

# 06 PCA
# Describe major axes of variance-standardized genotype variation among the 56 Scots pine samples without pre-assigning genetic clusters.
mkdir -p results/03_main/01_pca

## 06.1 PCA of the LD-pruned MAF >= 0.05 main-analysis panel
# LD pruning was used for PCA to reduce redundant weighting of correlated SNPs
# Input:
#   maf05 PLINK dataset = MAF >= 0.05 main-analysis panel
#   maf05_ld.prune.in   = variant IDs retained after LD pruning

# --extract: use only the variants retained by LD pruning for PCA
# --pca 10: calculate the first 10 principal components (PCs)
# meanimpute:
#   imputation for PCA calculation only, replace a missing genotype with the mean genotype value at that variant.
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
### check
head -5 results/03_main/01_pca/maf05_pca.eigenvec
cat results/03_main/01_pca/maf05_pca.eigenval
tail -10 results/03_main/01_pca/maf05_pca.log

## 06.1.1 Plot PCA
mkdir -p figures scripts/figures
python scripts/figures/plot_pca.py

# 07 Hudson FST on the unpruned panel
# Quantify allele-frequency differentiation between each pair of sampling sites.
# FST uses the unpruned MAF >= 0.05 main-analysis panel.
mkdir -p results/03_main/02_fst

## 07.1 Generate sampling-site labels from the current analysis samples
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

# head results/03_main/02_fst/populations.tsv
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
# cut -f3 results/03_main/02_fst/populations.tsv | tail -n +2 | sort | uniq -c
  15 DE_PS_11
  14 ES_PS_02
  14 IT_PS_08
  13 NO_PS_16

## 07.2 Pairwise Hudson FST among the four sampling sites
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

### Check results
cat results/03_main/02_fst/fst.fst.summary
### Plot Hudson FST
python scripts/figures/plot_fst.py