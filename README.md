# Scots Pine Population Genetics: A Hands-on Introduction

This project explores genetic variation among samples from four Scots pine (*Pinus sylvestris*) sampling sites using publicly available target-capture SNP data. The aim is to learn population genetics and population genomics through a small, practical workflow, from genotype quality control to exploratory analyses of genetic structure and differentiation.

The project is intended for readers new to population genetics. It explains not only how to run the commands, but also why each step is needed and what the results mean. Basic familiarity with the command line is helpful.

**Current status:** technical QC, main-panel PCA and pairwise Hudson FST are complete. The MAF 0.01 sensitivity panel has been prepared; sensitivity comparisons and within-site diversity analyses are not yet complete.

## Data and sampling design

The source data are from the GenTree dataset, [Gene sequence variation data for 3407 adult individuals from 164 range-wide populations of 7 widely distributed European forest tree species](https://doi.org/10.57745/DV2X0M) (Pyhäjärvi et al., 2023, Recherche Data Gouv, version 3).

The files used are `PS_GM_v5.3.1.vcf.gz` and its corresponding `.tbi` index. Download them into `data/source/` from the [version 3 dataset record](https://entrepot.recherche.data.gouv.fr/dataset.xhtml?persistentId=doi:10.57745/DV2X0M&version=3.0). The recorded MD5 checksum for the VCF is `c2cca82b91426b837a2616ee48013251`.

For this learning project, the first 16 sample IDs in the source VCF for each of four sampling sites were selected before downstream analysis. This is a deterministic subset, not a random sample or a representative national sampling design. Only biallelic SNP records marked `PASS` were retained in the initial subset.

| Sampling site | Initial samples | After QC |
|---|---:|---:|
| DE_PS_11 | 16 | 15 |
| ES_PS_02 | 16 | 14 |
| IT_PS_08 | 16 | 14 |
| NO_PS_16 | 16 | 13 |
| Total | 64 | 56 |

These IDs refer to sampling sites, not entire national populations. The data represent targeted genomic regions rather than a random set of genome-wide neutral markers.

## Environment

The recorded environment uses Python 3.12, bcftools 1.22, PLINK 2 (`2.0.0a7.post13`), NumPy 2.3, pandas 2.3 and Matplotlib 3.10. See the environment specification (`environment.yml`) for the full dependency list.

From the repository root, after placing the source VCF and index in `data/source/`:

```bash
conda env create --prefix ./env --file environment.yml
conda activate ./env
command -v python bcftools plink2
bcftools --version
plink2 --version

(cd data/source && echo 'c2cca82b91426b837a2616ee48013251  PS_GM_v5.3.1.vcf.gz' | md5sum -c)
gzip -tv data/source/PS_GM_v5.3.1.vcf.gz
```

The command-level workflow and explanations are recorded in [workflow notes](docs/workflow-notes.md). Run the commands from the repository root. Plotting scripts are in `scripts/figures/`.

## Workflow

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
    F -.-> K["Unpruned PCA (planned)"]
    G -.-> L["LD pruning + PCA (pending)"]
    I -.-> M["PCA geometry comparison (planned)"]
    K -.-> M
    L -.-> M
    classDef qc fill:#dbeafe,stroke:#64748b,color:#172554;
    classDef done fill:#dcfce7,stroke:#51845a,color:#14532d;
    classDef pending fill:#f1f5f9,stroke:#94a3b8,color:#334155,stroke-dasharray: 5 5;
    class B,C,D,E qc;
    class I,J done;
    class K,L,M pending;
```

Solid arrows denote completed steps; dashed arrows denote pending analysis. The within-site diversity analysis is also planned.

### 1. Subset and technical quality control

The initial subset contains 64 samples and 89,903 SNPs. Low-confidence genotype calls are set to missing with `bcftools +setGT` when DP (read depth) < 10, GQ (genotype quality) < 20, or either field is missing. Genotype masking changes individual cells in the genotype matrix; it does not remove samples or variants.

Missingness is then assessed and filtered in PLINK 2 in the following order:

1. Initial variant filtering: `--geno 0.40`.
2. Sample filtering: `--mind 0.40`, after reassessing sample missingness.
3. Final variant filtering: `--geno 0.30`.
4. Recalculate sample- and variant-level missingness on the final dataset.

Variant filtering removes rows, whereas sample filtering removes columns of the genotype matrix. Missingness can change after either operation, so filter order matters.

The final QC dataset contains 56 samples and 59,364 variants.

### 2. Analysis-specific SNP panels

Minor allele frequency (MAF) filtering is treated separately from technical QC. Rare variants are not necessarily low-quality calls. Two panels were generated from the same final QC dataset using pooled allele frequencies across the retained samples:

| Panel | MAF threshold | Variants | Purpose |
|---|---:|---:|---|
| Main | ≥ 0.05 | 2,379 | Main PCA and pairwise FST |
| Sensitivity | ≥ 0.01 | 16,274 | Assess sensitivity to including rarer variants |

### 3. Main PCA

Linkage disequilibrium (LD) pruning was applied to the main panel using `--indep-pairwise 50kb 0.2`, retaining 1,534 of 2,379 SNPs. The aim is to reduce redundant weighting of correlated variants in PCA, not to remove low-quality SNPs. The 50-kb window and r² threshold of 0.2 are analysis parameters, not inferred biological LD-decay characteristics.

Principal component analysis (PCA) summarizes major patterns of genotype variation among samples. PCA was run in PLINK 2 with `--pca 10 meanimpute` on the retained SNPs. Mean imputation is used only in the PCA calculation; the underlying genotype calls remain unchanged. The first two PC coordinates are plotted by sampling-site label, derived from the sample IDs.

In the PC1–PC2 projection, IT_PS_08 and ES_PS_02 form distinct groups, while DE_PS_11 and NO_PS_16 largely overlap. PCA describes sample-level structure in variance-standardized genotypes across the analyzed SNP panel; it does not establish ancestry, migration, adaptation or species boundaries. The plot uses PC numbers rather than variance percentages because the first ten eigenvalues alone do not establish the total variance.

![PC1 vs PC2 for the LD-pruned MAF 0.05 SNP panel, colored by sampling site](figures/maf05_pca_PC1_PC2.png)

### 4. Pairwise Hudson FST

Pairwise Hudson FST was calculated using the **unpruned** MAF 0.05 panel (2,379 input SNPs). Sampling-site labels were derived directly from the sample IDs in `maf05.psam`, ensuring that the grouping file describes the 56 samples retained after QC. The PLINK command uses `--fst population method=hudson cols=nobs`; the `population` field is a grouping variable containing sampling-site IDs. The `OBS_CT` column reports the number of SNPs with valid FST estimates for each pair; it need not equal the input panel size.

| Sampling site 1 | Sampling site 2 | Hudson FST |
|---|---|---:|
| DE_PS_11 | ES_PS_02 | 0.0510465 |
| DE_PS_11 | IT_PS_08 | 0.0735994 |
| DE_PS_11 | NO_PS_16 | -0.000303616 |
| ES_PS_02 | IT_PS_08 | 0.0894652 |
| ES_PS_02 | NO_PS_16 | 0.0549596 |
| IT_PS_08 | NO_PS_16 | 0.0798737 |

The slightly negative DE_PS_11–NO_PS_16 estimate is retained and interpreted as an estimate of approximately zero differentiation for this panel. This pattern is consistent with the substantial overlap in PC1–PC2, although PCA and FST describe different aspects of genetic variation.

These FST estimates quantify allele-frequency differentiation between predefined sampling sites. They are not p-values, percentages of genetic distance, divergence times or migration rates. The magnitude of an estimate and its statistical uncertainty are separate questions; uncertainty has not yet been quantified here.

![Pairwise Hudson FST heatmap for the four sampling sites](figures/maf05_pairwise_fst.png)

## Repository layout

```text
README.md
environment.yml
docs/workflow-notes.md
scripts/figures/             # PCA and FST plotting scripts
data/source/                 # Downloaded VCF and index (not tracked)
results/
  00_subset/                 # Selected sample lists and initial VCF
  01_qc/
    01_baseline/
    02_masking/
    03_missingness/
  02_panels/                 # MAF05 and MAF01 panels
  03_main/
    01_pca/                  # Main LD-pruning and PCA outputs
    02_fst/                  # Sampling-site labels and FST summary
  04_sensitivity/            # Pending comparisons
figures/                     # PCA and FST plots
```

The workflow notes create the output directories as needed. Raw data and large regenerable genotype files are excluded from Git; small reports and figures can be retained after checking the source-data terms.

## Next steps

- [ ] Within-site SNP-panel heterozygosity and diversity.
- [ ] PCA on the unpruned MAF 0.05 panel.
- [ ] LD pruning and PCA on the MAF 0.01 panel using the same pruning parameters as the main PCA (pruning command recorded; execution status not verified).
- [ ] Compare PCA geometry, including Procrustes comparison.
- [ ] Final figures, interpretation and report.

## Scope and limitations

The results are exploratory and conditional on the selected individuals, target-capture SNPs, QC thresholds and MAF filters. They should not be extrapolated to whole countries or interpreted as unbiased genome-wide neutral diversity estimates. Tajima's D is outside the scope of this project because the filtered SNP panel does not provide an appropriate invariant/callable-site basis for its intended interpretation.

## References

- Pyhäjärvi et al. (2023). [GenTree gene sequence variation dataset](https://doi.org/10.57745/DV2X0M). Recherche Data Gouv, V3.
- [bcftools documentation](https://samtools.github.io/bcftools/bcftools.html).
- [PLINK 2 documentation](https://www.cog-genomics.org/plink/2.0/).
