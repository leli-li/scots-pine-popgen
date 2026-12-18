#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# Compare the PC1–PC2 configurations of the same 56 trees across three SNP panels
# Assess how the sample arrangement changes when we lower the MAF threshold or omit LD pruning

# Different PCA results may have different coordinates even when the sample arrangement is similar
# We want to compare the relationships between individuals rather than their raw coordinates

# Method 1: Use Procrustes analysis to compare PCA results after geometric alignment
# Method 2: Use Pearson correlation to compare distances between individuals across PCA results


# ============================================================
# Import modules
# ============================================================
# pandas: read, organize and export tabular data
import pandas as pd

# NumPy: numerical arrays, sanity checks and Pearson correlation
import numpy as np

# SciPy: Procrustes alignment and pairwise distance calculation
from scipy.spatial import procrustes
from scipy.spatial.distance import pdist

# pathlib: manage file paths and output directories
from pathlib import Path



# ============================================================
# Set input and output paths
# ============================================================
# Run this script from the project root
# Each PLINK 2 eigenvec file contains one row per individual and one coordinate column per PC
# Reference PCA: MAF >= 0.05, LD-pruned
main_file = "results/03_main/01_pca/maf05_pca.eigenvec"

# Alternative PCA 1: MAF >= 0.01, LD-pruned
maf_file = "results/04_sensitivity/01_maf01_pca/maf01_pca.eigenvec"

# Alternative PCA 2: MAF >= 0.05, unpruned
ld_file = "results/04_sensitivity/02_unpruned_pca/maf05_unpruned_pca.eigenvec"

# Set and create the output directory
folder = Path("results/04_sensitivity/03_comparison")
folder.mkdir(parents=True, exist_ok=True)



# ============================================================
# Define a function to compare two PCA configurations
# ============================================================
# Compare two PCA results using Procrustes analysis and Pearson correlation
# Read two PCA files each time
# Use the main PCA as REF in both comparisons
# Compare REF with ALT1 and then REF with ALT2
# Use comparison as the name of each comparison and its output file
def compare_pca(reference_file, alternative_file, comparison):
    
    print("\nProcessing:", comparison)

    # 1. Read sample-level PCA coordinates
    # Use whitespace as the column separator
    ref = pd.read_csv(reference_file, sep=r"\s+")
    alt = pd.read_csv(alternative_file, sep=r"\s+")
    print(ref.head())
    print(alt.head())


    # 2. Perform sanity checks
    # Verify the expected number of samples
    assert len(ref) == len(alt) == 56
    # Check that every row has a non-missing sample ID
    assert ref["#IID"].notna().all()
    assert alt["#IID"].notna().all()
    # Verify that each sample ID occurs only once
    assert ref["#IID"].is_unique
    assert alt["#IID"].is_unique
    # Verify that both PCA configurations contain the same samples
    assert set(ref["#IID"]) == set(alt["#IID"])


    # 3. Match samples by individual IDs
	# Use the values in the #IID column as row labels in place of the default integer index
    ref = ref.set_index("#IID")
    alt = alt.set_index("#IID")

    # Select rows from alt by ID in the exact order listed in ref.index
    alt = alt.loc[ref.index] 

    # Verify that sample IDs and their order are identical
    assert ref.index.equals(alt.index)

    print("Sample matching passed")


    # 4. Extract PC1 and PC2
    # Select two PC columns and convert them into NumPy arrays
    # Each array contains 56 rows and 2 columns
    # Rows represent individuals and columns represent PC coordinates
    X = ref[["PC1", "PC2"]].to_numpy()
    Y = alt[["PC1", "PC2"]].to_numpy()
    print("Reference shape:", X.shape)
    print("Alternative shape:", Y.shape)

    # Verify that both arrays have the expected dimensions
    assert X.shape == Y.shape == (56, 2)

    # Allow negative values, zero and positive values but reject NaN and both infinities
    assert np.isfinite(X).all()
    assert np.isfinite(Y).all()


    # 5. Perform Procrustes analysis
    # Use all 56 matched individuals
    # Center and standardize both PCA results
    # Rotate, reflect and scale ALT to match REF as closely as possible
    # Apply the same transformation to all individuals in ALT
    # Calculate one disparity from the squared differences between matched coordinates
    # A smaller disparity means a closer match

    # Function outputs:
    # X_standardized: centered and standardized reference coordinates
    # Y_aligned: alternative coordinates after optimal alignment
    # disparity: sum of squared residuals after alignment

    X_standardized, Y_aligned, disparity = procrustes(X, Y)


    # 6. Calculate pairwise Euclidean distances
    # PCA provides sample coordinates rather than pairwise distances
    # Calculate the distance between each pair of individuals in the PC1-PC2 space
    # Calculate distances within REF and ALT separately
    # Rotation and reflection do not change the distances between individuals
    # Each PCA result produces 1540 distances from 56 individuals
    # The two distance vectors contain the same individual pairs in the same order
    
    distances_X = pdist(X, metric="euclidean")
    distances_Y = pdist(Y, metric="euclidean")

    # Verify the expected number of individual pairs
    n_pairs = len(X) * (len(X) - 1) // 2

    assert len(distances_X) == len(distances_Y) == n_pairs
    assert n_pairs == 1540

    # Verify that all distances are finite
    assert np.isfinite(distances_X).all()
    assert np.isfinite(distances_Y).all()

    # Pearson correlation requires non-constant distance vectors
    assert np.std(distances_X) > 0
    assert np.std(distances_Y) > 0


    # 7. Calculate Pearson correlation between REF and ALT
    # Use the two Euclidean distance vectors as input
    # Compare the Euclidean distance patterns between the two PCA results
    # Check whether individuals far apart in REF are also far apart in ALT
    # Use all 1540 pairs of distance values to calculate one Pearson r
    # A higher positive r means more similar distance patterns
    # Pearson correlation does not change the original distances
    # The individual pairs are not independent, so no p-value is reported

    distance_correlation = np.corrcoef(
        distances_X, distances_Y
    )[0, 1]


    # 8. Print comparison results
    print("Number of individual pairs:", n_pairs)
    print("Procrustes disparity:", disparity)
    print("Pairwise distance correlation:", distance_correlation)


    # 9. Save the standardized reference and aligned alternative coordinates from Step 5
    # Each row contains the ID of one tree and its two positions in a shared coordinate system
    aligned = pd.DataFrame({
        "IID": ref.index,
        "Reference_dim1": X_standardized[:, 0],
        "Reference_dim2": X_standardized[:, 1],
        "Aligned_dim1": Y_aligned[:, 0],
        "Aligned_dim2": Y_aligned[:, 1]
    })

    aligned.to_csv(
        folder / f"{comparison}_aligned.tsv",
        sep="\t",
        index=False
    )


    # 10. Return comparison statistics
    # Store the comparison results in a dictionary
    result = {
        "Comparison": comparison,
        "N_samples": len(X),
        "N_PCs": X.shape[1],
        "N_pairs": n_pairs,
        "Procrustes_disparity": disparity,
        "Distance_correlation": distance_correlation
    }

    return result


# ============================================================
# Run the two sensitivity comparisons
# ============================================================
# Use the main PCA as the common reference
# Compare each alternative configuration against the reference
# All comparisons use the same 56 individuals and the first two PCs

# Comparison 1: sensitivity to MAF filtering
maf_result = compare_pca(
    main_file,
    maf_file,
    "MAF_sensitivity"
)

# Comparison 2: sensitivity to LD pruning
ld_result = compare_pca(
    main_file,
    ld_file,
    "LD_sensitivity"
)


# ============================================================
# Summarize and export results
# ============================================================
# Combine the two result dictionaries into a summary table
# Each function call has already written one coordinate table with 56 rows and 5 columns
# Combine the two dictionaries into a summary table with 2 rows and 6 columns
summary = pd.DataFrame([maf_result, ld_result])

# Save the comparison summary
summary.to_csv(
    folder / "pca_comparison.tsv",
    sep="\t",
    index=False
)

# Print the final summary without DataFrame row indices
print("\nPCA sensitivity comparison:")
print(summary.to_string(index=False))