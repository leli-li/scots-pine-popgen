#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# This Python script calculates observed heterozygosity (Hobs) and expected heterozygosity (HE) for each sampling site.


# Import module
import pandas as pd


# Set the input/output directory
# Run the script from the project root directory
folder = "results/03_main/03_diversity"


# Define a function to calculate heterozygosity for one sampling site
def summarize_site(folder, site, n_samples, panel_ids):

    print("\nProcessing:", site)

    # Read data
    g = pd.read_csv(f"{folder}/{site}.gcount", sep="\t")
    a = pd.read_csv(f"{folder}/{site}.acount", sep="\t")

    # Check if the data were loaded successfully
    print(g.head())
    print(a.head())

    # Check the numbers of rows and columns
    print(g.shape)
    print(a.shape)


    # Merge genotype and allele counts using variant IDs
    # Use g as the left DataFrame and add ALT_CTS and OBS_CT from a
    # on: Use ID as the joining key
    # how="inner": Retain SNP IDs present in both DataFrames
    # validate="one_to_one": Require unique IDs in both DataFrames

    df = g.merge(
        a[["ID", "ALT_CTS", "OBS_CT"]],
        on="ID",
        how="inner",
        validate="one_to_one"
    )

    # Check the merged DataFrame
    print(df.head())
    print(df.shape)

    # Check if all SNP rows were retained after merging
    # assert stops execution if the condition is not satisfied
    assert len(g) == len(a) == len(df) == 2379

    # Verify that all sampling sites use the same SNP panel
    assert set(df["ID"]) == panel_ids


    # Calculate the number of called diploid genotypes per SNP
    # Add a new column by summing the three selected columns
    df["N_CALLED"] = (
        df["HOM_REF_CT"]
        + df["HET_REF_ALT_CTS"]
        + df["TWO_ALT_GENO_CTS"]
    )

    # Check the newly calculated column
    print(df[["ID", "N_CALLED", "MISSING_CT"]].head())


    # Sanity checks

    # Verify that no haploid genotypes are present
    assert (df["HAP_REF_CT"] == 0).all()
    assert (df["HAP_ALT_CTS"] == 0).all()

    # Verify the total number of genotypes per SNP
    # Called genotypes + missing genotypes = sample size
    assert (
        df["N_CALLED"] + df["MISSING_CT"] == n_samples
    ).all()

    # Cross-check genotype counts against allele counts
    # Each called diploid genotype contains two allele copies
    assert (df["OBS_CT"] == 2 * df["N_CALLED"]).all()

    # Each heterozygous genotype contains one ALT copy
    # Each homozygous ALT genotype contains two ALT copies
    assert (
        df["ALT_CTS"]
        == df["HET_REF_ALT_CTS"] + 2 * df["TWO_ALT_GENO_CTS"]
    ).all()

    print("Sanity checks passed.")


    # Calculation: Hobs and HE for each SNP

    # Exclude SNPs with no observed genotypes
    # Retain rows with N_CALLED > 0 and create a new DataFrame
    # valid contains SNPs with at least one called genotype
    valid = df[df["N_CALLED"] > 0].copy()

    assert len(valid) > 0

    # Calculate per-SNP observed heterozygosity
    # Hobs = heterozygous genotypes / called genotypes
    valid["Hobs"] = (
        valid["HET_REF_ALT_CTS"] / valid["N_CALLED"]
    )

    # Calculate within-site ALT allele frequency
    # AF = observed ALT copies / total observed allele copies
    valid["AF"] = valid["ALT_CTS"] / valid["OBS_CT"]

    # Calculate per-SNP expected heterozygosity
    # HE = 2p(1-p), where p is the within-site ALT frequency
    valid["HE"] = 2 * valid["AF"] * (1 - valid["AF"])

    # Check the calculated columns
    print(valid[["ID", "N_CALLED", "AF", "Hobs", "HE"]].head())


    # Calculation: Hobs across all called genotypes
    # Sum the heterozygous and called genotype counts across SNPs
    total_het = valid["HET_REF_ALT_CTS"].sum()
    total_called = valid["N_CALLED"].sum()

    # Calculate the overall proportion of heterozygous genotypes
    # This gives equal weight to each called genotype
    site_hobs = total_het / total_called

    print("Site Hobs:", site_hobs)


    # Calculation: mean HE across valid SNPs
    # This gives equal weight to each valid SNP
    # No finite-sample bias correction is applied
    site_he = valid["HE"].mean()

    print("Site HE:", site_he)


    # Count SNPs that are monomorphic within this sampling site
    # | represents element-wise OR
    # Monomorphic SNPs are counted but not removed
    monomorphic = valid[
        (valid["AF"] == 0) | (valid["AF"] == 1)
    ]

    print("Valid SNPs:", len(valid))
    print("Monomorphic SNPs:", len(monomorphic))
    print("All-missing SNPs:", len(df) - len(valid))


    # Save per-SNP diversity statistics
    valid.to_csv(
        f"{folder}/{site}_snp_diversity.tsv",
        sep="\t",
        index=False
    )


    # Collect site-level diversity statistics in a dictionary
    site_result = {
        "Site": site,
        "N_samples": n_samples,
        "N_panel_SNPs": len(df),
        "N_valid_SNPs": len(valid),
        "N_monomorphic_SNPs": len(monomorphic),
        "N_polymorphic_SNPs": len(valid) - len(monomorphic),
        "N_all_missing_SNPs": len(df) - len(valid),
        "N_called_genotypes": total_called,
        "N_heterozygous_genotypes": total_het,
        "Hobs": site_hobs,
        "HE": site_he
    }

    # Return the site-level statistics
    return site_result


# ============================================================
# Run the function for all four sampling sites
# ============================================================

# Define sampling sites and their sample sizes after QC
sample_counts = {
    "DE_PS_11": 15,
    "ES_PS_02": 14,
    "IT_PS_08": 14,
    "NO_PS_16": 13
}


# Use the SNP IDs from the first sampling site as a reference
# to verify that all four sites share the same SNP panel
reference = pd.read_csv(
    f"{folder}/DE_PS_11.gcount",
    sep="\t"
)

panel_ids = set(reference["ID"])

assert len(panel_ids) == 2379


# Create an empty list to store site-level results
results = []


# Run the same function for each sampling site
for site, n_samples in sample_counts.items():

    site_result = summarize_site(
        folder, site, n_samples, panel_ids
    )

    # Append the result of the current site to the list
    results.append(site_result)


# Convert the list of dictionaries into a summary DataFrame
summary = pd.DataFrame(results)


# Save the summary table
summary.to_csv(
    f"{folder}/snp_panel_diversity.tsv",
    sep="\t",
    index=False
)


# Print the final summary
print("\nSNP-panel diversity summary:")
print(summary.to_string(index=False))
