import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# Read pairwise Hudson FST results
fst = pd.read_csv(
    "results/03_main/02_fst/fst.fst.summary",
    sep=r"\s+"
)

print(fst)

# Get all sampling-site labels
sites = sorted(set(fst["#POP1"]) | set(fst["POP2"]))

# Create an empty symmetric FST matrix
matrix = pd.DataFrame(
    np.nan,
    index=sites,
    columns=sites
)

# Set the diagonal to zero by convention (self-comparisons are not estimated).
np.fill_diagonal(matrix.values, 0)

# Fill both halves of the matrix, retaining negative estimates.
for _, row in fst.iterrows():
    pop1 = row["#POP1"]
    pop2 = row["POP2"]
    value = row["HUDSON_FST"]

    matrix.loc[pop1, pop2] = value
    matrix.loc[pop2, pop1] = value

print(matrix)

# Plot heatmap
fig, ax = plt.subplots(figsize=(7, 6))

im = ax.imshow(matrix.values)

# Axis labels
ax.set_xticks(range(len(sites)))
ax.set_yticks(range(len(sites)))
ax.set_xticklabels(sites, rotation=45, ha="right")
ax.set_yticklabels(sites)

# Write FST values into each cell (three decimal places for display only).
# Small negative estimates may display as -0.000; the matrix retains the original values.
for i in range(len(sites)):
    for j in range(len(sites)):
        value = matrix.iloc[i, j]

        ax.text(
            j,
            i,
            f"{value:.3f}",
            ha="center",
            va="center"
        )

# Color bar
cbar = fig.colorbar(im, ax=ax)
cbar.set_label("Hudson FST")

ax.set_title("Pairwise Hudson FST")

fig.tight_layout()
fig.savefig(
    "figures/maf05_pairwise_fst.png",
    dpi=300
)

plt.show()
